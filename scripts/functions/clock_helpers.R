## ============================================================
## Helper functions for the epigenetic clock pipeline
## Source this alongside function_loiocv_glmnet.R (loocv_glmnet_clock,
## loiocv_glmnet_clock) and function_bootstrap.R (bootstrap_cpg_stability)
## ============================================================

library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)

# -----------------------------------------------------------
# 1. Subsetting: build x / y / samples for any set of SIDs
# -----------------------------------------------------------
subset_samples <- function(matrix, meta, ids) {
  m <- matrix[rownames(matrix) %in% ids, , drop = FALSE]
  s <- meta[match(rownames(m), meta$SID), ]
  list(x = as.matrix(m), y = as.numeric(s$Age), samples = s)
}

# -----------------------------------------------------------
# 2. Mean imputation (training-only, or train+test pair)
# -----------------------------------------------------------
impute_mean <- function(x_train, x_test = NULL) {
  means <- colMeans(x_train, na.rm = TRUE)
  for (j in seq_len(ncol(x_train))) {
    x_train[is.na(x_train[, j]), j] <- means[j]
  }
  if (is.null(x_test)) return(x_train)
  
  for (j in seq_len(ncol(x_test))) {
    x_test[is.na(x_test[, j]), j] <- means[j]
  }
  list(x_train = x_train, x_test = x_test, means = means)
}

# -----------------------------------------------------------
# 3. Run cross-validation (LOOCV or LOIOCV) + save output
# -----------------------------------------------------------
run_clock_cv <- function(x, y, metadata, method = c("loocv", "loiocv"),
                         label, out_dir = "output", ...) {
  method <- match.arg(method)
  cv_fun <- if (method == "loocv") loocv_glmnet_clock else loiocv_glmnet_clock
  
  out <- cv_fun(x = x, y = y, metadata = metadata, ...)
  
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, file.path(out_dir, paste0("output_", method, "_glmnet_", label, ".rds")))
  out
}

# -----------------------------------------------------------
# 4. Merge predicted ages back onto a samples data frame
# -----------------------------------------------------------
add_predictions <- function(samples, out, pred_name) {
  df <- data.frame(SID = out$sample_id, pred = out$predictions)
  names(df)[2] <- pred_name
  left_join(samples, df, by = "SID")
}

# -----------------------------------------------------------
# 5. Age acceleration: residual + raw difference from pred ~ Age
# -----------------------------------------------------------
add_age_accel <- function(samples, pred_col, age_col = "Age") {
  form  <- as.formula(paste(pred_col, "~", age_col))
  model <- lm(form, data = samples, na.action = na.exclude)
  
  suffix <- sub("^pred_", "", pred_col)
  samples[[paste0("residual_", suffix)]] <- residuals(model)
  samples[[paste0("diff_", suffix)]]     <- samples[[age_col]] - samples[[pred_col]]
  samples
}

# -----------------------------------------------------------
# 6. Generic clock scatter plot (predicted vs. chronological age)
# -----------------------------------------------------------
plot_clock <- function(samples, pred_col, fill_col = NULL, fill_values = NULL,
                       point_fill = NULL, title = NULL, save_path = NULL,
                       width = 12, height = 10) {
  
  p <- ggplot(samples, aes(x = Age, y = .data[[pred_col]]))
  
  if (!is.null(fill_col)) {
    p <- p + geom_point(shape = 21, size = 3, colour = "black", position = "jitter",
                        aes(fill = .data[[fill_col]]))
    if (!is.null(fill_values)) p <- p + scale_fill_manual(values = fill_values)
  } else {
    p <- p + geom_point(shape = 21, size = 3,
                        fill = if (!is.null(point_fill)) point_fill else "grey40",
                        colour = "black")
  }
  
  p <- p + geom_smooth(method = "lm", colour = clrs[10]) +
    labs(x = "Chronological age", y = "Epigenetic age", title = title)
  
  if (!is.null(save_path)) ggsave(save_path, p, width = width, height = height)
  print(p)
  p
}

# -----------------------------------------------------------
# 7. Get the correct training subset for the FINAL clock, per method
#    LOOCV: one row per individual (oldest sample), matching how the
#           LOOCV function itself trains internally.
#    LOIOCV: all samples, since LOIOCV is designed to use repeats.
# -----------------------------------------------------------
get_final_training_data <- function(x, y, meta, method) {
  if (method == "loocv") {
    meta_oldest <- meta %>%
      group_by(uniqueID) %>%
      slice_max(order_by = Age, n = 1, with_ties = FALSE) %>%
      ungroup()
    keep <- rownames(x) %in% meta_oldest$SID
    list(x = x[keep, , drop = FALSE], y = y[keep])
  } else {
    list(x = x, y = y)
  }
}

# -----------------------------------------------------------
# 8. Build the final glmnet clock (impute -> fit -> optionally save)
# -----------------------------------------------------------
build_final_clock <- function(x, y, alpha, lambda, save_path = NULL) {
  x_imp <- impute_mean(x)
  model <- glmnet(x = x_imp, y = y, alpha = alpha, lambda = lambda, standardize = TRUE)
  if (!is.null(save_path)) saveRDS(model, save_path)
  model
}

# -----------------------------------------------------------
# 9. Extract non-zero coefficients from a fitted glmnet model
# -----------------------------------------------------------
extract_coefs <- function(model, drop_intercept = FALSE, save_path = NULL) {
  coef_mat <- as.matrix(coef(model))
  if (drop_intercept) coef_mat <- coef_mat[-1, , drop = FALSE]
  
  coef_df <- data.frame(CpG = rownames(coef_mat), coefficient = coef_mat[, 1])
  coef_df <- coef_df[coef_df$coefficient != 0, ]
  rownames(coef_df) <- NULL
  
  coef_df <- coef_df %>%
    mutate(coef_bi = factor(case_when(
      coefficient > 0 ~ "positive",
      coefficient < 0 ~ "negative"
    )))
  
  if (!is.null(save_path)) saveRDS(coef_df, save_path)
  coef_df
}

# -----------------------------------------------------------
# 10. Bootstrap CpG selection stability + histogram plot
# -----------------------------------------------------------
run_bootstrap_stability <- function(x, y, alpha, lambda, n_boot = 500, seed = 123,
                                    save_path = NULL, plot_path = NULL) {
  boot_df <- bootstrap_cpg_stability(x = x, y = y, alpha = alpha, lambda = lambda,
                                     n_boot = n_boot, seed = seed)
  if (!is.null(save_path)) saveRDS(boot_df, save_path)
  
  p <- ggplot(boot_df, aes(x = stability)) +
    geom_histogram(binwidth = 0.05, fill = "steelblue", color = "white") +
    labs(x = "Bootstrap stability (proportion of models selected)",
         y = "Number of CpGs",
         title = "CpG selection stability across bootstrap models") +
    theme_minimal()
  
  if (!is.null(plot_path)) ggsave(plot_path, p, width = 8, height = 6)
  print(p)
  
  boot_df
}

# -----------------------------------------------------------
# 11. Stability vs. effect size plot (merges bootstrap + coef tables)
# -----------------------------------------------------------
plot_stability_vs_effect <- function(boot_df, coef_df, title = "Stability vs effect size of CpGs") {
  plot_df <- left_join(boot_df, coef_df, by = "CpG")
  
  p <- ggplot(subset(plot_df, abs(coefficient) > 0), aes(x = stability, y = abs(coefficient))) +
    geom_point(alpha = 0.6, size = 2) +
    labs(x = "Bootstrap stability", y = "Absolute coefficient size", title = title)
  
  print(p)
  list(plot = p, data = plot_df)
}

# -----------------------------------------------------------
# 12. Extract "core"/stable CpGs above a stability threshold
# -----------------------------------------------------------
get_core_cpgs <- function(plot_df, stability_cutoff = 0.7) {
  subset(plot_df, stability >= stability_cutoff & !is.na(coefficient))
}

# -----------------------------------------------------------
# 13. Repeated-individual CpG trajectory plots (core CpGs only)
# -----------------------------------------------------------
plot_repeated_trajectories <- function(matrix, meta, core_cpgs, ids_subset = NULL,
                                       save_path = NULL) {
  data_core <- matrix[, core_cpgs$CpG, drop = FALSE]
  data_core <- rownames_to_column(as.data.frame(data_core), var = "SID")
  data_core <- left_join(data_core, meta[, c("SID", "uniqueID", "Age", "Sex")], by = "SID")
  
  if (!is.null(ids_subset)) {
    data_core <- data_core %>% filter(SID %in% ids_subset)
  }
  
  data_core_rep <- data_core %>%
    group_by(uniqueID) %>%
    filter(n() > 1) %>%
    ungroup()
  
  changes <- data_core_rep %>%
    pivot_longer(cols = starts_with("cg"), names_to = "probe", values_to = "methylation") %>%
    left_join(core_cpgs, by = c("probe" = "CpG")) %>%
    mutate(line_type = ifelse(coefficient >= 0, "positive", "negative"))
  
  if (!is.null(save_path)) saveRDS(changes, save_path)
  
  plots <- lapply(unique(changes$uniqueID), function(id) {
    changes %>%
      filter(uniqueID == id) %>%
      ggplot(aes(x = Age, y = methylation, color = probe, group = probe)) +
      geom_point(aes(size = abs(coefficient))) +
      geom_line(aes(linetype = line_type)) +
      scale_color_viridis_d(option = "D") +
      scale_linetype_manual(values = c("positive" = "solid", "negative" = "dotted")) +
      labs(title = paste("Methylation vs age for", id),
           x = "Age", y = "Methylation",
           col = "Probe", linetype = "CpG coefficient",
           size = "Absolute CpG coefficient")
  })
  names(plots) <- unique(changes$uniqueID)
  
  list(changes = changes, plots = plots)
}

# -----------------------------------------------------------
# 14. Single-CpG scatter plot (for "most extreme CpG" checks)
# -----------------------------------------------------------
plot_single_cpg <- function(matrix, meta, cpg_id) {
  data.frame(SID = rownames(matrix), cpg = matrix[[cpg_id]]) %>%
    left_join(meta[, c("SID", "uniqueID", "Age", "Sex")], by = "SID") %>%
    ggplot(aes(x = Age, y = cpg)) +
    geom_point() +
    labs(x = "Age", y = "CpG methylation", title = cpg_id)
}

# -----------------------------------------------------------
# 15. Remove sex-chromosome CpGs from a betas table, using the
#     genomic coordinates produced by the probe-alignment pipeline
#     (probes_final_usable_with_coords.csv)
# -----------------------------------------------------------
filter_autosomal_probes <- function(betas_filtered, probes_coords, sex_chr = "mscaf_a1_x",
                                    probe_id_col = "Probe_ID") {
  autosomal <- subset(probes_coords, chr != sex_chr)
  betas_filtered[betas_filtered[[probe_id_col]] %in% autosomal$probe_id, ]
}

# -----------------------------------------------------------
# 16. Full clock comparison for a given dataset: LOOCV + LOIOCV,
#     plots, performance table, age acceleration, final models,
#     bootstrap stability, and core CpGs - for BOTH methods.
#     This is steps 1 & 2 of the pipeline, wrapped up so it can be
#     re-run identically on any x/y/meta subset (e.g. all CpGs vs.
#     autosomal-only) without duplicating the whole block.
# -----------------------------------------------------------
run_clock_comparison <- function(x, y, meta, label,
                                 fill_col = NULL, fill_values = NULL,
                                 n_boot = 500, boot_seed = 123,
                                 stability_cutoff = 0.7,
                                 out_dir = "output", plot_dir = "plots") {
  
  dir.create(file.path(out_dir, "clock"), showWarnings = FALSE, recursive = TRUE)
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  
  samples <- meta[match(rownames(x), meta$SID), ]
  
  ## ---- CV: LOOCV + LOIOCV ----
  cv_outputs <- list(
    loocv  = run_clock_cv(x, y, meta, method = "loocv",  label = label, out_dir = out_dir),
    loiocv = run_clock_cv(x, y, meta, method = "loiocv", label = label, out_dir = out_dir)
  )
  
  for (method in names(cv_outputs)) {
    samples <- add_predictions(samples, cv_outputs[[method]], paste0("pred_", method))
    plot_clock(samples, paste0("pred_", method), fill_col = fill_col, fill_values = fill_values,
               title = paste0(label, " - ", toupper(method)),
               save_path = file.path(plot_dir, paste0("plot_clock_out_", label, "_", method, ".png")))
    samples <- add_age_accel(samples, paste0("pred_", method))
  }
  
  ## ---- Performance comparison ----
  performance <- data.frame(
    method = names(cv_outputs),
    mae  = sapply(cv_outputs, `[[`, "mae"),
    rmse = sapply(cv_outputs, `[[`, "rmse"),
    cor  = sapply(cv_outputs, `[[`, "cor"),
    r2   = sapply(cv_outputs, `[[`, "r2")
  )
  print(performance)
  best_method <- names(cv_outputs)[which.min(performance$mae)]
  message(label, ": best-performing method (lowest MAE): ", best_method)
  
  pred_cols <- unlist(lapply(names(cv_outputs), function(m)
    c(paste0("pred_", m), paste0("diff_", m), paste0("residual_", m))))
  saveRDS(samples[, c("SID", "Age", pred_cols)],
          file.path(out_dir, paste0("predicted_ages_", label, ".rds")))
  
  ## ---- Final model, coefficients, bootstrap, core CpGs - per method ----
  final_models <- list(); coef_tables <- list(); boot_tables <- list(); core_cpgs <- list()
  
  for (method in names(cv_outputs)) {
    out <- cv_outputs[[method]]
    best_alpha  <- median(out$best_alpha_per_sample)
    best_lambda <- median(out$best_lambda_per_sample)
    train <- get_final_training_data(x, y, meta, method)
    
    final_models[[method]] <- build_final_clock(
      train$x, train$y, best_alpha, best_lambda,
      save_path = file.path(out_dir, paste0("final_model_", label, "_", method, ".rds"))
    )
    
    coef_tables[[method]] <- extract_coefs(
      final_models[[method]],
      save_path = file.path(out_dir, "clock", paste0("clock_coef_", label, "_", method, ".rds"))
    )
    message(label, " (", method, "): ",
            sum(coef_tables[[method]]$CpG != "(Intercept)"), " non-zero CpGs")
    
    boot_tables[[method]] <- run_bootstrap_stability(
      train$x, train$y, best_alpha, best_lambda, n_boot = n_boot, seed = boot_seed,
      save_path = file.path(out_dir, paste0("bootstrap_", label, "_", method, ".rds")),
      plot_path = file.path(plot_dir, paste0("bootstrap_stability_", label, "_", method, ".png"))
    )
    
    coef_no_intercept <- extract_coefs(final_models[[method]], drop_intercept = TRUE)
    stab_effect <- plot_stability_vs_effect(
      boot_tables[[method]], coef_no_intercept,
      title = paste(label, "-", toupper(method), "- stability vs effect size")
    )
    
    core_cpgs[[method]] <- get_core_cpgs(stab_effect$data, stability_cutoff = stability_cutoff)
  }
  
  list(
    samples = samples, cv_outputs = cv_outputs, performance = performance,
    best_method = best_method, final_models = final_models,
    coef_tables = coef_tables, boot_tables = boot_tables, core_cpgs = core_cpgs
  )
}

# -----------------------------------------------------------
# 17. Select CpGs for individual "extreme CpG" scatter plots:
#     all core CpGs if there are few, otherwise the top N by
#     absolute effect size (standardized effect if available).
# -----------------------------------------------------------
select_extreme_cpgs <- function(core_cpgs, max_n = 20) {
  rank_col <- if ("std_effect" %in% names(core_cpgs)) "std_effect" else "coefficient"
  ordered  <- core_cpgs[order(-abs(core_cpgs[[rank_col]])), ]
  if (nrow(ordered) <= max_n) {
    return(ordered$CpG)
  }
  head(ordered$CpG, max_n)
}

# -----------------------------------------------------------
# 18. Rank core CpGs by STANDARDIZED effect size: |coefficient| x SD of
#     that CpG's beta value across samples, rather than the raw
#     coefficient alone.
#
#     Why: a coefficient on the raw beta-value scale doesn't reflect
#     how much a CpG actually varies across your samples - two CpGs
#     with an identical coefficient can have very different real
#     influence on the prediction if one varies a lot and the other
#     barely varies at all. This matters most for ridge (alpha ~ 0)
#     models, where bootstrap "stability" alone isn't informative -
#     ridge rarely zeroes out any coefficient, so nearly every CpG ends
#     up with stability = 1, and standardized effect size becomes the
#     main way to meaningfully rank/condense the core CpG set.
# -----------------------------------------------------------
rank_by_standardized_effect <- function(core_cpgs, x, top_n = NULL) {
  cpg_sd <- apply(x, 2, sd, na.rm = TRUE)
  
  ranked <- core_cpgs %>%
    mutate(
      cpg_sd     = cpg_sd[CpG],
      std_effect = abs(coefficient) * cpg_sd
    ) %>%
    arrange(desc(std_effect))
  
  if (!is.null(top_n)) ranked <- head(ranked, top_n)
  ranked
}

# -----------------------------------------------------------
# 19. Elbow plot of standardized effect size vs. rank - a visual aid
#     for picking a practical cutoff when a core CpG set is too large
#     to use as-is (e.g. thousands of CpGs from a ridge model).
# -----------------------------------------------------------
plot_effect_elbow <- function(ranked_cpgs, save_path = NULL) {
  ranked_cpgs <- ranked_cpgs %>% mutate(rank = row_number())
  
  p <- ggplot(ranked_cpgs, aes(x = rank, y = std_effect)) +
    geom_line() +
    labs(x = "CpG rank (by standardized effect size)",
         y = "Standardized effect size (|coefficient| x SD)",
         title = "Standardized effect size across core CpGs - look for an elbow") +
    theme_minimal()
  
  if (!is.null(save_path)) ggsave(save_path, p, width = 8, height = 6)
  print(p)
  p
}

# -----------------------------------------------------------
# 20. Test the effect of sample size on LOOCV predictive performance.
#     Randomly samples X *individuals* (male + female combined) at each
#     size in `sample_sizes`, runs LOOCV, and records performance
#     metrics only (no final model / bootstrap / plots) - repeated
#     `n_iter` times per size to average out sampling noise.
#
#     Sampling is done at the individual (uniqueID) level rather than
#     the raw sample/row level: LOOCV internally reduces repeated
#     samples to one (oldest) per individual, so sampling X individuals
#     guarantees the CV actually trains on X samples after that
#     internal dedup - sampling X raw rows would not, whenever a draw
#     happened to include more than one sample from the same person.
# -----------------------------------------------------------
test_sample_size_effect <- function(matrix, meta, sample_sizes = c(20, 40, 60, 80, 100, 120),
                                    n_iter = 10, seed = 123, verbose = FALSE) {
  set.seed(seed)
  
  all_ids <- unique(meta$uniqueID[meta$SID %in% rownames(matrix)])
  results <- list()
  counter <- 1
  
  for (n in sample_sizes) {
    
    if (n > length(all_ids)) {
      warning("Sample size ", n, " exceeds available individuals (", length(all_ids),
              "); skipping.")
      next
    }
    
    for (iter in seq_len(n_iter)) {
      
      sampled_ids  <- sample(all_ids, n)
      sampled_sids <- meta$SID[meta$uniqueID %in% sampled_ids & meta$SID %in% rownames(matrix)]
      
      sub <- subset_samples(matrix, meta, ids = sampled_sids)
      
      out <- tryCatch(
        loocv_glmnet_clock(x = sub$x, y = sub$y, metadata = meta, verbose = verbose),
        error = function(e) {
          message("Sample size ", n, ", iteration ", iter, " failed: ", conditionMessage(e))
          NULL
        }
      )
      
      if (!is.null(out)) {
        results[[counter]] <- data.frame(
          sample_size = n,
          iteration   = iter,
          n_effective = length(out$sample_id),   # actual N after LOOCV's internal dedup
          mae  = out$mae,
          rmse = out$rmse,
          cor  = out$cor,
          r2   = out$r2
        )
        counter <- counter + 1
      }
    }
    
    message("Finished sample size ", n, " (", n_iter, " iterations).")
  }
  
  bind_rows(results)
}

# -----------------------------------------------------------
# 21. Plot performance metric vs. sample size, mean +/- SD across
#     the n_iter random draws at each size.
# -----------------------------------------------------------
plot_sample_size_effect <- function(results, metric = "mae", save_path = NULL) {
  
  summary_df <- results %>%
    group_by(sample_size) %>%
    summarise(
      mean_val = mean(.data[[metric]], na.rm = TRUE),
      sd_val   = sd(.data[[metric]], na.rm = TRUE),
      .groups = "drop"
    )
  
  p <- ggplot(summary_df, aes(x = sample_size, y = mean_val)) +
    geom_ribbon(aes(ymin = mean_val - sd_val, ymax = mean_val + sd_val),
                alpha = 0.15, fill = "steelblue") +
    geom_line(colour = "steelblue") +
    geom_point(size = 2, colour = "steelblue") +
    labs(x = "Sample size (individuals)", y = toupper(metric),
         title = paste("Effect of sample size on LOOCV", toupper(metric)))
  
  if (!is.null(save_path)) ggsave(save_path, p, width = 8, height = 6)
  print(p)
  p
}
