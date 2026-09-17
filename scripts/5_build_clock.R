### ============================================================
### Epigenetic clock analysis pipeline
### 1. All-CpG clock (CV, final model, plots, bootstrap, core CpGs)
### 2. LOOCV vs. LOIOCV performance comparison
### 3. Male-specific and female-specific clocks (LOOCV, if it wins)
### 4. Adult-only clock (LOOCV, if it wins) - expected to perform worse
### 5. Repeated-individual (male) core-CpG trajectory plots
###
### See clock_analysis_autosomal.R for the separate autosomal-only
### (sex-chromosome-removed) comparison analysis.
### ============================================================

pacman::p_load(sesame, data.table, dplyr, tidyr, tibble, stringr, readr,
               readxl, glmnet, ggplot2, lme4)

source("scripts/theme_ggplot.R")
source("scripts/functions/function_loiocv_glmnet.R") # loocv_glmnet_clock, loiocv_glmnet_clock
source("scripts/functions/function_bootstrap.R") # bootstrap_cpg_stability
source("scripts/functions/clock_helpers.R") # helper functions (this pipeline)

set.seed(1908)

## ---- Load data ----
load("data/preprocessed/betas_filtered.RData")
load("data/metadata_corrected.RData")

matrix <- as.data.frame(t(betas_filtered[, -1]))
colnames(matrix) <- betas_filtered$Probe_ID

## ============================================================
## STEP 1 & 2: All CpGs - LOOCV vs LOIOCV
## ============================================================

all_data <- subset_samples(matrix, meta, ids = rownames(matrix))
x <- all_data$x
y <- all_data$y

# n males and n females in data
meta_filtered <- subset(meta, SID %in% names(betas_filtered))
summary(as.factor(meta_filtered$Sex))

results_all <- run_clock_comparison(
  x, y, meta, label = "allsamples",
  fill_col = "Sex", fill_values = c(clrs[6], clrs[11])
)

save(results_all, file = "output/clock/clock_coef_all.RData")
load(file = "output/clock/clock_coef_all.RData")
samples <- results_all$samples
best_method <- results_all$best_method
core_cpgs <- results_all$core_cpgs

## ---- Sex effect on residuals (all-CpG clock) ----

ggplot(samples, aes(x = Age, y = pred_loocv, col = Sex, fill = Sex)) + 
  geom_point(size = 2, shape = 21) + 
  geom_abline(intercept=0, slope=1, col = "red", linewidth = 0.8) + 
  geom_smooth(method='lm', se=FALSE, linewidth=0.8)+
  scale_fill_manual(values=c(clrs_female_male))+
  scale_color_manual(values=c(clrs_female_male)) + 
  labs(x = "Chronological age", y = "Epigenetic age") -> plot_clock_loocv
plot_clock_loocv

ggsave(plot_clock_loocv, file = "plots/main/plots_clock.png", width = 8, height=6)

print(summary(lm(residual_loocv ~ Sex, data = samples)))
print(summary(lm(residual_loocv ~ Sex + Age, data = samples)))

print(summary(lm(residual_loiocv ~ Sex, data = samples)))
print(summary(lm(residual_loiocv ~ Sex + Age, data = samples)))

out_all <- readRDS("output/output_loocv_glmnet_allsamples.rds")

### LOOCV had alpha = 0 so all CpGs were retained, further filter
## ============================================================
## POST-HOC: condense the all-samples LOOCV core CpG set using
## standardized effect size (|coefficient| x SD across samples).
## ============================================================
## LOOCV picked alpha = 0 (ridge), which doesn't zero out coefficients -
## so core_cpgs$loocv (stability-filtered) still has ~22,000 CpGs, all at
## stability = 1. This isn't run automatically anywhere else; run it here,
## manually, only for the LOOCV output.

core_cpgs$loocv <- rank_by_standardized_effect(core_cpgs$loocv, x)

plot_effect_elbow(core_cpgs$loocv, save_path = "plots/effect_elbow_loocv_allsamples.png")

message(nrow(core_cpgs$loocv), " LOOCV core CpGs, now ranked by standardized effect size - ",
        "inspect plots/effect_elbow_loocv_allsamples.png to pick a practical cutoff, e.g.:")

core_cpgs$loocv_sub <- head(core_cpgs$loocv, 1000) # <- cutoff of 1000

core_loocv <- core_cpgs$loocv_sub
save(core_loocv, file = "output/clock/core_cpgs_loocv_allsamples.RData")

## ============================================================
## STEP 3: Sex-specific clocks
## ============================================================

if (best_method == "loocv") {
  
  male_ids   <- meta$SID[meta$Sex == "Male" & meta$SID != "AGP10195"]  # known outlier excluded
  female_ids <- meta$SID[meta$Sex == "Female"]
  
  male_data   <- subset_samples(matrix, meta, male_ids)
  female_data <- subset_samples(matrix, meta, female_ids)
  
  out_male   <- run_clock_cv(male_data$x, male_data$y, meta, method = "loocv", label = "males")
  out_female <- run_clock_cv(female_data$x, female_data$y, meta, method = "loocv", label = "females")
  
  male_data$samples   <- add_predictions(male_data$samples, out_male,   "pred_age")
  female_data$samples <- add_predictions(female_data$samples, out_female, "pred_age")
  
  plot_clock(male_data$samples, "pred_age", point_fill = clrs[7],
             title = "Male-specific clock", save_path = "plots/plot_clock_out_males.png")
  plot_clock(female_data$samples, "pred_age", point_fill = clrs[6],
             title = "Female-specific clock", save_path = "plots/plot_clock_out_females.png")
  
  ## final models
  alpha_male  <- median(out_male$best_alpha_per_sample)
  lambda_male <- median(out_male$best_lambda_per_sample)
  final_model_male <- build_final_clock(male_data$x, male_data$y, alpha_male, lambda_male,
                                        save_path = "output/final_model_male.rds")
  coef_male <- extract_coefs(final_model_male, save_path = "output/clock/clock_coef_male.rds")
  
  alpha_female  <- median(out_female$best_alpha_per_sample)
  lambda_female <- median(out_female$best_lambda_per_sample)
  final_model_female <- build_final_clock(female_data$x, female_data$y, alpha_female, lambda_female,
                                          save_path = "output/final_model_female.rds")
  coef_female <- extract_coefs(final_model_female, save_path = "output/clock/clock_coef_female.rds")
  
  ## bootstrap - males only
  boot_male <- run_bootstrap_stability(
    male_data$x, male_data$y, alpha_male, lambda_male, n_boot = 500, seed = 123,
    save_path = "output/bootstrap_males.rds", plot_path = "plots/bootstrap_stability_males.png"
  )
  
  coef_male_no_intercept <- extract_coefs(final_model_male, drop_intercept = TRUE)
  stab_effect_male <- plot_stability_vs_effect(boot_male, coef_male_no_intercept,
                                               title = "Stability vs effect size - males")
  
  core_cpgs_male <- get_core_cpgs(stab_effect_male$data, stability_cutoff = 0.7)
  
  ## bootstrap - females only
  boot_female <- run_bootstrap_stability(
    female_data$x, female_data$y, alpha_female, lambda_female, n_boot = 500, seed = 123,
    save_path = "output/bootstrap_females.rds", plot_path = "plots/bootstrap_stability_females.png"
  )
  
    coef_female_no_intercept <- extract_coefs(final_model_female, drop_intercept = TRUE)
  stab_effect_female <- plot_stability_vs_effect(boot_female, coef_female_no_intercept,
                                               title = "Stability vs effect size - females")
  
  core_cpgs_female <- get_core_cpgs(stab_effect_female$data, stability_cutoff = 0.7)
  
} else {
  message("LOIOCV outperformed LOOCV - skipping sex-specific LOOCV clocks (step 3).")
}

out_male <- readRDS("output/output_loocv_glmnet_males.rds")
out_female <- readRDS("output/output_loocv_glmnet_females.rds")

final_model_male <- readRDS("output/clock/clock_coef_male.rds")
final_model_female <- readRDS("output/clock/clock_coef_female.rds")

# calculate residuals
model_males <- lm(pred_age ~ Age, data = male_data$samples, na.action = na.exclude)
male_data$samples$residuals_loocv <- residuals(model_males)

model_females <- lm(pred_age ~ Age, data = female_data$samples, na.action = na.exclude)
female_data$samples$residuals_loocv <- residuals(model_females)

results_sex <- list(data = list("male" = male_data, "female" = female_data),
                    cv_outputs = list("male" = out_male, "female" = out_female),
                    final_models = list("male" = final_model_male, "female" = final_model_female),
                    best_alpha = list("male" = alpha_male, "female" = alpha_female),
                    best_lambda = list("male" = lambda_male, "female" = lambda_female),
                    coef_tables = list("male" = coef_male, "female" = coef_female),
                    boot_tables = list("male" = boot_male, "female" = boot_female),
                    core_cpgs = list("male" = core_cpgs_male, "female" = core_cpgs_female))

save(results_sex, file = "output/clock/clock_coef_sex_specific.RData")
load(file = "output/clock/clock_coef_sex_specific.RData")

## ============================================================
## STEP 4: Adult-only clock (LOOCV only, and only if LOOCV won)
## ============================================================

if (best_method == "loocv") {
  
  adult_ids  <- meta$SID[meta$Age > 0]
  adult_data <- subset_samples(matrix, meta, adult_ids)
  
  out_adult <- run_clock_cv(adult_data$x, adult_data$y, meta, method = "loocv", label = "adults")
  adult_data$samples <- add_predictions(adult_data$samples, out_adult, "pred_age")
  
  plot_clock(adult_data$samples, "pred_age",
             title = "Adult-only clock", save_path = "plots/plot_clock_out_adults.png")
  
  message(sprintf("Adult-only clock: MAE = %.2f, RMSE = %.2f, r = %.2f, R2 = %.2f",
                  out_adult$mae, out_adult$rmse, out_adult$cor, out_adult$r2))
  
} else {
  message("LOIOCV outperformed LOOCV - skipping adult-only LOOCV clock (step 4).")
}

results_adult <- list(data = list("adult" = adult_data),
                    cv_outputs = list("adult" = out_adult))

save(results_adult, file = "output/clock/clock_coef_adult.RData")

## ============================================================
## STEP 5: Repeated individuals (males) - core-CpG trajectories
## ============================================================

if (best_method == "loocv") {
  
  repeated_male <- plot_repeated_trajectories(
    matrix = matrix, meta = meta,
    core_cpgs = core_cpgs_male,
    ids_subset = male_ids,
    save_path = "output/clock/changes_males_core.rds"
  )
  
  # view a few, e.g.:
  print(repeated_male$plots[[1]])
  print(repeated_male$plots[[2]])
  print(repeated_male$plots[[3]])
  
  ## ---- "Extreme CpG" single-probe scatter plots ----
  ## Selected from the male-specific core CpGs (step 3): all of them if
  ## there are 20 or fewer, otherwise the top 20 by absolute coefficient.
  extreme_cpg_ids <- select_extreme_cpgs(core_cpgs_male, max_n = 20)
  message("Plotting ", length(extreme_cpg_ids), " extreme CpG(s) out of ",
          nrow(core_cpgs_male), " male core CpGs.")
  
  extreme_cpg_plots <- lapply(extreme_cpg_ids, function(cg) plot_single_cpg(matrix, meta, cg))
  names(extreme_cpg_plots) <- extreme_cpg_ids
  
  print(extreme_cpg_plots[[1]])
  
} else {
  message("LOIOCV outperformed LOOCV - repeated-individual trajectory plots (step 5) rely on ",
          "the male-specific LOOCV core CpGs, which were skipped above.")
}

save(repeated_male, file = "output/clock/repeated_male_data.RData")
save(extreme_cpg_ids, file = "output/clock/extreme_cpg_ids.RData")
save(extreme_cpg_plots, file = "output/clock/extreme_cpg_plots.RData")


### do the same (plot trajectories) but based on all-sample clock, 1000 cpgs

most_extreme_core_cpgs <- as.data.frame(head(core_cpgs$loocv, 10))   # <- cutoff of 1000

repeated_male <- plot_repeated_trajectories(
  matrix = matrix, meta = meta,
  core_cpgs = most_extreme_core_cpgs,
  ids_subset = male_ids,
  save_path = "output/clock/changes_males_core_all.rds"
)


big_plot <- cowplot::plot_grid(repeated_male$plots[[1]]+ theme(legend.position = "none"), 
                               repeated_male$plots[[2]]+ theme(legend.position = "none"), 
                               repeated_male$plots[[3]]+ theme(legend.position = "none"), 
                               repeated_male$plots[[4]] + theme(legend.position = "none"), 
                               repeated_male$plots[[5]]+ theme(legend.position = "none"), 
                               repeated_male$plots[[6]]+ theme(legend.position = "none"), 
                               repeated_male$plots[[7]]+ theme(legend.position = "none"), 
                               repeated_male$plots[[8]] + theme(legend.position = "none"), 
                               repeated_male$plots[[9]] + theme(legend.position = "none"), 
                               ncol = 3, nrow = 3)
big_plot
ggsave(big_plot, file = "plots/repeated_males_10cpgs.png", width = 20, height = 14)
