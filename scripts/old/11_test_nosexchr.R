### ============================================================
### Additional analysis: autosomal-only epigenetic clock
### Removes sex-chromosome CpGs and re-runs the same LOOCV/LOIOCV
### comparison, then compares performance against the full (all-CpG)
### clock built in clock_analysis_pipeline.R.
###
### Run clock_analysis_pipeline.R first - this script reuses its
### saved all-CpG results rather than recomputing them.
### ============================================================

pacman::p_load(data.table, dplyr, tidyr, tibble, glmnet, ggplot2)

source("scripts/theme_ggplot.R")
source("scripts/functions/function_loiocv_glmnet.R")   # loocv_glmnet_clock, loiocv_glmnet_clock
source("scripts/functions/function_bootstrap.R")        # bootstrap_cpg_stability
source("scripts/functions/clock_helpers.R")

set.seed(1908)

## ---- Load data ----
load("data/preprocessed/betas_filtered.RData")
load("data/metadata_corrected.RData")
probes_coords <- read.csv("output/probe_alignment/probes_final_usable_with_coords.csv")

## ============================================================
## Build the autosomal-only matrix and run the same comparison
## ============================================================

betas_filtered_auto <- filter_autosomal_probes(betas_filtered, probes_coords,
                                               sex_chr = "mscaf_a1_x")

matrix_auto <- as.data.frame(t(betas_filtered_auto[, -1]))
colnames(matrix_auto) <- betas_filtered_auto$Probe_ID

n_total_cpgs <- nrow(betas_filtered)
n_auto_cpgs  <- nrow(betas_filtered_auto)
message("Autosomal-only matrix: ", n_auto_cpgs, " CpGs (", n_total_cpgs - n_auto_cpgs,
        " sex-chromosome CpGs removed out of ", n_total_cpgs, " total)")

auto_data <- subset_samples(matrix_auto, meta, ids = rownames(matrix_auto))
x_auto <- auto_data$x
y_auto <- auto_data$y

results_auto <- run_clock_comparison(
  x_auto, y_auto, meta, label = "allsamples_autosomal",
  fill_col = "Sex", fill_values = c(clrs[6], clrs[11])
)

samples_auto     <- results_auto$samples
best_method_auto <- results_auto$best_method
core_cpgs_auto   <- results_auto$core_cpgs

## ============================================================
## Compare against the full (all-CpG) clock from the main pipeline
## ============================================================

out_loocv_all  <- readRDS("output/output_loocv_glmnet_allsamples.rds")
out_loiocv_all <- readRDS("output/output_loiocv_glmnet_allsamples.rds")

comparison <- data.frame(
  cpg_set = rep(c("all_cpgs", "autosomal_only"), each = 2),
  method  = rep(c("loocv", "loiocv"), times = 2),
  mae  = c(out_loocv_all$mae,  out_loiocv_all$mae,
           results_auto$cv_outputs$loocv$mae,  results_auto$cv_outputs$loiocv$mae),
  rmse = c(out_loocv_all$rmse, out_loiocv_all$rmse,
           results_auto$cv_outputs$loocv$rmse, results_auto$cv_outputs$loiocv$rmse),
  cor  = c(out_loocv_all$cor,  out_loiocv_all$cor,
           results_auto$cv_outputs$loocv$cor,  results_auto$cv_outputs$loiocv$cor),
  r2   = c(out_loocv_all$r2,   out_loiocv_all$r2,
           results_auto$cv_outputs$loocv$r2,   results_auto$cv_outputs$loiocv$r2)
)

print(comparison)
write.csv(comparison, "output/clock_comparison_all_vs_autosomal.csv", row.names = FALSE)

## ---- Quick visual comparison of MAE across the four models ----
p_compare <- ggplot(comparison, aes(x = method, y = mae, fill = cpg_set)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  labs(x = "CV method", y = "Mean absolute error (years)",
       fill = "CpG set", title = "Clock performance: all CpGs vs. autosomal-only") +
  theme_minimal()

print(p_compare)
ggsave("plots/plot_comparison_all_vs_autosomal_mae.png", p_compare, width = 8, height = 6)

### Does sex still affect the residuals?
samples     <- results_auto$samples

## ---- Sex effect on residuals (all-CpG clock) ----
print(summary(lm(residual_loocv  ~ Sex, data = samples)))
print(summary(lm(residual_loocv  ~ Sex + Age, data = samples)))
