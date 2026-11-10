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
 