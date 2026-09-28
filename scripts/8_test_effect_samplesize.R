# the male-specific clock performs better than the combined clock, yet the female-specific clock did not
# is this due to variation in sample size?
# packages
pacman::p_load(data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4)

# set theme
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

all_data <- subset_samples(matrix, meta, ids = rownames(matrix))
x <- all_data$x
y <- all_data$y


### first - performance male clock if n males = n females ####

male_ids   <- meta$SID[meta$Sex == "Male" & meta$SID != "AGP10195"]  # known outlier excluded

random_nr <- sample(1:1000, 50, replace=T)
n_iter = 50
out <- data.frame()
for (i in 1:n_iter){
  set.seed(random_nr[i])
  sub_male_ids <- sample(male_ids, 49, replace = T)
  male_data   <- subset_samples(matrix, meta, sub_male_ids)
  out_male   <- run_clock_cv(male_data$x, male_data$y, meta, method = "loocv", label = paste0("males_sub_", i))
  performance <- data.frame(run = i, mae = out_male$mae, rmse = out_male$rmse, cor = out_male$cor, r2 = out_male$r2)
  out <- rbind(out, performance)
}

out

#### second - iterate over samples sizes to map predictive power ####

## ============================================================
## Run the sample size sweep
## ============================================================
male_ids   <- meta$SID[meta$Sex == "Male" & meta$SID != "AGP10195"]  # known outlier excluded
female_ids <- meta$SID[meta$Sex == "Female"]

matrix_f <- matrix[rownames(matrix) %in% female_ids, , drop = FALSE]
matrix_m <- matrix[rownames(matrix) %in% male_ids, , drop = FALSE]

sample_sizes_f <- c(10,20, 30, 40)
list_random_f <- list()
for (i in sample_sizes_f){
  female_subset <- subset_samples(matrix, meta, sample(female_ids, i))
  out_female_subset <- run_clock_cv(female_subset$x, female_subset$y, meta, method = "loocv", label = paste0("females_", i))
  list_random_f[[i]] <- out_female_subset
}

sum_f <- data.frame(n = sample_sizes_f,
                  mae = c(list_random_f[[10]]$mae,
                              list_random_f[[20]]$mae,
                              list_random_f[[30]]$mae,
                              list_random_f[[40]]$mae),
                  rmse = c(list_random_f[[10]]$rmse,
                           list_random_f[[20]]$rmse,
                           list_random_f[[30]]$rmse,
                           list_random_f[[40]]$rmse),
                  cor = c(list_random_f[[10]]$cor,
                           list_random_f[[20]]$cor,
                           list_random_f[[30]]$cor,
                           list_random_f[[40]]$cor),
                  r2 = c(list_random_f[[10]]$r2,
                          list_random_f[[20]]$r2,
                          list_random_f[[30]]$r2,
                          list_random_f[[40]]$r2))



male_random_10 <- subset_samples(matrix, meta, sample(male_ids, 10))
female_random_10 <- subset_samples(matrix, meta, sample(female_ids, 10))

out_male_10   <- run_clock_cv(male_data$x, male_data$y, meta, method = "loocv", label = "males")
out_female <- run_clock_cv(female_data$x, female_data$y, meta, method = "loocv", label = "females")


write.csv(sample_size_results, "output/sample_size_effect_loocv.csv", row.names = FALSE)

## ============================================================
## Plots
## ============================================================

plot_sample_size_effect(sample_size_results, metric = "mae",
                        save_path = "plots/sample_size_effect_mae.png")
plot_sample_size_effect(sample_size_results, metric = "rmse",
                        save_path = "plots/sample_size_effect_rmse.png")
plot_sample_size_effect(sample_size_results, metric = "cor",
                        save_path = "plots/sample_size_effect_cor.png")
plot_sample_size_effect(sample_size_results, metric = "r2",
                        save_path = "plots/sample_size_effect_r2.png")

## ---- Summary table (mean +/- SD per sample size) ----
sample_size_summary <- sample_size_results %>%
  group_by(sample_size) %>%
  summarise(
    n_iter    = n(),
    mae_mean  = mean(mae),  mae_sd  = sd(mae),
    rmse_mean = mean(rmse), rmse_sd = sd(rmse),
    cor_mean  = mean(cor),  cor_sd  = sd(cor),
    r2_mean   = mean(r2),   r2_sd   = sd(r2),
    .groups = "drop"
  )

print(sample_size_summary)
write.csv(sample_size_summary, "output/sample_size_effect_summary.csv", row.names = FALSE)
