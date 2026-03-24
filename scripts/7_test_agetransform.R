# full clock with age sqrt

# packages
pacman::p_load(data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4, nestedcv)

# set theme
source("scripts/theme_ggplot.R")

# load filtered data

load(file = "data/preprocessed/betas_filtered.RData")
load(file = "output/preprocess/Probe_IDs_age_affected.RData")
betas_filtered_onlysig <- subset(betas_filtered, Probe_ID %in% age_cpgs$probe_id)

# metadata 
load(file = "data/metadata_corrected.RData") 

set.seed(1908)

# x: matrix, rows = samples, cols = CpGs (use M-values or Betas) 

# Samples = rows
matrix <- as.data.frame(t(betas_filtered[,-1]))
colnames(matrix) <- betas_filtered$Probe_ID
samples <- meta[match(rownames(matrix), meta$SID), ]

x <- as.matrix(matrix)

# y = chronological age (could consider a transformation)
y <- as.numeric(samples$Age)

### use own function LOOCV + impute 
source("scripts/functions/function_loocv_glmnet.R")

out <- loocv_glmnet_clock(x = x, y = y)
save(out, file = "output/output_loocv_glmnet_allsamples_transform.RData")

# 
samples <- cbind(samples, pred_age = out$predictions)

ggplot(samples, aes(x = Age, y = pred_age)) + geom_point(shape = 21, size = 3, col = "black",aes(fill = Sex)) + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  scale_fill_manual(values = c(clrs[6], clrs[7])) -> plot_clock_all

ggsave(plot_clock_all, file = "plots/plot_clock_out_allsamples_transform.png", width=12, height=10)

samples$residual_all <- samples$Age - samples$pred_age

summary(lm(residual_all ~ Sex, data = samples)) #ns

# final model

# choose best alpha and lambda
final_alpha  <- median(out$best_alpha_per_sample)
final_lambda <- median(out$best_lambda_per_sample)

# impute on all data
x_final <- x
col_means <- colMeans(x_final, na.rm = TRUE)

for (j in seq_len(ncol(x_final))) {
  x_final[is.na(x_final[, j]), j] <- col_means[j]
}

# build final model
final_model <- glmnet(x = x_final,
                      y = y,
                      alpha = final_alpha,
                      lambda = final_lambda,
                      standardize = T)