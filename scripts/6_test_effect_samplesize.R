# the male-specific clock performs better than the combined clock, yet the female-specific clock did not
# is this due to variation in sample size?
# packages
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4, nestedcv)

# set theme
source("scripts/theme_ggplot.R")

# load filtered data

load(file = "data/preprocessed/betas_filtered.RData")
load(file = "output/preprocess/Probe_IDs_age_affected.RData")
betas_filtered_onlysig <- subset(betas_filtered, Probe_ID %in% age_cpgs$probe_id)

# metadata 
load(file = "data/metadata_corrected.RData") 

#### First model: use ALL filtered CpGs, both sexes, LOOCV ####
# need to pick a lambda: use glmnet and cv.glmnet
# elastic net: finds a small set of cpgs whose methylation best predicts age 
# while avoiding overfitting
# two penalties: 
# lasso, selects a small # of cpgs
# ridge: keeps correlated predictors but reduces their effect size
# alpha = 1 then lasso, alpha = 0 then ridge. 
# Strength of shrinkage with lambda

set.seed(1908)

# x: matrix, rows = samples, cols = CpGs (use M-values or Betas) 

# Samples = rows
matrix <- as.data.frame(t(betas_filtered[,-1]))
colnames(matrix) <- betas_filtered$Probe_ID
samples <- meta[match(rownames(matrix), meta$SID), ]

# x = CpG numeric matrix
# there are NA's for beta values with p > 0.05, but cv.glmnet requires complete data
# we will therefore impute NA values by replacing the NA with the mean of nonmissing values

### nooooo bc data leakage
# col_means <- apply(matrix, 2, function(x) mean(x, na.rm = TRUE))
# 
# for(i in 1:ncol(matrix)) {
#   matrix[is.na(matrix[,i]), i] <- col_means[i]
# }

x <- as.matrix(matrix)

# y = chronological age (could consider a transformation)
y <- as.numeric(samples$Age)

### use own function LOOCV + impute 
source("scripts/functions/function_loocv_glmnet.R")
#### per sex ####

males <- meta$SID[which(meta$Sex=="Male")]

matrix_male <-matrix %>%
  filter(rownames(matrix) %in% males) #n = 81

samples_male <- meta[match(rownames(matrix_male), meta$SID), ]

x_male <- as.matrix(matrix_male)
y_male <- as.numeric(samples_male$Age)

#### cv per sex ####
# male
out_male <- loocv_glmnet_clock(x = x_male, y = y_male)
save(out_male, file = "output/output_loocv_glmnet_males.RData")

# MAE = 1.60, RMSE = 2.03, Pearson correlation = 0.86, R2 = 0.74

samples_male <- cbind(samples_male, pred_age = out_male$predictions)

ggplot(samples_male, aes(x = Age, y = pred_age)) + geom_point(shape = 21, size = 3, fill = clrs[7],col = "black") + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_male

ggsave(plot_clock_male, file = "plots/plot_clock_out_males.png", width=12, height=10)

# final model

# choose best alpha and lambda
final_alpha_male  <- median(out_male$best_alpha_per_sample)
final_lambda_male <- median(out_male$best_lambda_per_sample)

# impute on all data
x_final_male <- x_male
col_means_male <- colMeans(x_final_male, na.rm = TRUE)

for (j in seq_len(ncol(x_final_male))) {
  x_final_male[is.na(x_final_male[, j]), j] <- col_means_male[j]
}

# build final model
final_model_male <- glmnet(x = x_final_male,
                           y = y_male,
                           alpha = final_alpha_male,
                           lambda = final_lambda_male,
                           standardize = T)

#extract coef
coef_mat_male <- as.matrix(coef(final_model_male))

coef_df_male <- data.frame(
  CpG = rownames(coef_mat_male),
  coefficient = coef_mat_male[, 1]
)

coef_df_male <- coef_df_male[coef_df_male$coefficient != 0, ]
rownames(coef_df_male) <- NULL
coef_df_male <- coef_df_male %>% mutate(coef_bi = as.factor(case_when(
  coefficient > 0 ~ "positive",
  coefficient < 0 ~ "negative"
)))
summary(coef_df_male$coef_bi)
