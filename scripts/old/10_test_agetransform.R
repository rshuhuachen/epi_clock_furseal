# full clock with age sqrt

# packages
pacman::p_load(data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4, nestedcv)

# set theme
source("scripts/theme_ggplot.R")

# load filtered data

load(file = "data/preprocessed/betas_filtered.RData")

# metadata 
load(file = "data/metadata_corrected.RData") 

set.seed(1908)

# x: matrix, rows = samples, cols = CpGs (use M-values or Betas) 

# Samples = rows
matrix <- as.data.frame(t(betas_filtered[,-1]))
colnames(matrix) <- betas_filtered$Probe_ID
samples <- meta[match(rownames(matrix), meta$SID), ]

x <- as.matrix(matrix)

# y = chronological age (squared age)
y <- as.numeric(log(samples$Age)+1) #
y <- as.numeric(gsub("-Inf", "1", y))

### use o wn function LOOCV + impute 
source("scripts/functions/function_loocv_glmnet.R")

out <- loocv_glmnet_clock(x = x, y = y) 

# mae and rmse should be calculated on un-convered age
mean(abs(expm1(out$predictions) - expm1(out$observed))) #mae = 4.27
sqrt(mean((expm1(out$predictions) - expm1(out$observed))^2)) # mae = 6.25

#save(out, file = "output/output_loocv_glmnet_allsamples_transform_squared.RData")
save(out, file = "output/output_loocv_glmnet_allsamples_naturallog.RData")

# wtih ^2: mae = 38.4, rmse = 51.5, cor = 0.63, r2 = 0.39
# cor = 0.925, r2 = 0.856
samples <- cbind(samples, pred_age = out$predictions)

ggplot(samples, aes(x = Age, y = expm1(pred_age))) + geom_point(shape = 21, size = 3, col = "black",aes(fill = Sex)) + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  scale_fill_manual(values = c(clrs[6], clrs[7])) -> plot_clock_all

plot_clock_all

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