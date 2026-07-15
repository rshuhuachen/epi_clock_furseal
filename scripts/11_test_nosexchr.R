# full clock but leave out sex chromosomes

# packages
pacman::p_load(data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4, nestedcv)

# set theme
source("scripts/theme_ggplot.R")

# load filtered data

load(file = "data/preprocessed/betas_filtered.RData")
probes <- fread(file="data/chip/GPL28271-57075.txt")
autosomal <- subset(probes, Human.CHR != "chrX" & Human.CHR != "chrY")
betas_filtered_auto <- subset(betas_filtered, Probe_ID %in% autosomal$ID)

# metadata 
load(file = "data/metadata_corrected.RData") 

set.seed(1908)

# x: matrix, rows = samples, cols = CpGs (use M-values or Betas) 

# Samples = rows
matrix <- as.data.frame(t(betas_filtered_auto[,-1]))
colnames(matrix) <- betas_filtered_auto$Probe_ID
samples <- meta[match(rownames(matrix), meta$SID), ]

x <- as.matrix(matrix)

# y = chronological age (could consider a transformation)
y <- as.numeric(samples$Age)

### use own function LOOCV + impute 
source("scripts/functions/function_loocv_glmnet.R")

out_auto <- loocv_glmnet_clock(x = x, y = y)
save(out_auto, file = "output/output_loocv_glmnet_allsamples_autosomal.RData")

# mae = 1.84, 2.48 = rmse, cor = 0.82, r2 = 0.67
samples <- cbind(samples, pred_age = out_auto$predictions)

ggplot(samples, aes(x = Age, y = pred_age)) + geom_point(shape = 21, size = 3, col = "black",aes(fill = Sex)) + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  scale_fill_manual(values = c(clrs[6], clrs[7])) -> plot_clock_all
plot_clock_all

ggsave(plot_clock_all, file = "plots/plot_clock_out_allsamples_auto.png", width=12, height=10)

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