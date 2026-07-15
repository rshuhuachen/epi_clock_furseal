#### Comparing clock

source("scripts/functions/function_wrong_clock.R")

### in our function, we make sure to only use the partial dataset to tune hyperparameters, we use the same folds for alpha tuning, 
# and we impute only using the training data

# to understand the importance of these steps, we now compare the output to functions that do one of the three things wrong

# load packages
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4, nestedcv)

# set theme
source("scripts/theme_ggplot.R")

# load filtered data

load(file = "data/preprocessed/betas_filtered.RData")

# metadata 
load(file = "data/metadata_corrected.RData") 

set.seed(1908)

matrix <- as.data.frame(t(betas_filtered[,-1]))
colnames(matrix) <- betas_filtered$Probe_ID
samples <- meta[match(rownames(matrix), meta$SID), ]

x <- as.matrix(matrix)
y <- as.numeric(samples$Age)


### Wrong: imputation on the full dataset instead of within the inner folds ####
out_wrong_impute <- loocv_glmnet_clock_wrong_full_imputation(x = x, y = y)
save(out_wrong_impute, file = "output/output_wrong_impute_alldata.RData")

### Wrong: imputation full dataset + hyperparameter tuning with the full dataset instead of training dataset ####

out_wrong_full_tuning <- loocv_glmnet_clock_wrong_full_tuning(x = x, y = y)
save(out_wrong_full_tuning, file = "output/output_wrong_full_tuning_alldata.RData")
# mae = 1.74
# rmse = 2.34
# cor = 0.84
# r2 = 0.70

### Wrong: unfixed folds

out_wrong_unfixed_folds <- loocv_glmnet_clock_wrong_unfixed_folds(x = x, y = y)
save(out_wrong_unfixed_folds, file = "output/output_wrong_unfixed_folds_alldata.RData")

### Wrong: all

out_wrong_all <- loocv_glmnet_clock_all_wrong(x = x, y = y)
save(out_wrong_all, file = "output/output_wrong_all_alldata.RData")

### compare the wrong ones #####
compare_wrong <- data.frame("clock" = c(rep("Wrong impute", 4), rep("Wrong impute + full tuning", 4),
                                             rep("Unfixed folds", 4),rep("All wrong", 4)), 
                                 "what" = c(rep(c("MAE", "RSME", "cor", "r2"), times=4)),
                                 "value" = c(out_wrong_impute$mae, out_wrong_impute$rmse, out_wrong_impute$cor, out_wrong_impute$r2,
                                             out_wrong_full_tuning$mae, out_wrong_full_tuning$rmse, out_wrong_full_tuning$cor, out_wrong_full_tuning$r2,
                                             out_wrong_unfixed_folds$mae, out_wrong_unfixed_folds$rmse, out_wrong_unfixed_folds$cor, out_wrong_unfixed_folds$r2,
                                             out_wrong_all$mae, out_wrong_all$rmse, out_wrong_all$cor, out_wrong_all$r2))
                                             



#### Compare pinniped clock ######
pinni <- readxl::read_excel("data/robeck_etal_epiclock_pinnipeds.xlsx", sheet=1, col_names = F)

# Extract intercept 
intercept <- pinni[1, 2]

# Extract CpG coefficients 
coef_cpg <- pinni[-1,]

probe_names <- coef_cpg[,1]
betas <- coef_cpg[,2]

# Match probes between clock and data 
common_probes <- intersect(probe_names$...1, betas_filtered$Probe_ID)
length(common_probes) #all 30 included

# subset and align
coef_matched <- coef_cpg[match(common_probes, probe_names$...1), ]
meth_matched <- subset(betas_filtered, Probe_ID %in% common_probes)
rownames(meth_matched) <- meth_matched$Probe_ID
meth_matched$Probe_ID <- NULL

# impute
means <- rowMeans(meth_matched, na.rm = TRUE)

for (j in seq_len(ncol(meth_matched))) {
  meth_matched[is.na(meth_matched[, j]), j] <- means[j]
}

# compute predictions
beta_vec <- coef_matched[,2]

preds <- as.vector(intercept$...2) + t(meth_matched) %*% beta_vec$...2

samples <- cbind(samples, pred_age_pinni = preds)

ggplot(samples, aes(x = Age, y = pred_age_pinni.V1)) + geom_point(shape = 21, size = 3, col = "black",aes(fill = Sex)) + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  scale_fill_manual(values = c(clrs[6], clrs[7])) 

mae <- mean(abs(samples$pred_age_pinni.V1 - samples$Age),na.rm=T)
rmse <- sqrt(mean((samples$pred_age_pinni.V1 - samples$Age)^2,na.rm=T))
cor_val <- cor(samples$pred_age_pinni.V1, samples$Age, use="complete")
r2 <- cor_val^2

## foundation
foundation <- read.csv("foundation/ResultsClock/ResultsClock/www/mammalianarray_default_sealpredictions.csv")
samples <- left_join(samples, foundation, by = c("SID" = "SampleID"))

compare_foundation <- data.frame("clock" = c(rep("Pinniped blood", 3), rep("Seal blood", 3),
                                             rep("Pinniped blood skin", 3), rep("Seal blood skin", 3)), 
                                 "what" = c(rep(c("MAE", "RSME", "cor"), times=4)),
                                 "value" = c(mean(abs(samples$Age - samples$DNAmAge_Pinniped_Blood)),
                                             sqrt(mean(abs(samples$Age - samples$DNAmAge_Pinniped_Blood))),
                                             cor(samples$Age, samples$DNAmAge_Pinniped_Blood),
                                             mean(abs(samples$Age - samples$DNAmAge_Seal_Blood)),
                                             sqrt(mean(abs(samples$Age - samples$DNAmAge_Seal_Blood))),
                                             cor(samples$Age, samples$DNAmAge_Seal_Blood),
                                             mean(abs(samples$Age - samples$DNAmAge_Pinniped_BloodSkin)),
                                             sqrt(mean(abs(samples$Age - samples$DNAmAge_Pinniped_BloodSkin))),
                                             cor(samples$Age, samples$DNAmAge_Pinniped_BloodSkin),
                                             mean(abs(samples$Age - samples$DNAmAge_SealBloodSkin)),
                                             sqrt(mean(abs(samples$Age - samples$DNAmAge_SealBloodSkin))),
                                             cor(samples$Age, samples$DNAmAge_SealBloodSkin)))

