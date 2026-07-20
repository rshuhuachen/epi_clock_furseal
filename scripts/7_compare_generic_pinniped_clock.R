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

matrix <- as.data.frame(t(betas_filtered[,-1]))
colnames(matrix) <- betas_filtered$Probe_ID
samples <- meta[match(rownames(matrix), meta$SID), ]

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
                                 "value" = c(mean(abs(samples$Age - samples$DNAmAge_Pinniped_Blood), na.rm=T),
                                             sqrt(mean((samples$Age - samples$DNAmAge_Pinniped_Blood)^2,na.rm=T)),
                                             cor(samples$Age, samples$DNAmAge_Pinniped_Blood, use="complete"),
                                             mean(abs(samples$Age - samples$DNAmAge_Seal_Blood), na.rm=T),
                                             sqrt(mean((samples$Age - samples$DNAmAge_Seal_Blood)^2,na.rm=T)),
                                             cor(samples$Age, samples$DNAmAge_Seal_Blood, use="complete"),
                                             mean(abs(samples$Age - samples$DNAmAge_Pinniped_BloodSkin), na.rm=T),
                                             sqrt(mean((samples$Age - samples$DNAmAge_Pinniped_BloodSkin)^2,na.rm=T)),
                                             cor(samples$Age, samples$DNAmAge_Pinniped_BloodSkin, use="complete"),
                                             mean(abs(samples$Age - samples$DNAmAge_SealBloodSkin), na.rm=T),
                                             sqrt(mean((samples$Age - samples$DNAmAge_SealBloodSkin)^2,na.rm=T)),
                                             cor(samples$Age, samples$DNAmAge_SealBloodSkin, use="complete")))


ggplot(samples, aes(x = Age, y = DNAmAge_Pinniped_Blood)) + geom_point() + geom_smooth(method = "lm", colour = clrs[10])
