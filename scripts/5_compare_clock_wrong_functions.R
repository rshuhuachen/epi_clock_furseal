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
### Wrong: hyperparameter tuning with the full dataset instead of training dataset ####

out_wrong_full_tuning <- loocv_glmnet_clock_wrong_full_tuning(x = x, y = y)
save(out_wrong_full_tuning, file = "output/output_loocv_glmnet_allsamples.RData")