### here we will build the lock using glmnet ###
# packages
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4)

# set theme
source("scripts/theme_ggplot.R")

# load filtered data

load(file = "data/preprocessed/betas_filtered.RData")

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
source("scripts/functions/function_loiocv_glmnet.R")
out_loocv <- loocv_glmnet_clock(x = x, y = y, meta = meta)
out_loiocv <- loiocv_glmnet_clock(x = x, y = y, meta = meta)
save(out_loocv, file = "output/output_loocv_glmnet_allsamples.RData")
save(out_loiocv, file = "output/output_loiocv_glmnet_allsamples.RData")

df_pred_loocv <- data.frame(SID = out_loocv$sample_id, pred_loocv = out_loocv$predictions)
df_pred_loiocv <- data.frame(SID = out_loiocv$sample_id, pred_loiocv = out_loiocv$predictions)

samples <- left_join(samples, df_pred_loocv, by = "SID")
samples <- left_join(samples, df_pred_loiocv, by = "SID")

ggplot(samples, aes(x = Age, y = pred_loocv)) + 
  geom_point(shape = 21, size = 3, col = "black", position="jitter", aes(fill = Sex)) + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  scale_fill_manual(values = c(clrs[6], clrs[11])) -> plot_clock_all_loocv

plot_clock_all_loocv

ggsave(plot_clock_all_loocv, file = "plots/plot_clock_out_allsamples_loocv.png", width=12, height=10)

ggplot(samples, aes(x = Age, y = pred_loiocv)) + 
  geom_point(shape = 21, size = 3, col = "black", position="jitter", aes(fill = Sex)) + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  scale_fill_manual(values = c(clrs[6], clrs[11])) -> plot_clock_all_loiocv

plot_clock_all_loiocv

ggsave(plot_clock_all_loiocv, file = "plots/plot_clock_out_allsamples_loiocv.png", width=12, height=10)


## compare loocv + loiocv

out_loocv$r2
out_loocv$cor
out_loocv$rmse
out_loocv$mae

out_loiocv$r2
out_loiocv$cor
out_loiocv$rmse
out_loiocv$mae #loocv seemed to have performed better

samples$diff_loocv <- samples$Age - samples$pred_loocv
samples$diff_loiocv <- samples$Age - samples$pred_loiocv

# residuals

model_loocv <- lm(pred_loocv ~ Age, data = samples)
df_pred_loocv$residual_loocv <- residuals(model_loocv)[match(df_pred_loocv$SID, samples$SID)]

samples <- left_join(samples, df_pred_loocv[,c("SID", "residual_loocv")], by = "SID")

model_loiocv <- lm(pred_loiocv ~ Age, data = samples)
df_pred_loiocv$residual_loiocv <- residuals(model_loiocv)[match(df_pred_loiocv$SID, samples$SID)]

samples <- left_join(samples, df_pred_loiocv[,c("SID", "residual_loiocv")], by = "SID")

prediction <- samples[,c("SID", "Age", "pred_loocv", "diff_loocv", "residual_loocv", "pred_loiocv", "diff_loiocv", "residual_loiocv")]
save(prediction, file = "output/predicted_ages.RData")

summary(lm(residual_loocv ~ Sex, data = samples)) # ns
summary(lm(residual_loocv ~ Sex + Age, data = samples)) # ns

summary(lm(residual_loiocv ~ Sex, data = samples)) #ns
summary(lm(residual_loiocv ~ Sex + Age, data = samples)) #ns

####  final model - loocv

# choose best alpha and lambda
final_alpha_loocv  <- median(out_loocv$best_alpha_per_sample)
final_lambda_loocv <- median(out_loocv$best_lambda_per_sample)

# impute on all data
# choose oldest ID from repeated ones like within the LOOCV function
meta_oldest <- meta %>%
  group_by(uniqueID) %>%
  slice_max(order_by = Age, n = 1, with_ties = FALSE) %>%
  ungroup()

select <- rownames(x) %in% meta_oldest$SID

x_loocv <- x[select, , drop = FALSE]
y_loocv <- y[select]
ids_full <- meta$uniqueID[match(rownames(x), meta$SID)]
ids_loocv <- ids_full[select]

x_final_loocv <- x_loocv
col_means_loocv <- colMeans(x_final_loocv, na.rm = TRUE)

for (j in seq_len(ncol(x_final_loocv))) {
  x_final_loocv[is.na(x_final_loocv[, j]), j] <- col_means_loocv[j]
}

# build final model
final_model_loocv <- glmnet(x = x_final_loocv,
                            y = y_loocv,
                            alpha = final_alpha_loocv,
                            lambda = final_lambda_loocv,
                            standardize = T)

save(final_model_loocv, file = "output/final_model_loocv.RData")

#extract coef
coef_mat_loocv <- as.matrix(coef(final_model_loocv))

coef_df_loocv <- data.frame(
  CpG = rownames(coef_mat_loocv),
  coefficient = coef_mat_loocv[, 1]
)

coef_df_loocv <- coef_df_loocv[coef_df_loocv$coefficient != 0, ]
rownames(coef_df_loocv) <- NULL
coef_df_loocv <- coef_df_loocv %>% mutate(coef_bi = as.factor(case_when(
  coefficient > 0 ~ "positive",
  coefficient < 0 ~ "negative"
))) # 100 cpgs

save(coef_df_loocv, file = "output/clock/clock_coef_all_loocv.RData")

##### final model - loiocv

# choose best alpha and lambda
final_alpha_loiocv  <- median(out_loiocv$best_alpha_per_sample)
final_lambda_loiocv <- median(out_loiocv$best_lambda_per_sample)

# impute
x_means <- colMeans(x, na.rm = TRUE)

for (j in seq_len(ncol(x))) {
  x[is.na(x[, j]), j] <- x_means[j]
}

# build final model
final_model_loiocv <- glmnet(x = x,
                             y = y,
                             alpha = final_alpha_loiocv,
                             lambda = final_lambda_loiocv,
                             standardize = T)

save(final_model_loiocv, file = "output/final_model_loiocv.RData")

#extract coef
coef_mat_loiocv <- as.matrix(coef(final_model_loiocv))

coef_df_loiocv <- data.frame(
  CpG = rownames(coef_mat_loiocv),
  coefficient = coef_mat_loiocv[, 1]
)

coef_df_loiocv <- coef_df_loiocv[coef_df_loiocv$coefficient != 0, ]
rownames(coef_df_loiocv) <- NULL
coef_df_loiocv <- coef_df_loiocv %>% mutate(coef_bi = as.factor(case_when(
  coefficient > 0 ~ "positive",
  coefficient < 0 ~ "negative"
))) # 194 cpgs

save(coef_df_loiocv, file = "output/clock/clock_coef_all_loiocv.RData")

#### per sex ####

males <- meta$SID[which(meta$Sex=="Male" & meta$SID !="AGP10195")]
females <- meta$SID[which(meta$Sex=="Female")]

matrix_male <-matrix %>%
  filter(rownames(matrix) %in% males) #n = 80
matrix_female <-matrix %>%
  filter(rownames(matrix) %in% females) # n = 50

samples_male <- meta[match(rownames(matrix_male), meta$SID), ]
samples_female <- meta[match(rownames(matrix_female), meta$SID), ]

x_male <- as.matrix(matrix_male)
y_male <- as.numeric(samples_male$Age)

x_female <- as.matrix(matrix_female)
y_female <- as.numeric(samples_female$Age)

#### adults ####

adults <- meta$SID[which(meta$Age>0)]

matrix_adults <-matrix %>%
  filter(rownames(matrix) %in% adults) #n = 118

samples_adults <- meta[match(rownames(matrix_adults), meta$SID), ]

x_adults <- as.matrix(matrix_adults)
y_adults <- as.numeric(samples_adults$Age)

#### cv per sex ####
# male
out_male <- loocv_glmnet_clock(x = x_male, y = y_male, metadata=meta)
save(out_male, file = "output/output_loocv_glmnet_males.RData")

df_out_male <- data.frame(SID = out_male$sample_id, pred_age = out_male$predictions)

samples_male <- left_join(samples_male, df_out_male, by = "SID")

ggplot(samples_male, aes(x = Age, y = pred_age)) + geom_point(shape = 21, size = 3, fill = clrs[7],col = "black") + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_male

plot_clock_male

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

# female
out_female <- loocv_glmnet_clock(x = x_female, y = y_female, metadata=meta)
save(out_female, file = "output/output_loocv_glmnet_females.RData")

samples_female <- cbind(samples_female, pred_age = out_female$predictions)

ggplot(samples_female, aes(x = Age, y = pred_age)) + geom_point(shape = 21, size = 3, fill = clrs[6], col = "black") + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_female

plot_clock_female

ggsave(plot_clock_female, file = "plots/plot_clock_out_females.png", width=12, height=10)

# final model 
# choose best alpha and lambda
final_alpha_female  <- median(out_female$best_alpha_per_sample)
final_lambda_female <- median(out_female$best_lambda_per_sample)

# impute on all data
x_final_female <- x_female
col_means_female <- colMeans(x_final_female, na.rm = TRUE)

for (j in seq_len(ncol(x_final_female))) {
  x_final_female[is.na(x_final_female[, j]), j] <- col_means_female[j]
}

# build final model
final_model_female <- glmnet(x = x_final_female,
                             y = y_female,
                             alpha = final_alpha_female,
                             lambda = final_lambda_female,
                             standardize = T)

#extract coef
coef_mat_female <- as.matrix(coef(final_model_female))

coef_df_female <- data.frame(
  CpG = rownames(coef_mat_female),
  coefficient = coef_mat_female[, 1]
)

coef_df_female <- coef_df_female[coef_df_female$coefficient != 0, ]
rownames(coef_df_female) <- NULL
coef_df_female <- coef_df_female %>% mutate(coef_bi = as.factor(case_when(
  coefficient > 0 ~ "positive",
  coefficient < 0 ~ "negative"
)))
summary(coef_df_female$coef_bi)

### adults only? ####

# adult
out_adult <- loocv_glmnet_clock(x = x_adults, y = y_adults)

save(out_adult, file = "output/output_loocv_glmnet_adults.RData")

# MAE = 2.10, RMSE = 2.79, Pearson's correlation = 0.31, R2 = 0.09
samples_adult <- cbind(samples_adults, pred_age = out_adult$predictions)

ggplot(samples_adult, aes(x = Age, y = pred_age)) + geom_point(shape = 21, size = 3, col = "black") + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_adult

plot_clock_adult

ggsave(plot_clock_adult, file = "plots/plot_clock_out_adults.png", width=12, height=10)

#### Then: bootstrap - consistent selection of the same CpG sites? ######

source("scripts/functions/function_bootstrap.R")

#### all samples
boot_all <- bootstrap_cpg_stability(x = x, y = y, alpha = final_alpha_loocv, lambda = final_lambda_loocv, n_boot = 500, seed = 123)

ggplot(boot_all, aes(x = stability)) +
  geom_histogram(binwidth = 0.05, fill = "steelblue", color = "white") +
  labs(
    x = "Bootstrap stability (proportion of models selected)",
    y = "Number of CpGs",
    title = "CpG selection stability across bootstrap models"
  ) +
  theme_minimal()

save(boot_all, file = "output/bootstrap_allsamples.RData")

final_coef <- as.matrix(coef(final_model_loocv))[-1, , drop = FALSE]

coef_df <- data.frame(
  CpG = rownames(final_coef),
  coefficient = final_coef[, 1]
)

plot_df <- left_join(boot_all, coef_df, by = "CpG")

ggplot(subset(plot_df, abs(coefficient) > 0), 
       aes(x = stability, y = abs(coefficient))) +
  geom_point(alpha = 0.6, size = 2) +
  labs(
    x = "Bootstrap stability",
    y = "Absolute coefficient size",
    title = "Stability vs effect size of CpGs"
  ) 

## only males

boot_males <- bootstrap_cpg_stability(x = x, y = y, alpha = final_alpha_male, lambda = final_lambda_male , n_boot = 500, seed = 123)

ggplot(boot_males, aes(x = stability)) +
  geom_histogram(binwidth = 0.05, fill = "steelblue", color = "white") +
  labs(
    x = "Bootstrap stability (proportion of models selected)",
    y = "Number of CpGs",
    title = "CpG selection stability across bootstrap models"
  ) +
  theme_minimal()

save(boot_males, file = "output/bootstrap_males.RData")

final_coef_males <- as.matrix(coef(final_model_male))[-1, , drop = FALSE]

coef_df_males <- data.frame(
  CpG = rownames(final_coef_males),
  coefficient = final_coef_males[, 1]
)

plot_df_males <- left_join(boot_males, coef_df, by = "CpG")

ggplot(subset(plot_df_males, abs(coefficient) > 0), 
       aes(x = stability, y = abs(coefficient))) +
  geom_point(alpha = 0.6, size = 2) +
  labs(
    x = "Bootstrap stability",
    y = "Absolute coefficient size",
    title = "Stability vs effect size of CpGs"
  ) 


# plot repeated IDs
males_core_cpgs <- subset(plot_df_males, stability >= 0.7 & !is.na(coefficient))

data_males_core_cpgs <- matrix[,males_core_cpgs$CpG]
data_males_core_cpgs <- rownames_to_column(data_males_core_cpgs, var = "SID")
data_males_core_cpgs <- left_join(data_males_core_cpgs, meta[,c("SID", "uniqueID", "Age", "Sex")])

data_males_core_cpgs_rep <- data_males_core_cpgs %>%
  group_by(uniqueID) %>%
  filter(n() > 1) %>%
  ungroup()

# wide to long
changes <- data_males_core_cpgs_rep %>%
  pivot_longer(
    cols = starts_with("cg"),
    names_to = "probe",
    values_to = "methylation"
  )

save(changes, file = "output/clock/changes_males_core.RData")

# add coef info
changes <- changes %>%
  left_join(males_core_cpgs, by = c("probe" = "CpG")) %>%
  mutate(
    line_type = ifelse(coefficient >= 0, "positive", "negative")
  )
# get unique IDs
ids <- unique(changes$uniqueID)

# create empty list to store plots
plots <- list()

# loop over IDs to have a plot per ID
for (id in ids) {
  
  p <- changes %>%
    filter(uniqueID == id) %>%
    ggplot(aes(x = Age, y = methylation, color = probe, group = probe)) +
    geom_point(aes(size=abs(coefficient))) +
    geom_line(aes(linetype = line_type)) +
    scale_color_viridis_d(option="D")+
    scale_linetype_manual(
      values = c("positive" = "solid", "negative" = "dotted")) +
    labs(
      title = paste("Methylation vs Age for", id),
      x = "Age",
      y = "Methylation",
      col = "Probe",
      linetype = "CpG coefficient",
      size = "Absolute CpG coefficient"
    )
  
  # store plot in list with ID name
  plots[[id]] <- p
}

# access plot for a specific ID
plots[[1]]
plots[[2]]
plots[[3]]
plots[[4]]
plots[[5]]
plots[[6]]
plots[[7]]
plots[[8]]
plots[[9]]

# plot most extreme CpGs
left_join(data.frame(SID = rownames(matrix), cpg = matrix$cg14789659), meta[,c("SID", "uniqueID", "Age", "Sex")],by="SID") %>%
  ggplot(aes(x = Age, y = cpg)) + geom_point() + labs(x = "Age", y = "CpG methylation")

left_join(data.frame(SID = rownames(matrix), cpg = matrix$cg07254032), meta[,c("SID", "uniqueID", "Age", "Sex")],by="SID") %>%
  ggplot(aes(x = Age, y = cpg)) + geom_point() + labs(x = "Age", y = "CpG methylation")

left_join(data.frame(SID = rownames(matrix), cpg = matrix$cg25148589), meta[,c("SID", "uniqueID", "Age", "Sex")],by="SID") %>%
  ggplot(aes(x = Age, y = cpg)) + geom_point() + labs(x = "Age", y = "CpG methylation")

left_join(data.frame(SID = rownames(matrix), cpg = matrix$cg20026415), meta[,c("SID", "uniqueID", "Age", "Sex")],by="SID") %>%
  ggplot(aes(x = Age, y = cpg)) + geom_point() + labs(x = "Age", y = "CpG methylation")



