##################################### FILTERING  ###############################

idat_dir <- "data"
manifest_csv <- "C:/Users/Noemi/Desktop/EPICLOCK/data/Horvath_packages/HorvathMammal40.CanonicalManifest.3.2019.sesame.csv"
pkg_manifest_tgz <- "C:/Users/Noemi/Desktop/EPICLOCK/data/Horvath_packages/HorvathMammalMethylChip40manifest_0.2.2.tar.gz"  #foundation's package, not sure if I'll use it
pkg_anno_tgz<- "C:/Users/Noemi/Desktop/EPICLOCK/data/Horvath_packages/HorvathMammalMethylChip40anno.test.unknown_0.2.2.tar.gz" #foundation's package, not sure if I'll use it
sample_meta<-readRDS("C:/Users/Noemi/Desktop/EPICLOCK/data/Normalized_data/samples.RDS")


library(sesame)
library(data.table)
library(dplyr)
library(stringr)
library(data.table)
library(readr)
library(readxl)
library(glmnet)
library(ggplot2)

out_dir <- "C:/Users/Noemi/Desktop/EPICLOCK/data/Epigenetic_clock_data"

# load packages
pacman::p_load(MammalMethylClock, sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2)
devtools::install_github('ahaghani/EnsembleAge', ref='v0.99.1')

# load data
idat_dir <- "data/IDATs"  
manifest_csv <- "data/HorvathMammal40.CanonicalManifest.3.2019.sesame.csv"
pkg_manifest_tgz <- "../MammalianMethylationConsortium/Manifests and R packages/Archived.Rpackages/HorvathMammalMethylChip40manifest_0.2.2.tar.gz"  #foundation's package, not sure if I'll use it
pkg_anno_tgz <- "../MammalianMethylationConsortium/Manifests and R packages/Archived.Rpackages/HorvathMammalMethylChip40anno.test.unknown_0.2.2.tar.gz"  #foundation's package, not sure if I'll use it
sample_meta<-readRDS("data/NormalizedData/samples.RDS")

out_dir <- "output/noemi"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
data.table::fwrite(as.data.table(sample_meta),
                   file = file.path(out_dir, "sample_meta.csv"))

#Load idats

grn_files <- list.files(idat_dir, pattern = "_Grn.idat$", full.names = TRUE, recursive = TRUE)
prefixes <- sub("_Grn.idat$", "", grn_files)

has_red <- file.exists(paste0(prefixes, "_Red.idat"))
prefixes <- prefixes[has_red]

cat("N. of samples found:", length(prefixes), "\n")  #should be 144 samples

## ======================== Normalization ======================================== 

# Normalization function
normalize_one <- function(prefix) {betas <- sesame::openSesame(prefix)
  return(betas)
}

#Application to all the samples
beta_list <- lapply(prefixes, function(px) {
  cat("Normalizing:", basename(px), "...\n")
  normalize_one(px)
})


all_probes <- Reduce(union, lapply(beta_list, names))

# Create a matrix for the beta values
beta_mat <- matrix(NA_real_, nrow = length(all_probes), ncol = length(beta_list),
                   dimnames = list(all_probes, basename(prefixes)))

for (i in seq_along(beta_list)) {
  v <- beta_list[[i]]
  beta_mat[names(v), i] <- as.numeric(v)
}

cat("Beta Matrix dimensions:", nrow(beta_mat), "Probes x", ncol(beta_mat), "Samples\n")  # Beta Matrix dimensions: 38607 Probes x 144 Samples

saveRDS(beta_mat, file.path(out_dir, "beta_values_sesame.rds"))
data.table::fwrite(as.data.table(beta_mat, keep.rownames = "Probe_ID"),
                   file = file.path(out_dir, "beta_values_sesame.csv"))

## ======================= Pvalues =============================================

pvals = openSesame(idat_dir, func = pOOBAH, return.pval=TRUE)

saveRDS(pvals, file.path(out_dir, "detection_pvalues_sesame.rds")) 
data.table::fwrite(as.data.table(pvals, keep.rownames = "Probe_ID"),
                   file = file.path(out_dir, "detection_pvalues_sesame.csv"))


dim(pvals)  #38607   144

range(pvals, na.rm = TRUE) # 0 1 

## rename the columns of the beta matrix with Sample_IDs


meta <- read.csv("C:/Users/Noemi/Desktop/EPICLOCK/data/Normalized_data/sample_metadata.csv")
beta <- read.csv("C:/Users/Noemi/Desktop/EPICLOCK/data/Normalized_data/beta_values_sesame.csv",
                 check.names = FALSE)


map <- setNames(meta$SID, meta$chippos)

meta <- read.csv("output/noemi/sample_meta.csv")
beta <- read.csv("output/noemi/beta_values_sesame.csv",
                 check.names = FALSE)


map <- setNames(meta$SID, meta$ExtBasename)


columns <- colnames(beta)
columns_new <- ifelse(columns %in% names(map), map[columns], columns)
colnames(beta) <- columns_new

# save
write.csv(beta,
          "output/noemi/beta_values_sesame_SID.csv",
          row.names = FALSE)

##same with Pvalue matrix

pvals <- read.csv("output/noemi/detection_pvalues_sesame.csv",
                  check.names = FALSE)


map <- setNames(meta$SID, meta$ExtBasename)

columns <- colnames(pvals)
columns_new <- ifelse(columns %in% names(map), map[columns], columns)
colnames(pvals) <- columns_new

# save
write.csv(pvals,
          "output/noemi/detection_pvalues_sesame_SID.csv",
          row.names = FALSE)



## ====================== Keep probes that are in the Epiclock foundation's manifest ===============================

## For beta values...
beta <- read.csv("output/noemi/detection_pvalues_sesame_SID.csv",
          row.names = FALSE)

## ====================== Keep probes that are in the Epiclock foundation's manifest ===============================

## For beta values...
beta <- read.csv("output/noemi/beta_values_sesame_SID.csv", check.names = FALSE)
manifest <- read.csv(manifest_csv, check.names = FALSE)
common_probes <- intersect(beta$Probe_ID, manifest$Probe_ID)

# filter out 
beta_values <- beta[beta$Probe_ID %in% common_probes, ]

cat("Probes kept", nrow(beta_values), "out of", nrow(beta), "\n") #Probes kept 37554 out of 38607



## ... and for Pvals
common_probes <- intersect(pvals$Probe_ID, manifest$Probe_ID)

# filter out
p_values <- pvals[pvals$Probe_ID %in% common_probes, ]


cat("Kept probes:", nrow(p_values), "out of", nrow(pvals), "\n") #Kept probes: 37554 out of 38607


## ======================== filter out samples with more than 30% failed probes (Failed probe: Pvalue>0.01)===================
threshold <- 0.01

# Copy with "passed"/"failed"
p_marked <- p_values
p_marked[,-1] <- ifelse(p_values[,-1] > threshold, "failed", "passed")

#Percentage of failed probes per sample
perc_failed <- colMeans(p_marked[,-1] == "failed") * 100
summary(perc_failed)

# Samples with more than 30% failed probes
bad_samples <- names(perc_failed[perc_failed > 30])

print(bad_samples) #"AGM19045" "AGM20042" "AGF94081" "AGF03028" "AGP11417" "AGP02098" "AGF96023" "AGF95006" "AGF94131" "AGF94042" "AGM20015" "AGM01199" "AGF95124" "AGF01028" "AGF94008" "AGM14015" "AGP00152" 

good_samples <- names(perc_failed[perc_failed <= 30])
p_value_filtered <- p_marked[, c("Probe_ID", good_samples)]

p_values_matched <- p_values[
  p_values$Probe_ID %in% p_value_filtered$Probe_ID,
  c("Probe_ID", intersect(names(p_values), names(p_value_filtered)))
]


### ======================= Keep probes with Pvalue<0.05 in at least 95% of the samples ==================================
suppressWarnings({
  pvals_num <- as.data.frame(lapply(p_values_matched[,-1], as.numeric))
})

#Proportion of samples with p<0.05 per CpG
prop_good <- rowMeans(pvals_num < 0.05, na.rm = TRUE)
keep <- prop_good >= 0.95
p_values_filtered_strict <- p_values_matched[keep, ]
cat("Kept probes:", sum(keep), "out of", nrow(p_values_matched), "\n") #Kept probes: 30244 out of 37554

### ================================== Apply all the filters to the betas ==============================

common_cols <- intersect(names(beta_values), names(p_values_filtered_strict))
common_cols <- c("Probe_ID", setdiff(common_cols, "Probe_ID"))

beta_values_matched <- beta_values[
  beta_values$Probe_ID %in% p_values_filtered_strict$Probe_ID,
  common_cols
]
cat("Probes:", nrow(beta_values_matched),
    "Samples:", ncol(beta_values_matched) - 1, "\n") #Probes: 30244 Samples: 127 

#delete recaptures

drop_sid <- c("AGM03104","AGM09002","AGP98003","AGM16006","AGP07053",
              "AGM16055","AGP07471","AGM06119","AGP96041")

beta_values_matched <- beta_values_matched %>%
  select(-all_of(drop_sid))

### ====================================== PCA =================================================
D <- beta_values_matched[, -1]                   
D <- as.data.frame(lapply(D, as.numeric))       
D <- as.matrix(D)

## Remove not good probes
keep_noNA <- colSums(is.na(D)) == 0              
D <- D[, keep_noNA, drop = FALSE]

keep_var  <- apply(D, 2, var) > 0              
D <- D[, keep_var, drop = FALSE]

## 3) PCA
pca <- prcomp(D, scale. = TRUE)                  
expl <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
cat("Explained variance: PC1 =", round(expl[1],1), "%; PC2 =", round(expl[2],1), "%\n") #Explained variance: PC1 = 97 %; PC2 = 1.1 %

## 4) Plot PC1 vs PC2 
plot(pca$x[,1], pca$x[,2],
     xlab = paste0("PC1 (", round(expl[1],1), "%)"),
     ylab = paste0("PC2 (", round(expl[2],1), "%)"),
     main = "",
     pch = 19)
text(pca$x[,1], pca$x[,2], labels = rownames(pca$x), pos = 3, cex = 0.7)

## 5) Outlier 
scores <- pca$x[, 1:2]
z <- scale(scores)           # standardize PC1 and PC2
dist2d <- sqrt(rowSums(z^2))                      
thr <- mean(dist2d) + 3*sd(dist2d)   # threshold 3 SD
outliers <- names(dist2d)[dist2d > thr]

cat("Possible outliers (>3 SD on PC1–PC2):\n") #NULL
print(outliers)

### ================================== Hierarchical clustering =====================================

beta_final <- beta_values_matched 


# Numeric matrix Samples x CpG
mat <- as.matrix(beta_final[, -1])

# distance = 1 - correlation
dist_matrix <- as.dist(1 - cor(mat, use = "pairwise.complete.obs"))

# clustering
hc <- hclust(dist_matrix, method = "average")

# plot
plot(hc, main = "",
     xlab = "", sub = "", cex = 0.7)
abline(h = 0.8, col = "red", lwd = 2)  # threshold 0.8
clusters <- cutree(hc, h = 0.8)

main_cluster <- which.max(table(clusters))

# Samples that are not in the main cluster (good samples should appear in one big cluster)
outliers <- names(clusters[clusters != main_cluster]) #0
print(outliers)


#======== Add missing values from sample sheet to the metadata ============================



ss <- read_excel("data/AFS_Epiclock_ET0594.xlsx")
ss <- ss %>% rename(SID = `Sample Name/ID`)

sample_meta <- sample_meta %>%
  left_join(ss %>% select(SID, Age, Sex), by = "SID", suffix = c("", ".ss")) %>%
  mutate(
    Age = ifelse(is.na(Age) | Age == "", Age.ss, Age),
    Sex = ifelse(is.na(Sex) | Sex == "", Sex.ss, Sex)
  ) %>%
  select(-Age.ss, -Sex.ss)
 

############################### ELASTIC NET REGRESSION ##############################################

# Samples = rows
beta_t <- t(beta_final[,-1])
colnames(beta_t) <- beta_final$Probe_ID
sample_meta_sub <- sample_meta[match(rownames(beta_t), sample_meta$SID), ]

# X = CpG numeric matrix
X <- as.matrix(beta_t)

# y = cronological age
y <- as.numeric(sample_meta_sub$Age)



#========================== Divide in training and test set (70-30%, like in polar bear paper) ==============================
set.seed(123)  

n <- nrow(X)
train_index <- sample(1:n, size = 0.7*n)

X_train <- X[train_index, ]
X_test  <- X[-train_index, ]

y_train <- y[train_index]
y_test  <- y[-train_index]

#calculate the average for the Cpg sites of the training dataset and substitute NA values with them in both training set and test set
col_means <- apply(X_train, 2, function(x) mean(x, na.rm = TRUE))


for(i in 1:ncol(X_train)) {
  X_train[is.na(X_train[,i]), i] <- col_means[i]
}


for(i in 1:ncol(X_test)) {
  X_test[is.na(X_test[,i]), i] <- col_means[i]
}

#try different values of alpha from 0 to 1 and choose the best one
models <- list()

# Loop on alpha = 0, 0.05, 0.10, ..., 1.00
for (i in 0:20) {
  alpha_val <- i/20
  name <- paste0("alpha_", alpha_val)
  
  models[[name]] <- cv.glmnet(
    x = X_train,
    y = y_train,
    alpha = alpha_val,
    nfolds = 10,
    standardize = TRUE
  )
}

results <- data.frame()

for (i in 0:20) {
  alpha_val <- i/20
  name <- paste0("alpha_", alpha_val)
  
  # Predict using lambda.1se
  pred <- predict(
    models[[name]],
    s = models[[name]]$lambda.1se,
    newx = X_test
  )
  
  mse <- mean((y_test - pred)^2)
  
  results <- rbind(results,
                   data.frame(alpha = alpha_val, mse = mse))
}

print(results)
results[order(results$mse), ]


plot(results$alpha, results$mse, type="b",
     xlab="Alpha (Lasso ← → Ridge)",
     ylab="Test MSE",
     main="Performance vs Alpha")  #Best alpha is 0.8 (mse 6.057)!!

#### fit with alpha=0.8
fit <- cv.glmnet(
  x = X_train,
  y = y_train,
  alpha = 0.8,
  nfolds = 10,
  standardize = TRUE
)

## Predictions on the test set
pred <- as.numeric(predict(fit, newx = X_test, s = "lambda.min"))

## Metrics
r     <- cor(y_test, pred)
mae   <- median(abs(pred - y_test))
rmse  <- sqrt(mean((pred - y_test)^2))


cat("r =", round(r,3), "| MAE =", round(mae,2), "years | RMSE =", round(rmse,2), "years\n") #r = 0.863 | MAE = 1.52 years | RMSE = 2.45 years

cat("r =", round(r,3), "| MAE =", round(mae,2), "years | RMSE =", round(rmse,2), "years\n") 
#r = 0.863 | MAE = 1.52 years | RMSE = 2.45 years
#r = 0.857 | MAE = 1.03 years | RMSE = 2.52 years with alpha = 0.85

## Scatter plot
plot(y_test, pred, pch=19,
     xlab="Cronological age", ylab="Predicted age",
     main=paste("Elastic Net alpha=0.8 (test) — r=", round(r,3)))
abline(0,1,col="red",lwd=2)

## Selected CpGs and coefficients 
cf <- as.matrix(coef(fit, s = "lambda.min"))
sel <- cf[-1, 1] != 0
coef_tbl <- data.frame(Probe_ID = rownames(cf)[-1][sel],
                       Coef = cf[-1, 1][sel],
                       row.names = NULL)
cat("Selected CpGs:", nrow(coef_tbl), "\n") #Selected CpGs: 31
View(coef_tbl) 



#################################### LOOCV ################################################# 


n <- nrow(X)
pred_loocv <- numeric(n)

set.seed(123)

for (i in 1:n) {
  train_idx <- setdiff(1:n, i)
  test_idx <- i
  
  X_train <- X[train_idx, , drop=FALSE]
  y_train <- y[train_idx]
  
  X_test  <- X[test_idx, , drop=FALSE]
  
  ## calculate the average for the CpG sites of the training dataset and substitute NA values with them in both training set and test set
  col_means <- apply(X_train, 2, function(x) mean(x, na.rm=TRUE))
  
  for(j in 1:ncol(X_train)) {
    X_train[is.na(X_train[,j]), j] <- col_means[j]
    X_test[is.na(X_test[,j]), j]   <- col_means[j]
  }
  
## fit elastic net 
fit_i <- cv.glmnet(
x = X_train, 
y = y_train,
alpha = 0.8,
nfolds = 10,
standardize = TRUE
  )
  
## Prediction on the left out sample 
pred_loocv[i] <- predict(fit_i, newx = X_test, s = "lambda.min")
  
cat("LOOCV:", i, "/", n, "done\n")
}

# results LOOCV
cor_loocv <- cor(pred_loocv, y)
mae_loocv <- median(abs(pred_loocv - y))
rmse_loocv <- sqrt(mean((pred_loocv - y)^2))

cat("RMSE:", round(rmse_loocv,2), "years\n") #RMSE: 2.36 years
cat("Correlation:", round(cor_loocv,3), "\n") #Correlation: 0.836
cat("MAE:", round(mae_loocv,2), "years\n") #MAE: 1.36 years


plot(y, pred_loocv, pch=19,
     xlab="Chronological age", ylab="Predicted age (LOOCV)",
     main=paste("LOOCV r=", round(cor_loocv,3)))
abline(0,1,col="red",lwd=2)

############################################# FINAL MODEL ##################################################
#now we use all the samples to build the final clock

#need to check the data, glmnet doesn't work with NA/inf values
c_na   <- sum(is.na(X))
c_inf  <- sum(!is.finite(X))
c_allna <- sum(colSums(!is.na(X)) == 0)
c_zvar <- sum(apply(X, 2, function(v) var(v, na.rm=TRUE) == 0))

cat("NA:", c_na, " | Inf:", c_inf, " |  NA columns:", c_allna, " | Var=0:", c_zvar, "\n") #NA: 4296  | Inf: 4296  |  NA columns: 0  | Var=0: 0 


if (!is.matrix(X)) X <- as.matrix(X) # X needs to be a numeric matrix
storage.mode(X) <- "double" 
if (c_inf > 0) X[!is.finite(X)] <- NA  #tranform all inf in NA
if (c_allna > 0) X <- X[, colSums(!is.na(X)) > 0, drop = FALSE] #delete all NA columns
if (c_na > 0) {
  cm <- apply(X, 2, function(v) mean(v, na.rm=TRUE))
  for (j in seq_len(ncol(X))) {
    nas <- is.na(X[, j])
    if (any(nas)) X[nas, j] <- cm[j] #replace each NA with the column mean
  }
}
zv <- apply(X, 2, function(v) var(v)) == 0
if (any(zv)) X <- X[, !zv, drop = FALSE] #delete columns with variance = 0


#================================= FINAL FIT====================================

fit_final <- cv.glmnet(X, y, alpha = 0.8, nfolds = 10, standardize = TRUE)


# Final coefficients
coef_final <- as.matrix(coef(fit_final, s = "lambda.min"))

# selected CpGs and coefficients
sel_final <- coef_final[-1, 1] != 0
clock_table <- data.frame(
  Probe_ID = rownames(coef_final)[-1][sel_final],
  Coefficient = coef_final[-1, 1][sel_final]
)

# Intercept
intercept_final <- coef_final[1,1]

cat("Intercept:", intercept_final, "\n") #54.83011 
cat("Selected CpGs:", nrow(clock_table), "\n") #36


##save

write.csv(clock_table, "final_clock_coefficients.csv", row.names = FALSE)
saveRDS(fit_final, "final_clock_model.rds")

write.csv(clock_table, "output/noemi/final_clock_coefficients.csv", row.names = FALSE)
saveRDS(fit_final, "output/noemi/final_clock_model.rds")




#################################### FUNCTION ################################################################

predict_epigenetic_age <- function(beta_row) 
  {beta_used <- beta_row[clock_table$Probe_ID]
  age_pred <- intercept_final + sum(beta_used * clock_table$Coefficient) # Epigenetic age = intercept + sum(methylation levels*coefficients)
  return(age_pred)
}


########################################### PREDICTIONS ##############################################
pred_full <- apply(X, 1, predict_epigenetic_age)

results_final <- data.frame(
  SID = rownames(X),
  Age_real = y,
  Age_predicted = pred_full,
  AgeAccel = pred_full - y    #age acceleration = predicted age - real age ( >0 accelerated aging, <0 slowed aging)
)

write.csv(results_final, "final_clock_predictions.csv", row.names = FALSE)

######################################## PLOTS #####################################################################


df_plot <- data.frame(
  ChronAge = y,
  EpiAge = pred_full
)

# Correlation and p_value
test_cor <- cor.test(df_plot$EpiAge, df_plot$ChronAge)
r_value <- round(test_cor$estimate, 3)
p_value <- formatC(test_cor$p.value, format = "e", digits = 2)


ggplot(df_plot, aes(x = ChronAge, y = EpiAge)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, color = "blue") +    
  labs(
    x = "Chronological age (years)",
    y = "Epigenetic age (years)",
    title = "Epigenetic age vs chronological age"
  ) +
  annotate("text", 
           x = Inf, y = -Inf, 
           hjust = 1.1, vjust = -1.2,
           label = paste0("r = ", r_value, "\nP = ", p_value),
           size = 5) +
  theme_minimal(base_size = 14)






