#### Here we will import the filtered data and inspect effects with PCAs and linear models 
#### and model with DMS effects of sex and age

### 1: load packages and data ####
# packages
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2, lme4)

# set theme
source("scripts/theme_ggplot.R")

# load filtered data

load(file = "data/preprocessed/betas_filtered.RData")
load(file = "data/preprocessed/pvals_filtered.RData")

# metadata
load(file = "data/metadata_corrected.RData") 

### 2: Data checks ####

# do manual: make a huge data frame that is long: one col for sample, one for probe, one for value (beta)
betas_long <- betas_filtered %>%
  pivot_longer(
  cols = -Probe_ID,          # everything except the probe column
  names_to = "SID",
  values_to = "beta"
)

# merge with metadata
betas_long <- left_join(betas_long, meta, by = "SID")
betas_long <- betas_long %>% mutate(mval = log2(beta / (1 - beta)))

### build linear model to look at batch effects

summary(lmerTest::lmer(mval ~ Project + (1|SID) + (1|Probe_ID), data = betas_long)) # no effect

table(meta$Project, meta$Sex)

meta <- meta %>% mutate(age_cat = case_when(
                        Age == 0 ~ "Pup",
                        Age > 0 & Age < 6 ~ "Sub-adult", 
                        Age >= 6 ~ "Adult"))

table(meta$Project, meta$Sex, meta$age_cat)

# inspect batch/chip/plate effects with a PCA and linear models
# include as a covariate if needed
# also inspect balance of batches across sexes and ages
# OR: if batches are balanced, apply combat (sva) 

### pre-selection ####
# optional: pre-select CpGs by variance (e.g. only use most variable or age-associated probes)
# this could be done with DMS, could also check for sex effects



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


