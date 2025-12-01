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

# it's unbalanced, so should perhaps correct for it (?) first investigate with PCA too
# could apply combat (sva) to fix it (have to look into this)


#### PCA to identify sample outliers and to look for batch effects (+ sex) ####

# change dataframe to matrix (exluding probe names)
D <- betas_filtered[, -1]                   
D <- as.data.frame(lapply(D, as.numeric))       
D <- as.matrix(D)

# to conduct the PCA, we will only include probes that do not contain any NAs 
# and those with variance > 0

# only include probes with complete data
keep_noNA <- rowSums(is.na(D)) == 0              
D <- D[keep_noNA, drop = FALSE,]

# only keep those with variance > 0
keep_var  <- apply(D, 1, var) > 0              
D <- D[keep_var, drop = FALSE,]

# the PCA will be conducted to identify outlier SAMPLES, therefore the
# columns need to be the probes and the rows the sample IDs (i.e. transpose the matrix with t())
pca <- prcomp(t(D), scale. = TRUE) 

# plot PC1 and PC2
ggplot() + geom_point(aes(x=pca$x[,1],y=pca$x[,2]), size = 3) + 
  labs(x = "PC1", y = "PC2") -> pca_plot

# get eigenvalues and percentage explained
pacman::p_load(factoextra)
fviz_eig(pca)

expl <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
cat("Explained variance: PC1 =", round(expl[1],1), "%; PC2 =", 
    round(expl[2],1), "%\n") # Explained variance: PC1 = 27.3 %; PC2 = 14.2 %

# merge with metadata to colour
pca_data <- (data.frame(PC1 = pca$x[,1],
                        PC2 = pca$x[,2]))
pca_data <- tibble::rownames_to_column(pca_data, var = "SID")
pca_data <- left_join(pca_data, meta, by = "SID")

# plot by different things
ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Sex), size = 3, ) + 
  labs(x = "PC1", y = "PC2") -> pca_plot_sex
pca_plot_sex

ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Project), size = 3) + 
  labs(x = "PC1", y = "PC2") -> pca_plot_batch
pca_plot_batch

ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Age), size = 3) + 
  labs(x = "PC1", y = "PC2") -> pca_plot_age
pca_plot_age # pc2 already seems to capture age variance

ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Concentration), size = 3) + 
  labs(x = "PC1", y = "PC2") -> pca_plot_conc
pca_plot_conc

# identify outliers - none
scores <- pca$x[, 1:2]
z <- scale(scores)           # standardize PC1 and PC2
dist2d <- sqrt(rowSums(z^2))                      
thr <- mean(dist2d) + 3*sd(dist2d)   # threshold 3 SD
outliers <- names(dist2d)[dist2d > thr]

cat("Possible outliers (>3 SD on PC1–PC2):\n") #NULL
print(outliers)

#### Use hierarchical clustering to identify outliers ####
mat <- betas_filtered[, -1]                   
mat <- as.data.frame(lapply(mat, as.numeric))       
mat <- as.matrix(mat)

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

#### exploration with dss ####
list_betas <- betas_long %>% group_split(Probe_ID)

## load function that tests for age and sex effects
### run the model in parallel per CpG site (list item)
source("scripts/2b_function_modelpercpg.R")
out_lmer_raw <- parallel::mclapply(list_betas, function_model_lmer, mc.cores=4) 
out_lmer <- do.call(rbind.data.frame, out_lmer)
out_lmer[,c(2:ncol(out_lmer))] <- lapply(out_lmer[,c(2:ncol(out_lmer))], as.numeric)

save(out_lmer, file = "output/preprocess/lmer_out.RData")

### make volcano plots
out_lmer <- out_lmer %>% mutate(sig_age = case_when(age_pval < 0.05 ~ "sig", TRUE ~ "nonsig"),
                                sig_sex = case_when(sex_pval < 0.05 ~ "sig", TRUE ~ "nonsig"),
                                sig_inter = case_when(inter_pval < 0.05 ~ "sig", TRUE ~ "nonsig"))

ggplot(out_lmer, aes(x = age_estimate, y = -log10(as.numeric(age_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(age_pval))) +
  labs(x = expression("Beta for age"), y = "-log10(p-value)") +
  scale_color_manual(values=c(clrs[5], clrs[17])) +
  geom_hline(yintercept = -log10(0.05), col = "darkred", linetype = "dotted", linewidth = 1) +
  geom_vline(xintercept = -0.1, col = "darkred", linetype = "dotted", linewidth = 1) +
  geom_vline(xintercept = 0.1, col = "darkred", linetype = "dotted", linewidth = 1) +
  theme(legend.position="none") -> volcano_change

### pre-selection ####
# optional: pre-select CpGs by variance (e.g. only use most variable or age-associated probes)
# this could be done with DMS, could also check for sex effects


