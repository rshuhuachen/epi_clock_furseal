#### Here we will import the filtered data and inspect effects with PCAs and linear models 
#### and model with DMS effects of sex and age

### 1: load packages and data ####
# packages
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, ggplot2, lme4, lmerTest, colorBlindness)

# set theme
source("scripts/theme_ggplot.R")

# metadata
load(file = "data/metadata_corrected.RData") 

# load filtered data
load(file = "data/preprocessed/betas_filtered.RData")
subset(meta, SID %in% names(betas_filtered)) -> main
summary(as.factor(main$Sex))

### 2: Data checks ####

# do manual: make a huge data frame that is long: one col for sample, one for probe, one for value (beta)
betas_long <- betas_filtered %>%
  tidyr::pivot_longer(
    cols = -Probe_ID,          # everything except the probe column
    names_to = "SID",
    values_to = "beta"
  )

# merge with metadata
betas_long <- left_join(betas_long, meta, by = "SID")
betas_long <- betas_long %>% mutate(mval = log2(beta / (1 - beta)))

### build linear model to look at batch effects

lmerbatch <- lmerTest::lmer(mval ~ Project + (1|SID) + (1|Probe_ID), data = betas_long) # no effect
summary(lmerbatch)
save(lmerbatch, file="output/preprocess/lmer_batch_effect.RData")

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
plot(pca)

expl <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
cat("Explained variance: PC1 =", round(expl[1],1), "%; PC2 =", 
    round(expl[2],1), "%\n") # Explained variance: PC1 = 27.3 %; PC2 = 14.2 %

# merge with metadata to colour
pca_data <- (data.frame(PC1 = pca$x[,1],
                        PC2 = pca$x[,2]))
pca_data <- tibble::rownames_to_column(pca_data, var = "SID")
pca_data <- left_join(pca_data, meta, by = "SID")

pacman::p_load(colorBlindness)
save(pca_data, file = "output/clock/pca_output.RData")

# plot bp_load()# plot by different things
ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Sex), size = 3, ) + 
  labs(x = "PC1", y = "PC2") +
  scale_color_viridis_d(option="viridis")  -> pca_plot_sex
pca_plot_sex

ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Age), size = 3) + 
  labs(x = "PC1", y = "PC2") +
  scale_color_viridis_c(option="inferno")-> pca_plot_age
pca_plot_age # pc2 already seems to capture age variance

cowplot::plot_grid(pca_plot_sex, pca_plot_age, ncol = 1, labels = c("A", "B"), label_size = 16) -> supp_1
ggsave(supp_1, file = "plots/sup/sup_1_PCA.png", width=8, height=7)

# identify outliers with PCA, median +- 2.5 * MAD https://www.sciencedirect.com/science/article/pii/S0022103113000668
scores <- pca$x[, 1:2]

#outlier pc1
med_pc1 <- median(scores[,1])
mad_pc1 <- mad(scores[,1])
out_pc1 <- abs(scores[,1] - med_pc1) > 2.5 * mad_pc1

#outlier pc2
med_pc2 <- median(scores[,2])
mad_pc2 <- mad(scores[,2])
out_pc2 <- abs(scores[,2] - med_pc2) > 2.5 * mad_pc2

# outlier in BOTH PCs
outliers <- out_pc1 & out_pc2
rownames(scores)[outliers]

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

