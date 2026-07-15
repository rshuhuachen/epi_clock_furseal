pacman::p_load(tidyverse, data.table)

source("scripts/theme_ggplot.R")

# load data
load(file = "output/preprocess/lmer_out.RData")

load(file = "data/metadata_corrected.RData") # metadata
load(file = "data/preprocessed/betas_filtered.RData") #raw data
subset(meta, SID %in% names(betas_filtered)) -> main


### 1 : PCA ####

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

# merge with metadata to colour
pca_data <- (data.frame(PC1 = pca$x[,1],
                        PC2 = pca$x[,2]))
pca_data <- tibble::rownames_to_column(pca_data, var = "SID")
pca_data <- left_join(pca_data, meta, by = "SID")

pacman::p_load(colorBlindness)

# plot bp_load()# plot by different things
ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Sex), size = 3, ) + 
  labs(x = "PC1", y = "PC2") +
  scale_color_manual(values=clrs_sex) -> pca_plot_sex
pca_plot_sex

ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Age), size = 3) + 
  labs(x = "PC1", y = "PC2") +
  scale_color_viridis_c(option="inferno") -> pca_plot_age
pca_plot_age # pc2 already seems to capture age variance

cowplot::plot_grid(pca_plot_sex, pca_plot_age, ncol = 1, labels = c("A", "B"), label_size = 16) -> supp_1
ggsave(supp_1, file = "plots/sup/sup_1_PCA.png", width=8, height=7)


###