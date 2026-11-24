# identify sex based on PCA on sex-linked probes
pacman::p_load(tidyverse)

load(file="data/preprocessed/betas_filtered.RData")
load(file = "data/metadata_corrected.RData") 

summary(as.factor(meta$Sex))

# load probe annotations
load(file = "output/probe_alignment/aligned_probes_annotated.RData")
summary(as.factor(cpgs_annotated_id$cpgs_gr.seqnames))
sex_all <- subset(cpgs_annotated_id, cpgs_gr.seqnames == "mscaf_a1_x")

sex_probes <- subset(betas_filtered, Probe_ID %in% sex_all$probe)

#### PCA to check for sex-specific patterns ####

# change dataframe to matrix (exluding probe names)
D <- sex_probes[, -1]                   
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

# the PCA will be conducted to identify sexes molecularly as there are 2 ambiguous samples
pca <- prcomp(t(D), scale. = TRUE) 

# plot PC1 and PC2
ggplot() + geom_point(aes(x=pca$x[,1],y=pca$x[,2]), size = 3) + 
  labs(x = "PC1", y = "PC2") 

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

ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Sex), size = 3, ) + 
  labs(x = "PC1", y = "PC2") +
  scale_color_manual(values=c("darkred", "darkblue")) -> ambiguous_sex_plot

ambiguous_sex_plot

ggsave(ambiguous_sex_plot, file = "plots/sex_probes_pca.png", width=10,height=10)
