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

#### exploration with lmers ####
list_betas <- betas_long %>% group_split(Probe_ID)

## load function that tests for age and sex effects
### run the model in parallel per CpG site (list item)
source("scripts/functions/age_sex_modelpercpg.R") # this excludes the two ID with unclear sex
out_lmer_raw <- parallel::mclapply(list_betas, function_model_lmer, mc.cores=8) 
out_lmer <- do.call(rbind.data.frame, out_lmer_raw)
out_lmer[,c(2:ncol(out_lmer))] <- lapply(out_lmer[,c(2:ncol(out_lmer))], as.numeric)

### make volcano plots
out_lmer$age_qval <- p.adjust(out_lmer$age_pval, method="fdr", n = nrow(out_lmer))
out_lmer$sex_qval <- p.adjust(out_lmer$sex_pval, method="fdr", n = nrow(out_lmer))
out_lmer$inter_qval <- p.adjust(out_lmer$inter_pval, method="fdr", n = nrow(out_lmer))

out_lmer$sex_qval_inter <- p.adjust(out_lmer$sex_pval_inter, method="fdr", n = nrow(out_lmer))
out_lmer$age_qval_inter <- p.adjust(out_lmer$age_pval_inter, method="fdr", n = nrow(out_lmer))


out_lmer <- out_lmer %>% mutate(sig_age = case_when(age_qval < 0.05 ~ "sig", TRUE ~ "nonsig"),
                                sig_sex = case_when(sex_qval < 0.05 ~ "sig", TRUE ~ "nonsig"),
                                sig_age_inter = case_when(age_qval_inter < 0.05 ~ "sig", TRUE ~ "nonsig"),
                                sig_sex_inter = case_when(sex_qval_inter < 0.05 ~ "sig", TRUE ~ "nonsig"),
                                sig_inter = case_when(inter_qval < 0.05 ~ "sig", TRUE ~ "nonsig"))

save(out_lmer, file = "output/preprocess/lmer_out.RData")
load(file = "output/preprocess/lmer_out.RData")

ggplot(out_lmer, aes(x = age_estimate, y = -log10(as.numeric(age_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_age))) +
  labs(x = expression("Age estimate"), y = "-log10(p-value)") +
  scale_color_manual(values=c(clrs[1], clrs[2])) +
  geom_hline(yintercept=0.05, col="darkred", linetype="dotted")+
  geom_vline(xintercept=0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_age

volcano_age

ggplot(out_lmer, aes(x = sex_estimate, y = -log10(as.numeric(sex_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_sex))) +
  labs(x = expression("Sex estimate"), y = "-log10(p-value)") +
  scale_color_manual(values=c(clrs[1], clrs[2])) +
  theme(legend.position="none") -> volcano_sex

volcano_sex

summary(as.factor(out_lmer$sig_age))
summary(as.factor(out_lmer$sig_sex))

# some examples of raw plots
ggplot(subset(betas_long, Probe_ID == "cg12206159"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3) + geom_smooth() + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") # most sig interaction

ggplot(subset(betas_long, Probe_ID == "cg05977669"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3) + geom_smooth() + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") # most sig age effect

ggplot(subset(betas_long, Probe_ID == "cg21329721"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3) + geom_smooth() + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") # most sig sex effect


### Annotate sex-linked ones ####
load(file="output/probe_alignment/aligned_probes_annotated.RData")
probes <- subset(cpgs_annotated_id, probe %in% out_lmer$probe_id) # only those analysed
data <- left_join(out_lmer, probes, by = c("probe_id" = "probe"))

sig_sex <- subset(data, sig_sex == "sig")
genes_sig_sex <- subset(sig_sex, similar != "Unannotated" & !is.na(similar))

sig_age <- subset(data, sig_age == "sig")
genes_sig_age <- subset(sig_age, similar != "Unannotated" & !is.na(similar))

sig_inter <- subset(data, sig_age_inter == "sig")
genes_sig_inter <- subset(sig_inter, similar != "Unannotated" & !is.na(similar))

write.csv(unique(genes_sig_sex$similar), file = "output/sex/genes_sig_sex.csv", quote=F, row.names = F)
write.csv(unique(genes_sig_age$similar), file = "output/sex/genes_sig_age.csv", quote=F, row.names = F)
write.csv(unique(genes_sig_inter$similar), file = "output/sex/genes_sig_inter.csv", quote=F, row.names = F)

genes_all <- subset(data, similar != "Unannotated" & !is.na(similar))
write.csv(unique(genes_all$similar), file = "output/sex/genes_all.csv", quote=F, row.names = F)
