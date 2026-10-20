pacman::p_load(tidyverse, data.table)

source("scripts/theme_ggplot.R")

# load data
load(file = "output/preprocess/lmer_out.RData")

load(file = "data/metadata_corrected.RData") # metadata
load(file = "data/preprocessed/betas_filtered.RData") #raw data
subset(meta, SID %in% names(betas_filtered)) -> main

clrs_sig <- c("#5D126EFF", "#FCA50AFF")
clrs_sex <- clrs_female_male

#### PCA ####
load(file = "output/clock/pca_output.RData")
# plot bp_load()# plot by different things
ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Sex), size = 3, ) + 
  labs(x = "PC1", y = "PC2") +
  scale_color_manual(values=c(clrs_sex)) -> pca_plot_sex
pca_plot_sex

ggplot(pca_data) + geom_point(aes(x=PC1,y=PC2, col = Age), size = 3) + 
  labs(x = "PC1", y = "PC2") +
  scale_color_viridis_c(option="inferno")-> pca_plot_age
pca_plot_age # pc1 already seems to capture age variance


#### Volcanoes ####
# age
p_thres_age <- subset(out_lmer, sig_age == "sig") %>% arrange(desc(age_pval))
ggplot(out_lmer, aes(x = age_estimate, y = -log10(as.numeric(age_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_age))) +
  labs(x = expression("Chronological age estimate"), y = "-log10(p-value)") +
  coord_cartesian(xlim=c(-0.3,0.3))+
  scale_color_manual(values=clrs_sig) +
  geom_hline(yintercept=p_thres_age$age_pval[1], col="darkred", linetype="dotted")+
  geom_vline(xintercept=0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_age

volcano_age

# sex
p_thres_sex <- subset(out_lmer, sig_sex == "sig") %>% arrange((sex_pval))

ggplot(out_lmer, aes(x = sex_estimate, y = -log10(as.numeric(sex_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_sex))) +
  labs(x = expression("Sex estimate"), y = "-log10(p-value)") +
  scale_color_manual(values=clrs_sig) +
  coord_cartesian(xlim=c(-6,6))+
  geom_hline(yintercept= 0, col="darkred", linetype="dotted")+
  geom_vline(xintercept= 0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_sex

volcano_sex

# inter

p_thres_inter <- subset(out_lmer, sig_inter == "sig") %>% arrange(desc(inter_pval))

ggplot(out_lmer, aes(x = inter_estimate, y = -log10(as.numeric(inter_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_inter))) +
  labs(x = expression("Interaction estimate"), y = "-log10(p-value)") +
  scale_color_manual(values=clrs_sig) +
  coord_cartesian(xlim=c(-0.5,0.5))+
  geom_hline(yintercept=p_thres_inter$inter_pval[1], col="darkred", linetype="dotted")+
  geom_vline(xintercept=0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_inter

volcano_inter

#### chromosome distribution ####
load(file="output/probe_alignment/aligned_probes_annotated.RData")
probes <- subset(cpgs_annotated_id, probe %in% out_lmer$probe_id) # only those analysed
data <- left_join(out_lmer, probes, by = c("probe_id" = "probe"))

### binomial test
sig_sex <- subset(data, sig_sex == "sig")
prop_cpg <- as.data.frame(summary(as.factor(sig_sex$cpgs_gr.seqnames)))
prop_cpg <- prop_cpg %>% rownames_to_column(var = "chr")
names(prop_cpg)[2] <- "n_sig_sex"

prop_cpg_all <- as.data.frame(summary(as.factor(probes$cpgs_gr.seqnames)))
prop_cpg_all <- prop_cpg_all %>% rownames_to_column(var = "chr")
names(prop_cpg_all)[2] <- "n_all"

prop_cpg <- left_join(prop_cpg, prop_cpg_all, by = "chr")
prop_cpg <- prop_cpg %>% mutate(prop = n_sig_sex/n_all)

# binomial test X chr
prop_cpg_binom <- data.frame()
for (i in 1:nrow(prop_cpg)){
  binom <- binom.test(x = prop_cpg[i, "n_sig_sex"], # x = number of successes = n sig CpG on X chr
                      n = nrow(sig_sex), # number of trials = number of significant CpGs
                      p = prop_cpg[i, "n_all"]/sum(prop_cpg$n_all)) # hypothesized probability of success = proportional to number of cpgs on X / total nr cpgs
  
  out <- data.frame(null = as.vector(binom$null.value),
                    estimate = as.vector(binom$estimate),
                    pval = as.vector(binom$p.value))
  
  prop_cpg_binom <- rbind(prop_cpg_binom, out)
}

prop_cpg_binom <- cbind(prop_cpg, prop_cpg_binom)
prop_cpg_binom <- prop_cpg_binom %>% mutate(sig_binom = case_when(pval < 0.05 ~ "sig", TRUE ~ "nonsig"))
prop_cpg_binom <- subset(prop_cpg_binom, grepl("mscaf", prop_cpg_binom$chr)) # only main chr, not scaffolds
prop_cpg_binom$chr_nr <- (gsub("mscaf_a1_", "", prop_cpg_binom$chr))
prop_cpg_binom$chr_nr <- sub("^0+(?!$)", "", prop_cpg_binom$chr_nr, perl=TRUE) # remove leading zeros
prop_cpg_binom$chr_nr <- factor(prop_cpg_binom$chr_nr, levels = c(1:17, "x"))

# plot
ggplot(prop_cpg_binom, aes(x = chr_nr, y = prop, fill = sig_binom)) + 
  geom_col() + geom_hline(yintercept = nrow(sig_sex)/nrow(out_lmer), col = "darkred", linetype = "dotted") + 
  theme(legend.position="none") + labs( x = "Chromosome", y = "Proportion") +
  scale_fill_manual(values = clrs_sig) +
  coord_cartesian(ylim=c(0,1))-> prop_sig_sex

prop_sig_sex

# age
sig_age <- subset(data, sig_age == "sig")
prop_cpg <- as.data.frame(summary(as.factor(sig_age$cpgs_gr.seqnames)))
prop_cpg <- prop_cpg %>% rownames_to_column(var = "chr")
names(prop_cpg)[2] <- "n_sig_age"

prop_cpg <- left_join(prop_cpg, prop_cpg_all, by = "chr")
prop_cpg <- prop_cpg %>% mutate(prop = n_sig_age/n_all)

# binomial test X chr
prop_cpg_binom_age <- data.frame()
for (i in 1:nrow(prop_cpg)){
  binom <- binom.test(x = prop_cpg[i, "n_sig_age"], # x = number of successes = n sig CpG on X chr
                      n = nrow(sig_age), # number of trials = number of significant CpGs
                      p = prop_cpg[i, "n_all"]/sum(prop_cpg$n_all)) # hypothesized probability of success = proportional to number of cpgs on X / total nr cpgs
  
  out <- data.frame(null = as.vector(binom$null.value),
                    estimate = as.vector(binom$estimate),
                    pval = as.vector(binom$p.value))
  
  prop_cpg_binom_age <- rbind(prop_cpg_binom_age, out)
}

prop_cpg_binom_age <- cbind(prop_cpg, prop_cpg_binom_age)
prop_cpg_binom_age <- prop_cpg_binom_age %>% mutate(sig_binom = case_when(pval < 0.05 ~ "sig", TRUE ~ "nonsig"))
prop_cpg_binom_age <- subset(prop_cpg_binom_age, grepl("mscaf", prop_cpg_binom_age$chr)) # only main chr, not scaffolds
prop_cpg_binom_age$chr_nr <- (gsub("mscaf_a1_", "", prop_cpg_binom_age$chr))
prop_cpg_binom_age$chr_nr <- sub("^0+(?!$)", "", prop_cpg_binom_age$chr_nr, perl=TRUE) # remove leading zeros
prop_cpg_binom_age$chr_nr <- factor(prop_cpg_binom_age$chr_nr, levels = c(1:17, "x"))

# plot
ggplot(prop_cpg_binom_age, aes(x = chr_nr, y = prop, fill = sig_binom)) + 
  geom_col() + geom_hline(yintercept = nrow(sig_age)/nrow(out_lmer), col = "darkred", linetype = "dotted") + 
  theme(legend.position="none") + labs( x = "Chromosome", y = "Proportion") +
  scale_fill_manual(values = clrs_sig) +
  coord_cartesian(ylim=c(0,1))-> prop_sig_plot_age

prop_sig_plot_age

## inter
sig_inter <- subset(data, sig_inter == "sig")
prop_cpg <- as.data.frame(summary(as.factor(sig_inter$cpgs_gr.seqnames)))
prop_cpg <- prop_cpg %>% rownames_to_column(var = "chr")
names(prop_cpg)[2] <- "n_sig_inter"

prop_cpg <- left_join(prop_cpg, prop_cpg_all, by = "chr")
prop_cpg <- prop_cpg %>% mutate(prop = n_sig_inter/n_all)

# binomial test X chr
prop_cpg_binom_inter <- data.frame()
for (i in 1:nrow(prop_cpg)){
  binom <- binom.test(x = prop_cpg[i, "n_sig_inter"], # x = number of successes = n sig CpG on X chr
                      n = nrow(sig_inter), # number of trials = number of significant CpGs
                      p = prop_cpg[i, "n_all"]/sum(prop_cpg$n_all)) # hypothesized probability of success = proportional to number of cpgs on X / total nr cpgs
  
  out <- data.frame(null = as.vector(binom$null.value),
                    estimate = as.vector(binom$estimate),
                    pval = as.vector(binom$p.value))
  
  prop_cpg_binom_inter <- rbind(prop_cpg_binom_inter, out)
}

prop_cpg_binom_inter <- cbind(prop_cpg, prop_cpg_binom_inter)
prop_cpg_binom_inter <- prop_cpg_binom_inter %>% mutate(sig_binom = case_when(pval < 0.05 ~ "sig", TRUE ~ "nonsig"))
prop_cpg_binom_inter <- subset(prop_cpg_binom_inter, grepl("mscaf", prop_cpg_binom_inter$chr)) # only main chr, not scaffolds
prop_cpg_binom_inter$chr_nr <- (gsub("mscaf_a1_", "", prop_cpg_binom_inter$chr))
prop_cpg_binom_inter$chr_nr <- sub("^0+(?!$)", "", prop_cpg_binom_inter$chr_nr, perl=TRUE) # remove leading zeros
prop_cpg_binom_inter$chr_nr <- factor(prop_cpg_binom_inter$chr_nr, levels = c(1:17, "x"))

# plot
ggplot(prop_cpg_binom_inter, aes(x = chr_nr, y = prop, fill = sig_binom)) + 
  geom_col() + geom_hline(yintercept = nrow(sig_inter)/nrow(out_lmer), col = "darkred", linetype = "dotted") + 
  theme(legend.position="none") + labs( x = "Chromosome", y = "Proportion") +
  scale_fill_manual(values = clrs_sig) +
  coord_cartesian(ylim=c(0,1))-> prop_sig_plot_inter

prop_sig_plot_inter


### example interaction

# wide to long
betas_long <- betas_filtered %>%
  tidyr::pivot_longer(
    cols = -Probe_ID,          # everything except the probe column
    names_to = "SID",
    values_to = "beta"
  )

# merge with metadata
betas_long <- left_join(betas_long, meta, by = "SID")

sig_sex_age <- subset(data, inter_qval < 0.05)
sig_sex_age %>% arrange(inter_qval) %>% head(n=1) -> top_inter

ggplot(subset(betas_long,  Probe_ID == top_inter$probe_id[1] & SID != "AGP10195" & SID != "AGP07052"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3, position="jitter") + geom_smooth(method=lm) + 
  scale_colour_manual(values = c(clrs_female_male)) +
  labs(x = "Chronological age", y = "Methylation") +
  theme(legend.position = "bottom") -> example_inter

# fig 3:
# bayes model outputs

# analysis: correlation among traits

# fig 3: 
# bayes model outputs SAM prior to recruitment

# supp: meth across lifespan repeated IDs
# supp: examples
#### pca ####



##### combine ####
fig1 <- cowplot::plot_grid(pca_plot_age, volcano_age, prop_sig_plot_age,
                           pca_plot_sex, volcano_sex, prop_sig_sex,
                           example_inter, volcano_inter, prop_sig_plot_inter,
                           ncol = 3,
                           labels="auto",
                           label_fontface = "plain", label_size = 22,
                           align = "hv", axis = "lb")
fig1

ggsave(fig1, file = "plots/main/fig1.png", width = 18, height=18)

ggsave(pca_plot_age, file = "plots/main/fig1a.png", width = 8, height=8)
ggsave(volcano_age, file = "plots/main/fig1b.png", width = 8, height=8)
ggsave(prop_sig_plot_age, file = "plots/main/fig1c.png", width = 8, height=8)
ggsave(pca_plot_sex, file = "plots/main/fig1d.png", width = 8, height=8)
ggsave(volcano_sex, file = "plots/main/fig1e.png", width = 8, height=8)
ggsave(prop_sig_sex, file = "plots/main/fig1f.png", width = 8, height=8)
ggsave(example_inter, file = "plots/main/fig1g.png", width = 8, height=8)
ggsave(volcano_inter, file = "plots/main/fig1h.png", width = 8, height=8)
ggsave(prop_sig_plot_inter, file = "plots/main/fig1i.png", width = 8, height=8)
