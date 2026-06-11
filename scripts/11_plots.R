pacman::p_load(tidyverse)

source("scripts/theme_ggplot.R")

#### fig 1 sex-related plots ####
##### fig 1a volcano #####

# volcano plots
load(file = "output/preprocess/lmer_out.RData")

#sex
p_thres_sex <- subset(out_lmer, sig_sex == "sig") %>% arrange(desc(sex_pval))

ggplot(out_lmer, aes(x = sex_estimate, y = -log10(as.numeric(sex_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_sex))) +
  labs(x = expression("Sex estimate"), y = "-log10(p-value)") +
  scale_color_manual(values=c(clrs[1], clrs[2])) +
  geom_hline(yintercept=p_thres_sex$age_pval[1], col="darkred", linetype="dotted")+
  geom_vline(xintercept=0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_sex

volcano_sex

##### fig 1b number of sig sites per chromosome #####

probes <- fread(file="data/chip/GPL28271-57075.txt")
probes <- subset(probes, ID %in% out_lmer$probe_id)

data <- left_join(out_lmer, probes[,c("ID", "Human.CHR", "Dog.CanFam3.1_seqnames", "Dog.CanFam3.1_SYMBOL", "Dog.CanFam3.1_main_Categories")], by = c("probe_id" = "ID"))

#### investigate sex-sinked cpgs ####
sig_sex <- subset(data, sig_sex == "sig")
prop_cpg <- as.data.frame(summary(as.factor(sig_sex$Dog.CanFam3.1_seqnames)))
prop_cpg <- prop_cpg %>% rownames_to_column(var = "chr")
names(prop_cpg)[2] <- "n_sig_sex"

prop_cpg_all <- as.data.frame(summary(as.factor(probes$Dog.CanFam3.1_seqnames)))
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
prop_cpg_binom$chr <- factor(prop_cpg_binom$chr, levels = c(1:38, "X", "NAs"))
prop_cpg_binom <- prop_cpg_binom %>% arrange(chr)

# plot
ggplot(prop_cpg_binom[c(1:20,39),], aes(x = chr, y = prop, fill = sig_binom)) + 
  geom_col() + geom_hline(yintercept = nrow(sig_sex)/nrow(out_lmer), col = "darkred", linetype = "dotted") + 
  theme(legend.position="none") + labs( x = "Chromosome", y = "Proportion") +
  scale_fill_manual(values = clrs_batch)-> prop_sig_plot

prop_sig_plot

#### examples #####
load(file = "data/metadata_corrected.RData") # metadata
load(file = "data/preprocessed/betas_filtered.RData") #raw data
subset(meta, SID %in% names(betas_filtered)) -> main

# wide to long
betas_long <- betas_filtered %>%
  tidyr::pivot_longer(
    cols = -Probe_ID,          # everything except the probe column
    names_to = "SID",
    values_to = "beta"
  )

# merge with metadata
betas_long <- left_join(betas_long, meta, by = "SID")

# some examples of raw plots
sig_sex %>% arrange(sex_qval) %>% head(n=2) -> top2_sex

ggplot(subset(betas_long, Probe_ID == top2_sex$probe_id[1] & SID != "AGP10195" & SID != "AGP07052"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3, position="jitter") + geom_smooth(method=lm) + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") +
  theme(legend.position = "bottom") -> example_sex_1
example_sex_1

ggplot(subset(betas_long,  Probe_ID == top2_sex$probe_id[2] & SID != "AGP10195" & SID != "AGP07052"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3, position="jitter") + geom_smooth(method=lm) + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") +
  theme(legend.position = "bottom")-> example_sex_2
example_sex_2

# n of hyper- and hypomethylated ones
nrow(subset(sig_sex, sex_estimate > 0))
nrow(subset(sig_sex, sex_estimate < 0))

fig1 <- cowplot::plot_grid(volcano_sex, prop_sig_plot, example_sex_1, example_sex_2, ncol = 2,
                           labels="auto",
                           label_fontface = "plain", label_size = 22,
                           align = "hv", axis = "lb")

ggsave(fig1, file = "plots/main/fig1.png", width = 16, height=14)

#### Figure 2 age and clock ####

## plots
p_thres_age <- subset(out_lmer, sig_age == "sig") %>% arrange(desc(age_pval))
ggplot(out_lmer, aes(x = age_estimate, y = -log10(as.numeric(age_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_age))) +
  labs(x = expression("Age estimate"), y = "-log10(p-value)") +
  scale_color_manual(values=c(clrs[1], clrs[2])) +
  geom_hline(yintercept=p_thres_age$age_pval[1], col="darkred", linetype="dotted")+
  geom_vline(xintercept=0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_age

volcano_age

##### 2b epi clock residuals #####
load(file = "output/predicted_ages.RData")
prediction <- left_join(prediction, meta[,c("SID", "Sex")])

ggplot(prediction, aes(x = Age, y = pred_age)) + 
  geom_point(shape = 21, size = 3, col = "black", aes(fill = Sex)) + 
  geom_smooth(method='lm') + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  geom_abline(intercept=0, slope = 1, col = "darkred", linetype = "dotted")+
  scale_fill_manual(values = c(clrs[6], clrs[7])) -> plot_clock_all

plot_clock_all


#### Figure 3 interaction
ggplot(subset(betas_long, Probe_ID == "cg12206159"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3) + geom_smooth() + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") # most sig interaction
