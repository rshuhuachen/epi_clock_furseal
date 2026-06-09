### packages

pacman::p_load(tidyverse, data.table)

### load sig cpgs
load(file="output/preprocess/lmer_out.RData")
probes <- fread(file="data/chip/GPL28271-57075.txt")
probes <- subset(probes, ID %in% out_lmer$probe_id)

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

data <- left_join(out_lmer, probes[,c("ID", "Human.CHR", "Dog.CanFam3.1_seqnames", "Dog.CanFam3.1_SYMBOL", "Dog.CanFam3.1_main_Categories")], by = c("probe_id" = "ID"))


### investigate sex-sinked cpgs ####
sig_sex <- subset(data, sig_sex == "sig")
prop_cpg <- as.data.frame(summary(as.factor(sig_sex$Dog.CanFam3.1_seqnames)))
prop_cpg <- prop_cpg %>% rownames_to_column(var = "chr")
names(prop_cpg)[2] <- "n_sig_sex"

prop_cpg_all <- as.data.frame(summary(as.factor(probes$Dog.CanFam3.1_seqnames)))
prop_cpg_all <- prop_cpg_all %>% rownames_to_column(var = "chr")
names(prop_cpg_all)[2] <- "n_all"

prop_cpg <- left_join(prop_cpg, prop_cpg_all, by = "chr")
prop_cpg <- prop_cpg %>% mutate(prop = n_sig_sex/n_all)
prop_cpg$chr_nr <- (gsub("chr", "", prop_cpg$chr))
prop_cpg$chr_nr <- factor(prop_cpg$chr_nr, levels = c(1:22, "X", "Y"))

# binomial test X chr
binom.test(x = prop_cpg$n_sig_sex[which(prop_cpg$chr =="X")], # x = number of successes = n sig CpG on X chr
           n = nrow(sig_sex), # number of trials = number of significant CpGs
           p = prop_cpg$n_all[which(prop_cpg$chr =="X")]/sum(prop_cpg$n_all)) # hypothesized probability of success = proportional to number of cpgs on X / total nr cpgs

binom.test(x = prop_cpg$n_sig_sex[which(prop_cpg$chr =="17")], # x = number of successes = n sig CpG on X chr
           n = nrow(sig_sex), # number of trials = number of significant CpGs
           p = prop_cpg$n_all[which(prop_cpg$chr =="17")]/sum(prop_cpg$n_all)) # hypothesized probability of success = proportional to number of cpgs on X / total nr cpgs

ggplot(subset(prop_cpg, !is.na(chr_nr)), aes(x = chr_nr, y = prop)) + geom_col() + geom_hline(yintercept = 7539/(7539+15511)) + theme_classic() -> prop_sig_plot
prop_sig_plot
ggsave(prop_sig_plot, filename="plots/plot_sig_sex_per_chr.png", width=12,height=10)

### investigate sex-sinked cpgs with interaction####
sig_inter <- subset(data, sig_inter == "sig")
prop_cpg_inter <- as.data.frame(summary(as.factor(sig_inter$Human.CHR)))
prop_cpg_inter <- prop_cpg_inter %>% rownames_to_column(var = "chr")
names(prop_cpg_inter)[2] <- "n_sig_inter"

prop_cpg_inter <- left_join(prop_cpg_inter, prop_cpg_all, by = "chr")
prop_cpg_inter <- prop_cpg_inter %>% mutate(prop = n_sig_inter/n_all)
prop_cpg_inter$chr_nr <- (gsub("chr", "", prop_cpg_inter$chr))
prop_cpg_inter$chr_nr <- factor(prop_cpg_inter$chr_nr, levels = c(1:22, "X", "Y"))
ggplot(prop_cpg_inter, aes(x = chr_nr, y = prop)) + geom_col() + geom_hline(yintercept = 2595/(2595+20455)) + 
  theme_classic() -> prop_inter_plot
prop_inter_plot
ggsave(prop_inter_plot, filename="plots/plot_sig_inter_per_chr.png", width=12,height=10)



