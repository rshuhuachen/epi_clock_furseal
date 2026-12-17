## here, we annotate the probes and investigate which ones are sex-linked etc.
### load packages

pacman::p_load(tidyverse, data.table)

### load sig cpgs
load(file="output/preprocess/lmer_out.RData")
load(file="output/probe_alignment/aligned_probes_annotated.RData")
probes <- subset(cpgs_annotated_id, probe %in% out_lmer$probe_id) # only those analysed
data <- left_join(out_lmer, probes, by = c("probe_id" = "probe"))

### investigate sex-sinked cpgs ####
sig_sex <- subset(data, sig_sex == "sig")
prop_cpg <- as.data.frame(summary(as.factor(sig_sex$cpgs_gr.seqnames)))
prop_cpg <- prop_cpg %>% rownames_to_column(var = "chr")
names(prop_cpg)[2] <- "n_sig_sex"

prop_cpg_all <- as.data.frame(summary(as.factor(probes$cpgs_gr.seqnames)))
prop_cpg_all <- prop_cpg_all %>% rownames_to_column(var = "chr")
names(prop_cpg_all)[2] <- "n_all"

prop_cpg <- left_join(prop_cpg, prop_cpg_all, by = "chr")
prop_cpg <- subset(prop_cpg, grepl("mscaf", prop_cpg$chr)) # only main chr, not scaffolds
prop_cpg <- prop_cpg %>% mutate(prop = n_sig_sex/n_all)
prop_cpg$chr_nr <- (gsub("mscaf_a1_", "", prop_cpg$chr))
prop_cpg$chr_nr <- sub("^0+(?!$)", "", prop_cpg$chr_nr, perl=TRUE) # remove leading zeros
prop_cpg$chr_nr <- factor(prop_cpg$chr_nr, levels = c(1:17, "x"))

# binomial test X chr
binom.test(x = prop_cpg$n_sig_sex[which(prop_cpg$chr_nr =="x")], # x = number of successes = n sig CpG on X chr
           n = nrow(sig_sex), # number of trials = number of significant CpGs
           p = prop_cpg$n_all[which(prop_cpg$chr_nr =="x")]/sum(prop_cpg$n_all)) # hypothesized probability of success = proportional to number of cpgs on X / total nr cpgs

ggplot(subset(prop_cpg, !is.na(chr_nr)), aes(x = chr_nr, y = prop)) + geom_col() + geom_hline(yintercept = nrow(sig_sex)/nrow(out_lmer)) + theme_classic() -> prop_sig_plot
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

### CORE CpGs LOOCV all samples ####
load(file = "output/clock/core_cpgs_loocv_allsamples.RData")
core_loocv <- left_join(core_loocv, cpgs_annotated_id, by = c("CpG" = "probe"))

genes_clock <- subset(core_loocv, similar != "Unannotated" & !is.na(similar))
write.csv(unique(genes_clock$similar), file = "output/clock/genes_clock.csv", quote=F, row.names = F)

load(file = "output/clock/clock_coef_all.RData")
all_loocv <- left_join(as.data.frame(results_all$core_cpgs$loocv), cpgs_annotated_id, by = c("CpG" = "probe"))
genes_all <- subset(all_loocv, similar != "Unannotated" & !is.na(similar))
write.csv(unique(genes_all$similar), file = "output/clock/genes_all_loocv.csv", quote=F, row.names = F)



