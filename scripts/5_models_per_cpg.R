#### Model with DMS ####

### 1: load packages and data ####
# packages
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, ggplot2, lme4, lmerTest, colorBlindness, gaston)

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

#### exploration with lmers ####
list_betas <- betas_long %>% group_split(Probe_ID)

## load function that tests for age and sex effects
### run the model in parallel per CpG site (list item)
source("scripts/functions/age_sex_modelpercpg.R") # this excludes the two ID with unclear sex
out_lmer_raw <- parallel::mclapply(list_betas, function_model_lmer, mc.cores=8) 
out_lmer <- do.call(rbind.data.frame, out_lmer_raw)
out_lmer[,c(2:ncol(out_lmer))] <- lapply(out_lmer[,c(2:ncol(out_lmer))], as.numeric)

save(out_lmer, file = "output/preprocess/lmer_out_raw.RData")

# calculate lambda
p_age <- out_lmer$age_pval
p_age <- p_age[!is.na(p_age)]
chisq_age <- qchisq(p_age, df = 1, lower.tail = FALSE)
lambda_age <- median(chisq_age) / qchisq(0.5, df = 1)
lambda_age

p_sex <- out_lmer$sex_pval
p_sex <- p_sex[!is.na(p_sex)]
chisq_sex <- qchisq(p_sex, df = 1, lower.tail = FALSE)
lambda_sex <- median(chisq_sex) / qchisq(0.5, df = 1)
lambda_sex

p_inter <- out_lmer$inter_pval
p_inter <- p_inter[!is.na(p_inter)]
chisq_inter <- qchisq(p_inter, df = 1, lower.tail = FALSE)
lambda_inter <- median(chisq_inter) / qchisq(0.5, df = 1)
lambda_inter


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
nrow(subset(out_lmer, sig_age == "sig")) / nrow(out_lmer) * 100

nrow(subset(out_lmer, sig_age == "sig" & age_estimate > 0))
nrow(subset(out_lmer, sig_age == "sig" & age_estimate > 0)) / nrow(subset(out_lmer, sig_age == "sig")) * 100
nrow(subset(out_lmer, sig_age == "sig" & age_estimate < 0))
nrow(subset(out_lmer, sig_age == "sig" & age_estimate < 0)) / nrow(subset(out_lmer, sig_age == "sig")) * 100

summary(as.factor(out_lmer$sig_sex))
nrow(subset(out_lmer, sig_sex == "sig")) / nrow(out_lmer) * 100

nrow(subset(out_lmer, sig_sex == "sig" & sex_estimate > 0))
nrow(subset(out_lmer, sig_sex == "sig" & sex_estimate > 0)) / nrow(subset(out_lmer, sig_sex == "sig")) * 100# male compared to female

summary(as.factor(out_lmer$sig_inter))
nrow(subset(out_lmer, sig_inter == "sig")) / nrow(out_lmer) * 100


# some examples of raw plots
ggplot(subset(betas_long, Probe_ID == out_lmer$probe_id[which.min(out_lmer$age_qval)]),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3) + geom_smooth() + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") # most sig age effect

ggplot(subset(betas_long, Probe_ID == out_lmer$probe_id[which.min(out_lmer$sex_qval)]),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3) + geom_smooth() + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") # most sig sex effect

ggplot(subset(betas_long, Probe_ID == out_lmer$probe_id[which.min(out_lmer$inter_qval)]),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3) + geom_smooth() + 
  scale_colour_manual(values = c(clrs[6], clrs[7])) +
  labs(x = "Age", y = "Beta value") # most sig inter effect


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
