pacman::p_load(tidyverse, data.table)

source("scripts/theme_ggplot.R")

# load data
load(file = "output/preprocess/lmer_out.RData")

load(file = "data/metadata_corrected.RData") # metadata
load(file = "data/preprocessed/betas_filtered.RData") #raw data
subset(meta, SID %in% names(betas_filtered)) -> main

#### fig 1 investigate ####

##### fig 1a volcano age ####
p_thres_age <- subset(out_lmer, sig_age == "sig") %>% arrange(desc(age_pval))
ggplot(out_lmer, aes(x = age_estimate, y = -log10(as.numeric(age_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_age))) +
  labs(x = expression("Age estimate"), y = "-log10(p-value)") +
  coord_cartesian(xlim=c(-0.3,0.3))+
  scale_color_manual(values=c("#6B1C62FF", "#DD522EFF")) +
  geom_hline(yintercept=p_thres_age$age_pval[1], col="darkred", linetype="dotted")+
  geom_vline(xintercept=0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_age

volcano_age

##### fig 1b example age #####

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
sig_age <- subset(data, sig_age == "sig")
sig_age %>% arrange(age_qval) %>% head(n=1) -> top_age

ggplot(subset(betas_long, Probe_ID == top_age$probe_id[1] & SID != "AGP10195" & SID != "AGP07052"),
       aes(x = Age, y = beta)) + 
  geom_point(size=3, position="jitter", col="#6B1C62FF") + 
  geom_smooth(method=lm, col="#6B1C62FF") + 
  labs(x = "Age", y = "Beta value") +
  theme(legend.position = "bottom") -> example_age
example_age

##### fig 1c volcano sex #####

#sex
p_thres_sex <- subset(out_lmer, sig_sex == "sig") %>% arrange(desc(sex_pval))

ggplot(out_lmer, aes(x = sex_estimate, y = -log10(as.numeric(sex_pval)))) + 
  geom_point(size=4, alpha=0.5, aes(col = as.factor(sig_sex))) +
  labs(x = expression("Sex estimate"), y = "-log10(p-value)") +
  scale_color_manual(values=clrs_sex) +
  coord_cartesian(xlim=c(-6,6))+
  geom_hline(yintercept=p_thres_sex$age_pval[1], col="darkred", linetype="dotted")+
  geom_vline(xintercept=0, col="darkred", linetype="dotted")+
  theme(legend.position="none") -> volcano_sex

volcano_sex

##### fig 1d number of sig sites per chromosome #####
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
  scale_fill_manual(values = clrs_sex)-> prop_sig_plot

prop_sig_plot

##### fig 1e example sex #####
sig_sex %>% arrange(sex_qval) %>% head(n=1) -> top_sex
ggplot(subset(betas_long,  Probe_ID == top_sex$probe_id[1] & SID != "AGP10195" & SID != "AGP07052"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3, position="jitter") + geom_smooth(method=lm) + 
  scale_colour_manual(values = c(clrs_female_male)) +
  labs(x = "Age", y = "Beta value") +
  theme(legend.position = "bottom")-> example_sex
example_sex

# n of hyper- and hypomethylated ones
nrow(subset(sig_sex, sex_estimate > 0))
nrow(subset(sig_sex, sex_estimate < 0))

##### fig 1f example sex-age interaction #####
sig_sex_age <- subset(data, inter_qval < 0.05)
sig_sex_age %>% arrange(inter_qval) %>% head(n=1) -> top_inter

ggplot(subset(betas_long,  Probe_ID == top_inter$probe_id[1] & SID != "AGP10195" & SID != "AGP07052"),
       aes(x = Age, y = beta, col = Sex)) + 
  geom_point(size=3, position="jitter") + geom_smooth(method=lm) + 
  scale_colour_manual(values = c(clrs_female_male)) +
  labs(x = "Age", y = "Beta value") +
  theme(legend.position = "bottom")-> example_inter
example_inter

##### combine ####
fig1 <- cowplot::plot_grid(volcano_age, example_age,
                           volcano_sex, example_sex,
                           prop_sig_plot, example_inter, ncol = 2,
                           labels="auto",
                           label_fontface = "plain", label_size = 22,
                           align = "hv", axis = "lb")

ggsave(volcano_age, file = "plots/main/fig1a_volcano_age.png", width = 8, height=8)
ggsave(example_age, file = "plots/main/fig1b_example_age.png", width = 8, height=8)
ggsave(volcano_sex, file = "plots/main/fig1c_volcano_sex.png", width = 8, height=8)
ggsave(example_sex, file = "plots/main/fig1d_example_sex.png", width = 8, height=8)
ggsave(prop_sig_plot, file = "plots/main/fig1e_prop_sig.png", width = 8, height=8)
ggsave(example_inter, file = "plots/main/fig1f_example_inter.png", width = 8, height=8)

ggsave(fig1, file = "plots/main/fig1.png", width = 16, height=18)

#### fig 2 age and clock ####

##### fig 2a epi clock residuals all individuals #####
load(file = "output/predicted_ages.RData")
prediction <- left_join(prediction, meta[,c("SID", "Sex")])

ggplot(prediction, aes(x = Age, y = pred_age)) + 
  geom_point(shape = 21, size = 3, col = "black", aes(fill = Sex)) + 
  geom_smooth(method='lm', col = "black") + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  geom_abline(intercept=0, slope = 1, col = "darkred", linetype = "dotted")+
  scale_fill_manual(values = c(clrs_female_male)) -> plot_clock

plot_clock

##### fig 2b core clock bootstrap ####
load(file = "output/bootstrap_allsamples.RData")
load(file = "output/final_model.RData")
load(file = "output/clock/clock_coef_all.RData")

final_coef <- as.matrix(coef(final_model))[-1, , drop = FALSE]

coef_df <- data.frame(
  CpG = rownames(final_coef),
  coefficient = final_coef[, 1]
)

plot_df <- left_join(boot_all, coef_df, by = "CpG")

ggplot(subset(plot_df, abs(coefficient) > 0), 
       aes(x = stability, y = abs(coefficient))) +
  geom_point(alpha = 0.6, size = 2) +
  geom_vline(linetype = "dotted", col = "darkred", xintercept = 0.7)+
  labs(
    x = "Bootstrap stability",
    y = "Absolute coefficient") 

##### fig 2c epi clock residuals males #####
load(file = "output/output_loocv_glmnet_males.RData")

samples_male <- cbind(subset(meta, Sex == "Males"), pred_age = out_male$predictions)

ggplot(samples_male, aes(x = Age, y = pred_age)) + 
  geom_point(shape = 21, size = 3, fill = clrs[7],col = "black") + 
  geom_smooth(method='lm', colour = clrs_female_male[1]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_male

##### fig 2d epi clock residuals females #####
load(file = "output/output_loocv_glmnet_females.RData")

samples_female <- cbind(subset(meta, Sex == "Females"), pred_age = out_female$predictions)

ggplot(samples_female, aes(x = Age, y = pred_age)) + 
  geom_point(shape = 21, size = 3, fill = clrs[7],col = "black") + 
  geom_smooth(method='lm', colour = clrs_female_male[1]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_female

##### combine ####
fit2 <- cowplot::plot_grid(plot_clock, plot_boot,
                           plot_clock_male, plot_clock_female,
                           ncol = 2,
                           labels="auto",
                           label_fontface = "plain", label_size = 22,
                           align = "hv", axis = "lb")

ggsave(fit2, file = "plots/main/fig2.png", width = 16, height=18)

#### fig 3 changes over time for repeated individuals ####

load(file = "output/clock/changes_males_core.RData")

# add coef info
changes <- changes %>%
  left_join(males_core_cpgs, by = c("probe" = "CpG")) %>%
  mutate(
    line_type = ifelse(coefficient >= 0, "positive", "negative")
  )
# get unique IDs
ids <- unique(changes$uniqueID)

# create empty list to store plots
plots <- list()

# loop over IDs to have a plot per ID
for (id in ids) {
  
  p <- changes %>%
    filter(uniqueID == id) %>%
    ggplot(aes(x = Age, y = methylation, color = probe, group = probe)) +
    geom_point(aes(size=abs(coefficient))) +
    geom_line(aes(linetype = line_type)) +
    scale_color_viridis_d(option="D")+
    scale_linetype_manual(
      values = c("positive" = "solid", "negative" = "dotted")) +
    labs(
      title = paste("Methylation vs Age for", id),
      x = "Age",
      y = "Methylation",
      col = "Probe",
      linetype = "CpG coefficient",
      size = "Absolute CpG coefficient"
    )
  
  # store plot in list with ID name
  plots[[id]] <- p
}

#### fig 4 fitness #####
load(file = "output/tenure_data.RData")
load(file = "output/pups_per_mom.RData")
load(file = "output/pups_weight.RData")

ggplot(tenure, aes(x = residual, y = days_before)) + geom_smooth(method='lm', col = clrs_female_male[1]) + 
  geom_point(col = clrs_female_male[1]) + 
  labs(x = "Epigenetic age acceleration", y = "Number of days on shore") -> fit_male_days

ggplot(tenure, aes(x = residual, y = years_before)) + geom_smooth(method='lm', col = clrs_female_male[1]) + 
  geom_point(col = clrs_female_male[1]) + 
  labs(x = "Epigenetic age acceleration", y = "Number of years on shore") -> fit_male_years

ggplot(pups_per_mom, aes(x = residual, y = pups_before)) + 
  geom_smooth(method='lm', col = clrs_female_male[2]) + 
  geom_point(col = clrs_female_male[2]) + 
  labs(x = "Epigenetic age acceleration", y = "Number of pups") -> fit_female_pups

ggplot(pups, aes(x = residual, y = PupWeight)) + geom_smooth(method='lm', col = clrs_age[2]) + 
  geom_point(col = clrs_age[2]) + 
  labs(x = "Epigenetic age acceleration", y = "Pup body weight") -> fit_pups_weight

fig_4 <- cowplot::plot_grid(fit_male_years, fit_male_days,
                            fit_female_pups, fit_pups_weight,
                            ncol = 2,
                            labels="auto",
                            label_fontface = "plain", label_size = 22,
                            align = "hv", axis = "lb")

ggsave(fig_4, file = "plots/main/fig4.png", width=12, height=12)
