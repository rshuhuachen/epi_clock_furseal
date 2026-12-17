##### example age #####
pacman::p_load(tidyverse, data.table)

source("scripts/theme_ggplot.R")

# load data
load(file = "output/preprocess/lmer_out.RData")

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
sig_age <- subset(data, sig_age == "sig")
sig_age %>% arrange(age_qval) %>% head(n=1) -> top_age

ggplot(subset(betas_long, Probe_ID == top_age$probe_id[1] & SID != "AGP10195" & SID != "AGP07052"),
       aes(x = Age, y = beta)) + 
  geom_point(size=3, position="jitter", col="#6B1C62FF") + 
  geom_smooth(method=lm, col="#6B1C62FF") + 
  labs(x = "Age", y = "Beta value") +
  theme(legend.position = "bottom") -> example_age
example_age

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
