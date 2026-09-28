pacman::p_load(tidyverse, data.table)

source("scripts/theme_ggplot.R")

# load data
load(file = "output/preprocess/lmer_out.RData")

load(file = "data/metadata_corrected.RData") # metadata
load(file = "data/preprocessed/betas_filtered.RData") #raw data
subset(meta, SID %in% names(betas_filtered)) -> main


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
