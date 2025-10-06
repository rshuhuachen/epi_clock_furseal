#### explore #####

pacman::p_load(sesame, tidyverse, data.table)


# load in beta's from sesame #
data <- readRDS("/vol/cluster-data/rchen/git/epi_clock_furseal/data/NormalizedData/data_sesame_40k.RDS")

meta_id <- data[[1]]
meta_probes <- data[[2]]
betas <- data[[3]]
detp <- data[[4]]

missing_data <- subset(as.data.frame(meta_id), Sex == "")
write.csv(missing_data, file = "data/missing_data.csv", quote=F, row.names=F)
