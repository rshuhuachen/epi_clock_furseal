### Here, we create the clean and pre-processed data file used for analysis ####

### 1: load packages ####
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2)

# set theme
source("scripts/theme_ggplot.R")

### 2: load meta data ####
idat_dir <- "data/IDATs"  # prefix / directory for all IDAT files (unfiltered)
allprobes <- read.csv(file="data/chip/AllMammalMethyl_A1.sesame.csv")
load(file = "data/metadata_corrected.RData") 

qc <- sesameQCtoDF(openSesame(idat_dir, prep="", func=sesameQC_calcStats)) # do locally cause cebitec doesn't work
qcs <- openSesame(idat_dir, prep="", func=sesameQC_calcStats, funs="detection")
qcs_df <- do.call(rbind, lapply(qcs, as.data.frame))

### 3: load idats and normalise data ####
# the opensesame function is a wrapper of noob + nonlinear dye bias correction + pOOBAH masking
betas_unmasked <- openSesame(idat_dir, platform = "Mammal40", prep="SHCDPB", func=getBetas, BPPARAM = BiocParallel::MulticoreParam(2)) 

pvals <- openSesame(idat_dir, platform = "Mammal40", prep="SHCDPB", func=pOOBAH, return.pval=TRUE, BPPARAM = BiocParallel::MulticoreParam(2)) 

# manually mask beta values with a p-value of > 0.01

# check they are aligned 
stopifnot(all(rownames(betas_unmasked) == rownames(pvals)))
stopifnot(all(colnames(betas_unmasked) == colnames(pvals)))

# replace beta values where p > 0.01 
betas <- betas_unmasked
betas[pvals > 0.01] <- NA
 
# add metadata #

## rename the columns of the beta matrix with sample ID instead of the chip position

map <- setNames(meta$SID, meta$ExtBasename)

columns <- colnames(betas)
columns_new <- ifelse(columns %in% names(map), map[columns], columns)
colnames(betas) <- columns_new

# save
save(betas, file = "data/preprocessed/betas_raw.RData")

# same with pvals

columns <- colnames(pvals)
columns_new <- ifelse(columns %in% names(map), map[columns], columns)
colnames(pvals) <- columns_new
pvals <- as.data.frame(pvals)

# save
save(pvals, file = "data/preprocessed/pvals_raw.RData")

### 4: remove probes ####

# Remove two sets of probes: first only keep those in the Epi clock foundation's manifest (all those that are not included are control ones, starting with "ctl"
# and second, only those that map onto the reference genome

#### a) manifest ####

## contains 4 columns; probe_id, M, U and col
## probe_id: unique identifier for each probe on the array (starting with cg)
## M: (expected) methylation signal, U is unmethylated signal
### For M and U: it is an intensity read-out, beta would be calculated as m/(m+u)
## col: color channel used for that probe's measurement,
### could be green or red in Illumina Infinium 

load(file = "data/preprocessed/betas_raw.RData")
load(file = "data/preprocessed/pvals_raw.RData")

manifest <- read.csv(file="data/chip/HorvathMammal40.CanonicalManifest.3.2019.sesame.csv") #downloaded from https://github.com/shorvath/MammalianMethylationConsortium/tree/main/Manifests%20and%20R%20packages/mammal40%20manifests

betas <- as.data.frame(betas)
betas <- tibble::rownames_to_column(betas, var = "Probe_ID")
pvals <- tibble::rownames_to_column(pvals, var = "Probe_ID")

betas_mani <- subset(betas, Probe_ID %in% manifest$Probe_ID)
pvals_mani <- subset(pvals, Probe_ID %in% manifest$Probe_ID)

#### b) map probes to arcGaz genome and filter probes that do not map uniquely or to multiple loci
mapped_probes <- read.csv("output/probe_alignment/aligned_CpG_positions_final.csv")

betas_mapped <- subset(betas_mani, Probe_ID %in% mapped_probes$probe_id)
pvals_mapped <- subset(pvals_mani, Probe_ID %in% mapped_probes$probe_id)

### 6: pre-processing filtering ####
# detection p-value < 0.01 (mask otherwise), 
# beadcount >= 3; 
# remove probes failing in >~10% of samples. 

#### exclude probes that fail in >10% of samples ####

# create a column that sums the number of samples that have failed (p > 0.01)
# if a beta value has failed because of p-value or because of other reasons, it will be NA. this will be used to identify a 'failed' probe

betas_mapped <- betas_mapped %>% mutate(perc_failed = rowSums(is.na(across(c(2:ncol(betas_mapped))))) / # first count the number of samples that are above 0.01 (failed) / are NA
                                            (ncol(betas_mapped)-1)*100) # divided by the total number of columns 

betas_probefilter <- subset(betas_mapped, perc_failed < 10) # only keep those that fail in less than 10% of samples, if 5% were the threshold we'd lose a lot (down to 19k, now 24k

nrow(betas_probefilter) #22352

#### exclude samples that have >30% failed probes ####
betas_probefilter_t <- t(betas_probefilter[,-ncol(betas_probefilter)]) #transpose
colnames(betas_probefilter_t) <- betas_probefilter_t[1,] #probe names as col names
betas_probefilter_t <- as.data.frame(betas_probefilter_t[-1,])


#### exclude two samples with ambiguous sex
betas_probefilter_t <- betas_probefilter_t[rownames(betas_probefilter_t) !="AGP10195",]
betas_probefilter_t <- betas_probefilter_t[rownames(betas_probefilter_t) !="AGP00152",]


betas_probefilter_t[,c(1:ncol(betas_probefilter_t))] <- lapply(betas_probefilter_t[,c(1:ncol(betas_probefilter_t))], as.numeric) #all numbers are characters, make numeric

betas_probefilter_t <- betas_probefilter_t %>% mutate(perc_failed = rowSums(is.na(across(c(1:ncol(betas_probefilter_t))))) / # first count the number of samples that are above 0.01 (failed)
                                              (ncol(betas_probefilter_t)-1)*100) # divided by the total number of columns 

betas_samplefilter <- subset(betas_probefilter_t, perc_failed <= 30) # only keep samples with < 30% failed probes
excluded_samples <- rownames(subset(betas_probefilter_t, perc_failed > 30)) # only keep samples with < 30% failed probes
# "AGM19045" "AGF94081" "AGP02098" "AGF94042"

betas_filtered <- t(betas_samplefilter[,-c(ncol(betas_samplefilter))]) #transpose back (each row is a prob, each col is a sample)
betas_filtered <- tibble::rownames_to_column(as.data.frame(betas_filtered), var = "Probe_ID")

nrow(betas_filtered) #23642 probes
ncol(betas_filtered)-1 # 138 samples, minus probe_id 

#### save ####
save(betas_filtered, file = "data/preprocessed/betas_filtered.RData")



