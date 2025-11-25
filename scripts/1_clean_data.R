### Here, we create the clean and pre-processed data file used for analyses ####

### 1: load packages ####
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2)

# set theme
source("scripts/theme_ggplot.R")

### 2: load meta data ####
idat_dir <- "data/IDATs"  # prefix / directory for all IDAT files (unfiltered)
manifest <- read.csv(file="data/HorvathMammal40.CanonicalManifest.3.2019.sesame.csv") #downloaded from https://github.com/shorvath/MammalianMethylationConsortium/tree/main/Manifests%20and%20R%20packages/mammal40%20manifests
allprobes <- read.csv(file="data/AllMammalMethyl_A1.sesame.csv")
meta <- readRDS("data/NormalizedData/samples.RDS") #file from the epi foundation
meta_lab <- readxl::read_excel("data/AFS_Epiclock_ET0594.xlsx") # our file

# complete the metafile because some details were missing

meta_lab <- meta_lab %>% rename(SID = `Sample Name/ID`)
meta <- meta %>% left_join(meta_lab, by = "SID", suffix = c("", ".correct")) %>%
  mutate(Age = case_when(is.na(Age) | Age == "" ~ Age.correct,
                         TRUE ~ Age),
         Sex = case_when(is.na(Sex) | Sex == "" ~ Sex.correct, 
                         TRUE ~ Sex)) %>%
  select(c("SID",  "ExtBasename", "Age", "Sex", "Sentrix_Position" , "Sentrix_ID" , "Basename",
           "Plate Name", "Project", "Well Address",
           "Row", "Col", "Sample_Well", "Concentration" , "Concentration (ng/ul)")) # remove some unnecessary (NA) and redundant columns, organise to compare

rm(meta_lab)

# add info about repeated samples

# Individual 1: AGM09002 (11 yo) , AGM13012 (15 yo), AGP98003 (0 yo)
# Individual 2: AGM16006 (9 yo), AGM20015 (13 yo), AGP07053 (0 yo)
# Individual 3: AGM16055 (9 yo), AGM20020 (13 yo), AGP07471 (0 yo)
# Individual 4: AGM06119 (10 yo), AGM12062 (16 yo), AGP96041 (0 yo)
# Individual 5: AGM03104 (9 yo), AGM08050 (14 yo)

unique_id <- data.frame(SID = meta$SID)
repeat_id <- data.frame(SID = c("AGM09002", "AGM13012", "AGP98003",
                      "AGM16006", "AGM20015", "AGP07053",
                      "AGM16055", "AGM20020", "AGP07471",
                      "AGM06119", "AGM12062", "AGP96041",
                      "AGM03104", "AGM08050"),
               ID = c("ID1", "ID1", "ID1",
                             "ID2", "ID2", "ID2",
                             "ID3", "ID3", "ID3",
                             "ID4", "ID4", "ID4",
                             "ID5", "ID5")) # those with repeated IDs, resampled across life

`%!in%` = Negate(`%in%`)

unique_id <- subset(unique_id, SID %!in% repeat_id$SID)
unique_id$ID <- paste0("ID", 6:(nrow(unique_id)+5))

ids <- rbind(repeat_id, unique_id) 

meta <- left_join(meta, ids, by = "SID") %>% relocate("ID", .after = "SID")

#### save updated and corrected metadata file ####

save(meta, file = "data/metadata_corrected.RData") 

### 3: load idats and normalise data ####
# the opensesame function is a wrapper of noob + nonlinear dye bias correction + pOOBAH masking

betas <- openSesame(idat_dir, func=getBetas, platform = "Mammal40", BPPARAM = BiocParallel::MulticoreParam(2))
pvals <- openSesame(idat_dir, platform="Mammal40", prep="S", func=pOOBAH, return.pval=TRUE, BPPARAM = BiocParallel::MulticoreParam(2)) 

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

### 4: remove recaptures ####

# first explore distribution of ages

ggplot(meta, aes(x = Age)) + geom_histogram() #majority are 0, second peak around 9 y/o

# for the 5 repeated individuals, keep the oldest one
betas <- as.data.frame(betas)

exclude_ids <- meta[,c("SID", "ID", "Age")] %>% group_by(ID) %>% slice_max(order_by = Age, n = 1) %>% ungroup() #include the oldest samples

drop_ids <- meta$SID[meta$SID %!in% exclude_ids$SID]

betas <- betas %>%
  select(-all_of(drop_ids))

pvals <- pvals %>%
  select(-all_of(drop_ids))

cat("Beta Matrix dimensions:", nrow(betas), "Probes x", ncol(betas), "Samples\n")  # Beta Matrix dimensions: 38607 Probes x 135 Samples
cat("P-value Matrix dimensions:", nrow(pvals), "Probes x", ncol(pvals), "Samples\n")  # Beta Matrix dimensions: 38607 Probes x 135 Samples

# save
save(betas, file = "data/preprocessed/betas_norepeat.RData")
save(pvals, file = "data/preprocessed/pvals_norepeat.RData")

load(file = "data/preprocessed/betas_norepeat.RData")
load(file = "data/preprocessed/pvals_norepeat.RData")

### 5: remove probes ####

# Remove two sets of probes: first only keep those in the Epi clock foundation's manifest (all those that are not included are control ones, starting with "ctl"
# and second, only those that map onto the reference genome

#### a) manifest ####

## contains 4 columns; probe_id, M, U and col
## probe_id: unique identifier for each probe on the array (starting with cg)
## M: (expected) methylation signal, U is unmethylated signal
### For M and U: it is an intensity read-out, beta would be calculated as m/(m+u)
## col: color channel used for that probe's measurement,
### could be green or red in Illumina Infinium 

betas <- tibble::rownames_to_column(betas, var = "Probe_ID")
pvals <- tibble::rownames_to_column(pvals, var = "Probe_ID")

betas_mani <- subset(betas, Probe_ID %in% manifest$Probe_ID)
pvals_mani <- subset(pvals, Probe_ID %in% manifest$Probe_ID)

#### b) align probes to refgenome ####
#https://github.com/shorvath/MammalianMethylationConsortium/blob/main/Annotations%2C%20Amin%20Haghani/Alignment%20codes%2C%20Amin%20Haghani.pdf

pacman::p_load(tidyr, dplyr, BiocManager, parallel, QuasR, Rsamtools, ChIPseeker)
refgenome <- "data/refgenome/arcgaz_anc_h1.fa"

#system("samtools faidx data/refgenome/arcgaz_anc_h1.fa")

manifest_probes <- read.csv("data/AllMammalMethyl_A1.sesame.csv")
alignment <- qAlign(manifest, genome = refgenome, bisulfite = "undir", alignmentParameter = "-k 2 --strata --best -v 3")

### 6: pre-processing filtering ####
# detection p-value < 0.01 (mask otherwise), 
# beadcount >= 3; 
# remove probes failing in >~10% of samples. 

#### exclude probes that fail in >10% of samples ####

# create a column that sums the number of samples that have failed (p > 0.01)
pthreshold <- 0.01 # 0.05 is minimum, but 0.01 is more stringent

pvals_mani <- pvals_mani %>% mutate(perc_failed = rowSums(across(c(2:ncol(pvals)), ~.x >= pthreshold)) / # first count the number of samples that are above 0.01 (failed)
                                            rowSums(!is.na(across(c(2:ncol(pvals)))))*100) # divided by the total number of columns that are non na

pvals_probefilter <- subset(pvals_mani, perc_failed < 10) # only keep those that fail in less than 10% of samples, if 5% were the threshold we'd lose a lot (down to 19k, now 24k

#### exclude samples that have >30% failed probes ####
pvals_manifest_t <- t(pvals_manifest[,-ncol(pvals_manifest)]) 
colnames(pvals_manifest_t) <- pvals_manifest_t[1,]
pvals_manifest_t <- as.data.frame(pvals_manifest_t[-1,])

pvals_manifest_t[,c(1:ncol(pvals_manifest_t))] <- lapply(pvals_manifest_t[,c(1:ncol(pvals_manifest_t))], as.numeric)

pvals_manifest_t <- pvals_manifest_t %>% mutate(perc_failed = rowSums(across(c(1:ncol(pvals_manifest_t)), ~.x >= pthreshold)) / # first count the number of samples that are above 0.01 (failed)
                                              rowSums(!is.na(across(c(1:ncol(pvals_manifest_t)))))*100) # divided by the total number of columns that are non na

pvals_samplefilter <- subset(pvals_manifest_t, perc_failed < 30) # only keep those that fail in less than 10% of samples, if 5% were the threshold we'd lose a lot (down to 19k, now 24k


# Copy with "passed"/"failed"
p_marked <- p_values
p_marked[,-1] <- ifelse(p_values[,-1] > threshold, "failed", "passed")

#Percentage of failed probes per sample
perc_failed <- colMeans(p_marked[,-1] == "failed") * 100
summary(perc_failed)

# Samples with more than 30% failed probes
bad_samples <- names(perc_failed[perc_failed > 30])

print(bad_samples) #"AGM19045" "AGM20042" "AGF94081" "AGF03028" "AGP11417" "AGP02098" "AGF96023" "AGF95006" "AGF94131" "AGF94042" "AGM20015" "AGM01199" "AGF95124" "AGF01028" "AGF94008" "AGM14015" "AGP00152" 

good_samples <- names(perc_failed[perc_failed <= 30])
p_value_filtered <- p_marked[, c("Probe_ID", good_samples)]

p_values_matched <- p_values[
  p_values$Probe_ID %in% p_value_filtered$Probe_ID,
  c("Probe_ID", intersect(names(p_values), names(p_value_filtered)))
]


### ======================= Keep probes with Pvalue<0.05 in at least 95% of the samples ==================================
suppressWarnings({
  pvals_num <- as.data.frame(lapply(p_values_matched[,-1], as.numeric))
})

#Proportion of samples with p<0.05 per CpG
prop_good <- rowMeans(pvals_num < 0.05, na.rm = TRUE)
keep <- prop_good >= 0.95
p_values_filtered_strict <- p_values_matched[keep, ]
cat("Kept probes:", sum(keep), "out of", nrow(p_values_matched), "\n") #Kept probes: 30244 out of 37554

### ================================== Apply all the filters to the betas ==============================

common_cols <- intersect(names(beta_values), names(p_values_filtered_strict))
common_cols <- c("Probe_ID", setdiff(common_cols, "Probe_ID"))

beta_values_matched <- beta_values[
  beta_values$Probe_ID %in% p_values_filtered_strict$Probe_ID,
  common_cols
]
cat("Probes:", nrow(beta_values_matched),
    "Samples:", ncol(beta_values_matched) - 1, "\n") #Probes: 30244 Samples: 127 


### map probes against fur seal genome ####
# remove probes that overlap SNPs (map against fur seal genome)
# map probes to arcGaz genome and filter probes that do not map uniquely or to multiple loci
# first get proves in fasta and ref genome in fasta, align with blat or bwa/bowtie

# convert/filter with samtools — keep unique high identity matches 
# produce a filtered probe list

### normalization and transformations ####
# noob + dye correction + pOOBAH masking
# decide: beta (%meth) or M values (logit transform)

### checks data ####
# inspect batch/chip/plate effects with a PCA and linear models
# include as a covariate if needed
# also inspect balance of batches across sexes and ages
# OR: if batches are balanced, apply combat (sva) 

### pre-selection ####
# optional: pre-select CpGs by variance (e.g. only use most variable or age-associated probes)
# this could be done with DMS, could also check for sex effects

# remove some individuals?

