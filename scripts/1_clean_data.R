### Here, we create the clean and pre-processed data file used for analyses ####

### 1: load packages ####
pacman::p_load(sesame, data.table, dplyr, stringr, readr, readxl, glmnet, ggplot2)

# set theme
source("scripts/theme_ggplot.R")

### 2: load meta data ####
idat_dir <- "data/IDATs"  # prefix / directory for all IDAT files (unfiltered)
allprobes <- read.csv(file="data/chip/AllMammalMethyl_A1.sesame.csv")
meta <- readRDS("data/NormalizedData/samples.RDS") #file from the epi foundation
meta_lab <- readxl::read_excel("data/AFS_Epiclock_ET0594.xlsx") # our file

# complete the metafile because some details were missing

meta_lab <- meta_lab %>% dplyr::rename(SID = `Sample Name/ID`)
meta <- meta %>% left_join(meta_lab, by = "SID", suffix = c("", ".correct")) %>%
  mutate(Age = case_when(is.na(Age) | Age == "" ~ Age.correct,
                         TRUE ~ Age),
         Sex = case_when(is.na(Sex) | Sex == "" ~ Sex.correct, 
                         TRUE ~ Sex)) %>%
  select(c("SID",  "ExtBasename", "Age", "Sex", "Sentrix_Position" , "Sentrix_ID" , "Basename",
           "Plate Name", "Project", "Well Address",
           "Row", "Col", "Sample_Well", "Concentration" , "Concentration (ng/ul)")) # remove some unnecessary (NA) and redundant columns, organise to compare

meta$SID[which(meta$SID == "AGP07052")] <- "AGP02077" # same ID
meta$Age[which(meta$SID == "AGM07013")] <- 7 # incorrect age, not 12 but 7
meta$SID[which(meta$SID == "AGM07013")] <- "AGM07103" # same ID

rm(meta_lab)

# add info about repeated samples

# Individual 1: AGM09002 (11 yo) , AGM13012 (15 yo), AGP98003 (0 yo)
# Individual 2: AGM16006 (9 yo), AGM20015 (13 yo), AGP07053 (0 yo)
# Individual 3: AGM16055 (9 yo), AGM20020 (13 yo), AGP07471 (0 yo)
# Individual 4: AGM06119 (10 yo), AGM12062 (16 yo), AGP96041 (0 yo)
# Individual 5: AGM03104 (9 yo), AGM08050 (14 yo)

#collect IDs
fitness_male <- readxl::read_excel("data/days_ashore_epi_males[91].xlsx")
ids_male <- fitness_male[,c("SampleID", "uniqueID")]

fitness_male2 <- readxl::read_excel("data/fitness_data_epi_males[87].xlsx")
ids_male2 <- fitness_male2[,c("SampleID", "uniqueID")]

fitness_female <- readxl::read_excel("data/Wrangled_metadata_2025.xlsx")
ids_female <- unique(fitness_female[,c("MOTHER", "uniqueID_MOTHER")])
names(ids_female) <- c("SampleID", "uniqueID")

ids_pup <- unique(fitness_female[,c("PupTissueID", "uniqueID_pup")])
names(ids_pup) <- c("SampleID", "uniqueID")

ids <- unique(rbind(ids_male, ids_male2, ids_female, ids_pup))

# there are duplicates: this is because the unique_id got mulitple versions. manually correct

ids_dup <- ids %>%
  group_by(across(SampleID)) %>%
  filter(n() > 1) %>%
  ungroup()

# dups because there are V8 and V9 versions of unique ID. select those that have V9
wrong_version <- ids_dup %>%
  filter(grepl("V9", uniqueID))

`%!in%` = Negate(`%in%`)
ids <- subset(ids, uniqueID %!in% wrong_version$uniqueID)

meta <- left_join(meta, ids, by = c("SID" = "SampleID"))

#### save updated and corrected metadata file ####

save(meta, file = "data/metadata_corrected.RData") 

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

### 4: remove recaptures ####
# 
# # first explore distribution of ages
# 
# ggplot(meta, aes(x = Age)) + geom_histogram() #majority are 0, second peak around 9 y/o
# 
# # for the 5 repeated individuals, keep the oldest one
# betas <- as.data.frame(betas)
# 
# exclude_ids <- meta[,c("SID", "ID", "Age")] %>% group_by(ID) %>% slice_max(order_by = Age, n = 1) %>% ungroup() #include the oldest samples
# 
# drop_ids <- meta$SID[meta$SID %!in% exclude_ids$SID] #"AGM16055" "AGM16006" "AGP07053" "AGM06119" "AGP96041" "AGM09002" "AGP07471" "AGP98003" "AGM03104"
# 
# betas <- betas %>%
#   select(-all_of(drop_ids))
# 
# pvals <- pvals %>%
#   select(-all_of(drop_ids))
# 
# cat("Beta Matrix dimensions:", nrow(betas), "Probes x", ncol(betas), "Samples\n")  # Beta Matrix dimensions: 38607 Probes x 135 Samples
# cat("P-value Matrix dimensions:", nrow(pvals), "Probes x", ncol(pvals), "Samples\n")  # Beta Matrix dimensions: 38607 Probes x 135 Samples
# 
# # save
# save(betas, file = "data/preprocessed/betas_norepeat.RData")
# save(pvals, file = "data/preprocessed/pvals_norepeat.RData")
# 
# load(file = "data/preprocessed/betas_norepeat.RData")
# load(file = "data/preprocessed/pvals_norepeat.RData")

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

manifest <- read.csv(file="data/chip/HorvathMammal40.CanonicalManifest.3.2019.sesame.csv") #downloaded from https://github.com/shorvath/MammalianMethylationConsortium/tree/main/Manifests%20and%20R%20packages/mammal40%20manifests

betas <- as.data.frame(betas)
betas <- tibble::rownames_to_column(betas, var = "Probe_ID")
pvals <- tibble::rownames_to_column(pvals, var = "Probe_ID")

betas_mani <- subset(betas, Probe_ID %in% manifest$Probe_ID)
pvals_mani <- subset(pvals, Probe_ID %in% manifest$Probe_ID)

#### b) align probes to refgenome TBD ####
#https://github.com/shorvath/MammalianMethylationConsortium/blob/main/Annotations%2C%20Amin%20Haghani/Alignment%20codes%2C%20Amin%20Haghani.pdf

## DOESNT WORK YET
#pacman::p_load(tidyr, dplyr, BiocManager, parallel, QuasR, Rsamtools, ChIPseeker)
#refgenome <- "data/refgenome/arcgaz_anc_h1.fa"

#system("samtools faidx data/refgenome/arcgaz_anc_h1.fa")

#manifest_probes <- read.csv("data/chip/AllMammalMethyl_A1.sesame.csv")
#alignment <- qAlign(manifest, genome = refgenome, bisulfite = "undir", alignmentParameter = "-k 2 --strata --best -v 3")

# remove probes that overlap SNPs (map against fur seal genome)
# map probes to arcGaz genome and filter probes that do not map uniquely or to multiple loci
# first get proves in fasta and ref genome in fasta, align with blat or bwa/bowtie

# convert/filter with samtools — keep unique high identity matches 
# produce a filtered probe list

### 6: pre-processing filtering ####
# detection p-value < 0.01 (mask otherwise), 
# beadcount >= 3; 
# remove probes failing in >~10% of samples. 

#### exclude probes that fail in >10% of samples ####

# create a column that sums the number of samples that have failed (p > 0.01)
# if a beta value has failed because of p-value or because of other reasons, it will be NA. this will be used to identify a 'failed' probe

betas_mani <- betas_mani %>% mutate(perc_failed = rowSums(is.na(across(c(2:ncol(betas_mani))))) / # first count the number of samples that are above 0.01 (failed) / are NA
                                            (ncol(betas_mani)-1)*100) # divided by the total number of columns 

betas_probefilter <- subset(betas_mani, perc_failed < 10) # only keep those that fail in less than 10% of samples, if 5% were the threshold we'd lose a lot (down to 19k, now 24k

nrow(betas_probefilter) #23851

#### exclude samples that have >30% failed probes ####
betas_probefilter_t <- t(betas_probefilter[,-ncol(betas_probefilter)]) #transpose
colnames(betas_probefilter_t) <- betas_probefilter_t[1,] #probe names as col names
betas_probefilter_t <- as.data.frame(betas_probefilter_t[-1,])

betas_probefilter_t[,c(1:ncol(betas_probefilter_t))] <- lapply(betas_probefilter_t[,c(1:ncol(betas_probefilter_t))], as.numeric) #all numbers are characters, make numeric

betas_probefilter_t <- betas_probefilter_t %>% mutate(perc_failed = rowSums(is.na(across(c(1:ncol(betas_probefilter_t))))) / # first count the number of samples that are above 0.01 (failed)
                                              (ncol(betas_probefilter_t)-1)*100) # divided by the total number of columns 

betas_samplefilter <- subset(betas_probefilter_t, perc_failed <= 30) # only keep samples with < 30% failed probes
excluded_samples <- rownames(subset(betas_probefilter_t, perc_failed > 30)) # only keep samples with < 30% failed probes
#"AGM19045" "AGF94081" "AGP02098" "AGF94042"

betas_filtered <- t(betas_samplefilter[,-c(ncol(betas_samplefilter))]) #transpose back (each row is a prob, each col is a sample)
betas_filtered <- tibble::rownames_to_column(as.data.frame(betas_filtered), var = "Probe_ID")

nrow(betas_filtered) #23851 probes
ncol(betas_filtered)-1 # 140 samples, minus probe_id / 126 with threshold of 10

#### save ####
save(betas_filtered, file = "data/preprocessed/betas_filtered.RData")

load(file = "data/preprocessed/betas_filtered.RData")

### align to reference genome

#The fasta sequence files for each genome were downloaded from those public databases. 
#The alignment assumed that the DNA has been subjected to a bisulfite conversion treatment. 
#For each species’ genome sequence, QuasR creates an in silico-bisulfite-treated version 
#of the genome. The probes were aligned to these bisulfite-treated genome sequences, 
#which does not consider C-T as a mismatch. The alignment was ran with QuasR (a 
#wrapper for Bowtie2) with parameters -k 2–strata–best -v 3 and bisulfite = "undir" 
#to align the enlarged set of probe sequences to each prepared genome. 
#From these files, we collected the best candidate unique alignment to the genome. 
# Install required packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("QuasR", "BSgenome", "Biostrings"))

library(QuasR)
library(Biostrings)

# 1. Load your Reference Genome (FASTA file)
genome_file <- "data/refgenome/arcgaz_anc_h1.fa"
probes <- fread("data/chip/GPL28271-57075.txt")
probe_seqs <- as.data.frame(cbind(probes$ID, probes$SourceSeq))

# Create FASTA lines
fasta_lines <- paste0(">", probe_seqs$V1, "\n", probe_seqs$V2)

# Write to file
writeLines(fasta_lines, "data/chip/probeseqs.fa")

# 2. Prepare Probe Sequences (create a fasta file of probe sequences)
# You need a dataframe with probe names and sequences
# For demonstration, creating a dummy fasta:
# write.table(probe_seqs, "data/chip/probeseqs.txt", row.names=F, sep = "\t")
# probe_seqs <- Biostrings::DNAStringSet(probe_seqs$cg00000165)
# writeXStringSet(probe_seqs, file="horvath_probes.fa")

# 3. Map probes
probe_seqs_txt <- data.frame("FileName" = paste0(getwd(), "/data/chip/probeseqs.fa"),
                             "SampleName" = "probes")

write.table(probe_seqs_txt, sep = "\t", file = "data/chip/probeseqs.txt", row.names=F)

proj <- qAlign("data/chip/probeseqs.txt",
               genome = genome_file,
               bisulfite = "no", alignmentParameter = "-k 2 -v 3") 

save(proj, file = "output/alignment/qalign.RData")

# 4. Extract alignment coordinates
aligned_probes <- alignments(proj)
head(aligned_probes)


