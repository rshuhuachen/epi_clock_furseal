# load packages and data

pacman::p_load(tidyverse)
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

# sex of two pups is ambiguous: set to NA
meta$Sex[which(meta$SID == "AGP00152")] <- NA 
meta$Sex[which(meta$SID == "AGP10195")] <- NA 

rm(meta_lab)

# some samples are repeated and come from the same individual:

# Individual 1: AGM09002 (11 yo) , AGM13012 (15 yo), AGP98003 (0 yo)
# Individual 2: AGM16006 (9 yo), AGM20015 (13 yo), AGP07053 (0 yo)
# Individual 3: AGM16055 (9 yo), AGM20020 (13 yo), AGP07471 (0 yo)
# Individual 4: AGM06119 (10 yo), AGM12062 (16 yo), AGP96041 (0 yo)
# Individual 5: AGM03104 (9 yo), AGM08050 (14 yo)

# add this info by appending the unique ID for each unique Sample ID (SID)
# this info is stored across a few different sheets that contain fitness data, load them as below

fitness_male <- readxl::read_excel("data/days_ashore_epi_males.xlsx")
ids_male <- fitness_male[,c("SampleID", "uniqueID")]

fitness_male2 <- readxl::read_excel("data/fitness_data_epi_males[87].xlsx")
ids_male2 <- fitness_male2[,c("SampleID", "uniqueID")]

fitness_female <- readxl::read_excel("data/Wrangled_metadata_2025.xlsx")
ids_female <- unique(fitness_female[,c("MOTHER", "uniqueID_MOTHER")])
names(ids_female) <- c("SampleID", "uniqueID")

#fitness_female_new <- readxl::read_excel("data/Wrangled_metadata_2026_new.xlsxer ")
#ids_female_new <- unique(fitness_female_new[,c("FemaleTissueID", "uniqueID_female")]) 
# when using this file, the difference is that some unique IDs are now V9 and not V8, only from the females
# but also some IDs are missing: skip for now and check later when calculating fitness proxies
#names(ids_female_new) <- c("SampleID", "uniqueID")

ids_pup <- unique(fitness_female[,c("PupTissueID", "uniqueID_pup")])
names(ids_pup) <- c("SampleID", "uniqueID")

ids <- unique(rbind(ids_male, ids_male2, ids_female, ids_pup))

# there are duplicates: this is because the unique_id got multiple versions. manually correct

ids_dup <- ids %>%
  group_by(across(SampleID)) %>%
  filter(n() > 1) %>%
  ungroup()

# dups because there are V8 and V9 versions of unique ID. select those that have V9 which is the latest version
wrong_version <- ids_dup %>%
  filter(grepl("V8", uniqueID))

`%!in%` = Negate(`%in%`)
ids_sub <- subset(ids, uniqueID %!in% wrong_version$uniqueID)

meta <- left_join(meta, ids_sub, by = c("SID" = "SampleID"))

#### save updated and corrected metadata file ####

save(meta, file = "data/metadata_corrected.RData")


## prep for supp table
load(file = "data/metadata_corrected.RData")
load("output/pups_per_mom_data.RData")
load("output/tenure_data.RData")
load("output/pups_weight.RData")

birthyear_pup <- as.data.frame(cbind(pups$SID, pups$PupBirthyear, pups$PupBirthyear))
birthyear_f <- pups_per_mom %>% select(c("SID", "year", "birthyear"))
birthyear_m <- tenure %>% select(c("SID", "Year", "PupBirthyear"))

names(birthyear_pup) <- c("SID", "sampling_year", "birth_year")
names(birthyear_f) <- c("SID", "sampling_year", "birth_year")
names(birthyear_m) <- c("SID", "sampling_year", "birth_year")

birthyear <- rbind(birthyear_pup, birthyear_f, birthyear_m)
meta_clean <- meta %>% select(c("SID", "uniqueID", "Sex", "Age"))
meta_clean <- left_join(meta_clean, birthyear, by = "SID")
meta_clean <- arrange(meta_clean, uniqueID)

write.csv(meta_clean, file = "data/metadata_table_supps.csv", quote=F, row.names=F)
