## Here, we prepare the fitness data for males and females
## and then test how EAA is related to fitness proxies / reproductive investment

### load packages ####
pacman::p_load(readxl, dplyr, data.table, tibble, ggplot2, lme4, brms)

### load data ####
load(file = "data/metadata_corrected.RData") 
fitness <- read_excel("data/fitness/fitness_data_epi_males[87].xlsx")
effort <- read_excel("data/fitness/days_ashore_epi_males.xlsx")
inbreeding <- fread("data/smlh_Froh.txt")
msat <- read_excel("data/sMLH_msats_all_genotyped_individuals.xlsx")
pat <- read_excel("data/fitness/n_paternities_males_per_year_per_male.xlsx")
#data_f <- read_excel("data/Wrangled_metadata_2025.xlsx") # old file from 2025, 2026 is more updated
females <- subset(meta, Sex == "Female" & Age > 0) 
mother_ids <- females[,c("SID", "Age")]
data_f <- read_excel("data/Wrangled_metadata_2026_new.xlsx")

### load theme and clock helper functions ####
source("scripts/theme_ggplot.R")
source("scripts/functions/clock_helpers.R")

#### Prep data #####
# Add SAM index to the df with male counts per year
sam <- read.table("data/newsam.1957.2007.seas.txt", header = T) %>%
  rownames_to_column("year") %>%
  mutate(year = as.numeric(year)) %>%
  mutate(annual_mean = as.numeric(ANN)) %>%
  dplyr::select(year, annual_mean)

# Simple LM
summary(lm(sam$annual_mean ~  sam$year))

# Year and SAM are correlated. Create detrended SAM variable (= residuals from the lm on SAM)
detrend <- function(x) resid(lm(x ~ seq(x)))

sam$detrended_annual_mean <- detrend(sam$annual_mean) # where you pass annual SAM values from the entire time series

#### Prep male data ####

# NB this fitness dataframe contains parameters not used in the manuscript, we only focus on paternities

# adults only
males <- subset(meta, Sex == "Male" & Age > 0)

# for adult males we want: total days present before sampling year 
#(because sampling is done at the start of the season) and total number of years present before that year
tenure <- left_join(males[,c("SID", "Age")], 
                    fitness[,c("SampleID", "uniqueID", "PupBirthyear", "SamplingYear", "sMLH_9msat", "sMLH_39msat")], by = c("SID" = "SampleID"))

# several accidental recaptures, so same unique ID - year have different sample IDs. manually correct
tenure$SID[which(tenure$uniqueID == "ID_V9_10500" & tenure$SamplingYear == 2015)]
effort$SampleID[which(effort$uniqueID == "ID_V9_10500" & effort$Season == 2015)]
effort$SampleID[which(effort$uniqueID == "ID_V9_10500" & effort$Season == 2015)] <- "AGM14059"

tenure$SID[which(tenure$uniqueID == "ID_V9_13704" & tenure$SamplingYear == 2021)]
effort$SampleID[which(effort$uniqueID == "ID_V9_13704" & effort$Season == 2021)]
effort$SampleID[which(effort$uniqueID == "ID_V9_13704" & effort$Season == 2021)] <- "AGM20015"

tenure$SID[which(tenure$uniqueID == "ID_V9_946" & tenure$SamplingYear == 2013)]
effort$SampleID[which(effort$uniqueID == "ID_V9_946" & effort$Season == 2013)]
effort$SampleID[which(effort$uniqueID == "ID_V9_946" & effort$Season == 2013)] <- "AGM12062"

effort_cum <- effort %>%
  arrange(uniqueID, Season) %>%
  group_by(uniqueID) %>%
  mutate(
    first_repro_year = min(Season, na.rm = TRUE),  # earliest year of reproduction
    cum_days = cumsum(TotalDaysAshore),
    cum_years = row_number(),
    days_before = lag(cum_days, default = 0),
    years_before = lag(cum_years, default = 0)
  ) %>%
  ungroup() %>%
  dplyr::select(uniqueID, SampleID, Season, first_repro_year,
                days_before, years_before)

# join
tenure <- left_join(tenure, effort_cum, by = c("SID" = "SampleID", "SamplingYear" = "Season", "uniqueID"))
tenure$age_first_repro <- tenure$first_repro_year - tenure$PupBirthyear

# merge with acceleration
# EEA based on all samples clock and male-specific
# samples = all samples
load(file = "output/clock/clock_coef_sex_specific.RData")
out_male <- readRDS("output/output_loocv_glmnet_males.rds")

# add age acceleration
out_male <- data.frame(sample_id = out_male$sample_id, predictions = out_male$predictions, observed = out_male$observed)
out_male <- add_age_accel(out_male, "predictions", age_col = "observed")

tenure <- left_join(tenure, out_male, by = c("SID" = "sample_id"))
tenure$year_first_repro <- tenure$PupBirthyear + tenure$age_first_repro

# also calculate average sam in past years
tenure <- tenure %>%
  rowwise() %>%
  mutate(
    mean_dSAM_before_sampling = mean(
      sam$detrended_annual_mean[sam$year < SamplingYear & sam$year >= PupBirthyear],
      na.rm = TRUE
    ),
    mean_SAM_before_sampling = mean(
      sam$annual_mean[sam$year < SamplingYear & sam$year >= PupBirthyear],
      na.rm = TRUE
    ),
    mean_dSAM_before_repro = mean(
      sam$detrended_annual_mean[sam$year < year_first_repro & sam$year >= PupBirthyear],
      na.rm = TRUE
    )) %>%  ungroup()

tenure <- left_join(tenure, sam, by = c("PupBirthyear" = "year")) # birthyear

## Estrous
# number of females in estrous in a season in a male's territory
estrous <- readxl::read_excel("data/fitness/n_estrous_females_per_year_per_male.xlsx")

estrous_cum <- estrous %>%
  arrange(uniqueID, Season) %>%
  group_by(uniqueID) %>%
  mutate(
    estrous_before = lag(cumsum(total_estrous_females), default = 0)
  ) %>%
  ungroup()

tenure <- left_join(tenure, estrous_cum, by = c("uniqueID", "SamplingYear" = "Season"))

## Unique neighbours
# this parameter -> how many unique other males are in within 2m radius of the focal male within a season
neighbours <- readxl::read_excel("data/fitness/n_unique_neighbours_epi_males.xlsx")

neighbours_cum <- neighbours %>%
  arrange(uniqueID, Season) %>%
  group_by(uniqueID) %>%
  mutate(
    neighbours_before = lag(cumsum(n_unique_neighbours), default = 0)
  ) %>%
  ungroup()

tenure <- left_join(tenure, neighbours_cum, by = c("uniqueID", "SamplingYear" = "Season"))

# Paternities
pat_cum <- pat %>%
  arrange(uniqueID_dad, ConceptionYr) %>%
  group_by(uniqueID_dad) %>%
  mutate(
    cum_pups = cumsum(n_pups),
    pups_before = lag(cum_pups, default = 0)) %>%
  ungroup() 

tenure <- left_join(tenure, pat_cum, by = c("uniqueID" = "uniqueID_dad", "SamplingYear" = "ConceptionYr"))

## save file
save(tenure, file = "output/fitness/tenure_data.RData")

#### Prep female data ####

# need to add sampling year, first add age and date of birth
mother <- subset(data_f, PupTissueID %in% mother_ids$SID) %>% dplyr::select(c("PupTissueID", "PupBirthyear"))
names(mother) <- c("SID", "birthyear")
mother_ids <- left_join(mother_ids, mother, by = "SID")
mother_ids$Samplingyear <- mother_ids$Age + mother_ids$birthyear

# select number of pups per mother
pups_all <- subset(data_f, FemaleTissueID %in% mother_ids$SID) %>% dplyr::select(c("FemaleTissueID", "PupBirthyear", "PupTissueID")) # could consider only taking genetic match mothers
names(pups_all) <- c("SID", "Samplingyear", "PupTissueID")

# again, count number of pups a female has had BEFORE the sampling year
pups_yearly <- pups_all %>%
  group_by(SID, Samplingyear) %>%
  summarise(n_pups = n(), .groups = "drop") 

first_repro_females <- pups_all %>%
  group_by(SID) %>%
  summarise(first_repro_year = min(Samplingyear, na.rm = TRUE),
            .groups = "drop")

pups_cum <- mother_ids %>%
  left_join(pups_yearly, by = c("SID")) %>%
  filter(Samplingyear.y < Samplingyear.x) %>%   # earlier years only
  group_by(SID, year = Samplingyear.x) %>%
  summarise(
    pups_before = sum(n_pups, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  right_join(mother_ids, by = c("SID", "year" = "Samplingyear")) %>%
  mutate(pups_before = coalesce(pups_before, 0)) %>%
  left_join(first_repro_females, by = "SID") %>%   
  mutate(
    age_first_repro = first_repro_year  - birthyear       
  )

# only those pups that survived
survived_pups <- subset(data_f, survived == 1)
pups_yearly_survived<- pups_all %>%
  mutate(PupTissueID %in% survived_pups$PupTissueID) %>%
  group_by(SID, Samplingyear) %>%
  summarise(n_pups = n(), .groups = "drop") 

pups_cum_survived <- mother_ids %>%
  left_join(pups_yearly_survived, by = c("SID")) %>%
  filter(Samplingyear.y < Samplingyear.x) %>%   # earlier years only
  group_by(SID, year = Samplingyear.x) %>%
  summarise(
    pups_before_survived = sum(n_pups, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  right_join(mother_ids, by = c("SID", "year" = "Samplingyear")) %>%
  mutate(pups_before_survived = coalesce(pups_before_survived, 0)) %>%
  left_join(first_repro_females, by = "SID") %>%   
  mutate(
    age_first_repro = first_repro_year  - birthyear       
  )

pups_cum <- left_join(pups_cum, pups_cum_survived[,c("SID", "pups_before_survived")])

hist(pups_cum$age_first_repro)

# merge with acceleration
out_female <- readRDS("output/output_loocv_glmnet_females.rds")

# add age acceleration
out_female <- data.frame(sample_id = out_female$sample_id, predictions = out_female$predictions, observed = out_female$observed)
out_female <- add_age_accel(out_female, "predictions", age_col = "observed")

pups_per_mom <- left_join(pups_cum, out_female, by = c("SID" = "sample_id"))

# merge with sam
pups_per_mom <- left_join(pups_per_mom, sam, by = c("birthyear" = "year")) # birthyear
pups_per_mom$year_first_repro <- pups_per_mom$birthyear + pups_per_mom$age_first_repro

# sam
pups_per_mom <- pups_per_mom %>%
  rowwise() %>%
  mutate(
    mean_dSAM_before_sampling = mean(
      sam$detrended_annual_mean[sam$year < year & sam$year >= birthyear],
      na.rm = TRUE
    ),
    mean_SAM_before_sampling = mean(
      sam$annual_mean[sam$year < year & sam$year >= birthyear],
      na.rm = TRUE
    ),
    mean_dSAM_before_repro = mean(
      sam$detrended_annual_mean[sam$year < year_first_repro & sam$year >= birthyear],
      na.rm = TRUE
    )) %>%  ungroup()

pups_per_mom <- pups_per_mom %>% mutate(age_cat = as.factor(case_when(Age == 0 ~ "pup",
                                                                      Age > 0 ~ "adult")))


# add froh
pups_per_mom <- left_join(pups_per_mom, inbreeding[,c("SID", "sMLH_39msat", "Froh")], by = c("SID"))

save(pups_per_mom, file = "output/fitness/pups_per_mom_data.RData")

#### Pups #### not analysed in MS

pups <- subset(meta, Age == 0)
pups <- left_join(pups[,c("SID", "Sex")], data_f[,c("PupTissueID", "PupWeight", "PupBirthyear")], by = c("SID" = "PupTissueID"))

out_all <- readRDS("output/output_loocv_glmnet_allsamples.rds")
out_all <- data.frame(sample_id = out_all$sample_id, predictions = out_all$predictions, observed = out_all$observed)
out_all <- add_age_accel(out_all, "predictions", age_col = "observed")

pups <- left_join(pups, out_all, by = c("SID" = "sample_id"))
save(pups, file = "output/fitness/pups_weight.RData")

#### Fitness models ####
# male data = tenure
# female data = pups_per_mom 

# load fitness data
load("output/fitness/pups_per_mom_data.RData")
load("output/fitness/tenure_data.RData")

### residuals ####
residuals <- rbind(data.frame("SID" = pups_per_mom$SID, "res" = pups_per_mom$residual_predictions, "sex" = "F", "age" = pups_per_mom$Age),
                   data.frame("SID" =tenure$SID, "res" = tenure$residual_predictions, sex = "M", "age" = tenure$Age))

library("plotrix")

mean(abs(residuals$res[which(residuals$sex == "F")]), na.rm=T)
std.error(abs(residuals$res[which(residuals$sex == "F")]), na.rm=T)
mean(abs(residuals$res[which(residuals$sex == "M")]), na.rm=T)
std.error(abs(residuals$res[which(residuals$sex == "M")]), na.rm=T)

summary(lm(abs(res) ~ sex + age, data = residuals))

#### bayes models ####

# female model
brm_f <- brm(residual_predictions ~ (pups_before) + (age_first_repro) + (Age) + 
               (mean_SAM_before_sampling) + (Froh), 
             data = pups_per_mom,
             family = "Gaussian",
             prior = prior(normal(0,1), class = b),
             cores =8, control = list(adapt_delta = 0.99, max_treedepth = 15),
             iter = 1000000, thin = 1000, warmup = 500000, seed = 1908)

brm_m <- brm(residual_predictions ~ scale(days_before) + scale(age_first_repro) + scale(Age) + 
               scale(mean_SAM_before_sampling) + scale(sMLH_39msat), 
             data = tenure,
             family = "Gaussian",
             prior = prior(normal(0,1), class = b),
             cores =8, control = list(adapt_delta = 0.99, max_treedepth = 15),
             iter = 1000000, thin = 1000, warmup = 500000, seed = 1908)

summary(brm_f)
summary(brm_m)

save(brm_f, file = "output/fitness/brm_females_combined.RData")
save(brm_m, file = "output/fitness/brm_males_combined.RData")

source("scripts/functions/function_diagnose_brms.R")
pacman::p_load(brms, bayesplot)
diagnose_brm_f <- diagnose(brm_f, modelname = "female")
diagnose_brm_m <- diagnose(brm_m, modelname = "male")

diagnose_brm_f$areas
diagnose_brm_f$autocor_sd
diagnose_brm_f$autocor_beta
diagnose_brm_f$neff
diagnose_brm_f$rhat
diagnose_brm_f$trace_sd
diagnose_brm_f$trace_beta
diagnose_brm_f$collin_beta
diagnose_brm_f$diverge_beta

diagnose_brm_m$areas
diagnose_brm_m$autocor_sd
diagnose_brm_m$autocor_beta
diagnose_brm_m$neff
diagnose_brm_m$rhat
diagnose_brm_m$trace_sd
diagnose_brm_m$trace_beta
diagnose_brm_m$collin_beta
diagnose_brm_m$diverge_beta

#### prep for supp table metadata ####
load(file = "data/metadata_corrected.RData")
load("output/fitness/pups_per_mom_data.RData")
load("output/fitness/tenure_data.RData")
load("output/fitness/pups_weight.RData")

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

