pacman::p_load(readxl, dplyr, data.table, tibble, ggplot2, lme4)
fitness <- read_excel("data/fitness_data_epi_males[87].xlsx")
effort <- read_excel("data/days_ashore_epi_males.xlsx")
smlh <- read_excel("data/sMLH_msats_all_genotyped_individuals.xlsx")

source("scripts/theme_ggplot.R")
source("scripts/functions/clock_helpers.R")

load(file = "data/metadata_corrected.RData") 

#smlh_data <- left_join(meta[,c("SID", "uniqueID", "Sex")], smlh[,c("SampleID", "uniqueID", "sMLH_39msat")], by = c("SID" = "SampleID"))
#write.csv(smlh_data, file = "data/missing_smlh.csv", quote=F, row.names = F)

#### Prep data #####
#### SAM data ####
#~~ Add SAM index to the df with male counts per year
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
    )) %>%  ungroup()

tenure <- left_join(tenure, sam, by = c("PupBirthyear" = "year")) # birthyear

## Estrous
# number of females in estrous in a season in a male's territory
estrous <- readxl::read_excel("data/n_oestrus_females_per_year_per_male.xlsx")

estrous_cum <- estrous %>%
  arrange(uniqueID, Season) %>%
  group_by(uniqueID) %>%
  mutate(
    estrous_before = lag(cumsum(total_oestrus_females), default = 0)
  ) %>%
  ungroup()

tenure <- left_join(tenure, estrous_cum, by = c("uniqueID", "SamplingYear" = "Season"))

## Unique neighbours
# this parameter -> how many unique other males are in within 2m radius of the focal male within a season
neighbours <- readxl::read_excel("data/n_unique_neighbours_epi_males.xlsx")

neighbours_cum <- neighbours %>%
  arrange(uniqueID, Season) %>%
  group_by(uniqueID) %>%
  mutate(
    neighbours_before = lag(cumsum(n_unique_neighbours), default = 0)
  ) %>%
  ungroup()

tenure <- left_join(tenure, neighbours_cum, by = c("uniqueID", "SamplingYear" = "Season"))
save(tenure, file = "output/tenure_data.RData")

#### Prep female data ####
data_f <- read_excel("data/Wrangled_metadata_2025.xlsx")
females <- subset(meta, Sex == "Female" & Age > 0)
mother_ids <- females[,c("SID", "Age")]

# need to add sampling year, first add age and date of birth
mother <- subset(data_f, PupTissueID %in% mother_ids$SID) %>% dplyr::select(c("PupTissueID", "PupBirthyear"))
names(mother) <- c("SID", "birthyear")
mother_ids <- left_join(mother_ids, mother, by = "SID")
mother_ids$Samplingyear <- mother_ids$Age + mother_ids$birthyear

# select number of pups per mother
pups_all <- subset(data_f, MOTHER %in% mother_ids$SID) %>% dplyr::select(c("MOTHER", "PupBirthyear", "PupTissueID")) # could consider only taking genetic match mothers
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

hist(pups_cum$age_first_repro)

# merge with acceleration
out_female <- readRDS("output/output_loocv_glmnet_females.rds")

# add age acceleration
out_female <- data.frame(sample_id = out_female$sample_id, predictions = out_female$predictions, observed = out_female$observed)
out_female <- add_age_accel(out_female, "predictions", age_col = "observed")

pups_per_mom <- left_join(pups_cum, out_female, by = c("SID" = "sample_id"))

# merge with sam
pups_per_mom <- left_join(pups_per_mom, sam, by = c("birthyear" = "year")) # birthyear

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
    )) %>%  ungroup()

pups_per_mom <- pups_per_mom %>% mutate(age_cat = as.factor(case_when(Age == 0 ~ "pup",
                                                                      Age > 0 ~ "adult")))


#### Pups ####

pups <- subset(meta, Age == 0)
pups <- left_join(pups[,c("SID", "Sex")], data_f[,c("PupTissueID", "PupWeight", "PupBirthyear")], by = c("SID" = "PupTissueID"))
pups <- left_join(pups, samples[,c("SID", "pred_loocv", "residual_loocv")], by = "SID")

save(pups, file = "output/pups_weight.RData")

out_all <- readRDS("output/output_loocv_glmnet_allsamples.rds")
out_all <- data.frame(sample_id = out_all$sample_id, predictions = out_all$predictions, observed = out_all$observed)
out_all <- add_age_accel(out_all, "predictions", age_col = "observed")

pups <- left_join(pups, out_all, by = c("SID" = "sample_id"))

#### Fitness models ####
# male data = tenure
# female data = pups_per_mom 

#### effect of age on residual? ####
summary(lm(residual_predictions ~ Age, data = tenure)) # older, lower residual
summary(lm(residual_predictions ~ Age, data = pups_per_mom)) # older, lower residual

ggplot(tenure, aes(x = Age, y = residual_predictions)) + geom_point() + geom_smooth(method='lm')
ggplot(pups_per_mom, aes(x = Age, y = residual_predictions)) + geom_point() + geom_smooth(method='lm')

#### is there an effect of SAM on the residuals? ####

summary(lm(residual_predictions ~ annual_mean, data = tenure)) #NS
summary(lm(residual_predictions ~ detrended_annual_mean, data = tenure)) #NS

summary(lm(residual_predictions ~ annual_mean, data = pups_per_mom)) #NS
summary(lm(residual_predictions ~ detrended_annual_mean, data = pups_per_mom)) #NS

summary(lm(residual_predictions ~ mean_SAM_before_sampling, data = tenure)) #NS, small trend
summary(lm(residual_predictions ~ mean_dSAM_before_sampling, data = tenure)) #NS

summary(lm(residual_predictions ~ mean_SAM_before_sampling, data = pups_per_mom)) #NS
summary(lm(residual_predictions ~ mean_dSAM_before_sampling, data = pups_per_mom)) #NS

#### male models ####
ggplot(tenure, aes(x = residual_predictions)) + geom_histogram() #pretty normal distribution

# days onshore
m_males_days <- lm(residual_predictions ~ days_before + Age, data = tenure)
summary(m_males_days) # ns

# years onshore
m_males_years <- lm(residual_predictions ~ years_before + Age, data = tenure)
summary(m_males_years) # ns

# age at first repro
summary(lm(residual_predictions ~ age_first_repro + Age, data = tenure)) # ns

# unique neighbours
summary(lm(residual_predictions ~ neighbours_before + Age, data = tenure)) # ns

# estrous
summary(lm(residual_predictions ~ estrous_before + Age, data = tenure)) # positive tendency (p = 0.07)

# plot
predict <- subset(tenure, !is.na(residual_predictions))
predict$fitted_residual_loocv <- predict(m_males_days)
ggplot(predict, aes(x = days_before, y = fitted_residual_loocv)) +
  geom_point() + geom_smooth(method='lm')

# plot fitted values
predict_m <- subset(tenure, !is.na(residual_predictions) & !is.na(estrous_before))
predict_m$estr_adj <- resid(lm(estrous_before ~ Age, data = predict_m))
predict_m$pred_resid <- resid(lm(residual_predictions ~ Age, data = predict_m))

ggplot(predict_m, aes(x = estr_adj, y = pred_resid)) +
  geom_point() +
  geom_smooth(method = "lm", se = TRUE, level = 0.95, col = "darkblue") +
  labs(x = "Adjusted number of days a territory with an estrous male was defended",
       y = "Residual predictions (adjusted for age)")-> plot_males

plot_males

ggsave(plot_males, file = "plots/fitness/male_estrous_residual.png", width=8, height = 6)

#### female models ###
# model
ggplot(pups_per_mom, aes(x = residual_loocv)) + geom_histogram()

summary(lm(residual_predictions ~ pups_before + Age, data = pups_per_mom)) # NS
m_age_first_repro_f <- lm(residual_predictions ~ age_first_repro + Age, data = pups_per_mom) # sig
summary(m_age_first_repro_f)

# plot fitted values
predict_f <- subset(pups_per_mom, !is.na(residual_predictions) & !is.na(age_first_repro))
predict_f$afr_adj <- resid(lm(age_first_repro ~ Age, data = predict_f))
predict_f$pred_resid <- resid(lm(residual_predictions ~ Age, data = predict_f))

ggplot(predict_f, aes(x = afr_adj, y = pred_resid)) +
  geom_point() +
  geom_smooth(method = "lm", se = TRUE, level = 0.95, col = "darkred") +
  labs(x = "Adjusted age at first reproduction",
    y = "Residual predictions (adjusted for age)")-> plot_females

ggsave(plot_females, file = "plots/fitness/female_AFR_residual.png", width=8, height = 6)

### Inbreeding models ####
pups_per_mom <- left_join(pups_per_mom, smlh, by = c("SID" = "SampleID"))
summary(lmerTest::lmer(residual_loocv ~ sMLH_9msat + detrended_annual_mean + Age + (1|birthyear), data = pups_per_mom))
save(pups_per_mom, file = "output/pups_per_mom.RData")

summary(lmerTest::lmer(residual_loocv ~ sMLH_9msat + mean_SAM_before_sampling + Age + (1|birthyear), data = pups_per_mom))
summary(lmerTest::lmer(residual_loocv ~ sMLH_9msat*mean_SAM_before_sampling + Age + (1|birthyear), data = pups_per_mom))


##### pup models ####

summary(lm(residual_predictions ~ PupWeight + Sex, data = pups)) # NS

### model inbreeding both for males and females ####
#inbreeding

pups_per_mom$SamplingYear = pups_per_mom$year
tenure$Sex <- "Male"
pups_per_mom$Sex <- "Female"
inbreeding2 <- rbind(tenure[,c("SID", "residual_loocv", "SamplingYear", "sMLH_9msat", "sMLH_39msat", "Sex", "Age", "detrended_annual_mean", "mean_SAM_before_sampling")],
                    pups_per_mom[,c("SID", "residual_loocv", "SamplingYear", "sMLH_9msat", "sMLH_39msat", "Sex", "Age", "detrended_annual_mean", "mean_SAM_before_sampling")])

summary(lmerTest::lmer(residual_loocv ~ sMLH_39msat + Sex + detrended_annual_mean+ Age+ (1|SamplingYear), data = inbreeding)) # NS
summary(lmerTest::lmer(residual_loocv ~ sMLH_9msat + Sex + detrended_annual_mean+Age+(1|SamplingYear), data = inbreeding)) # NS
ggplot(inbreeding, aes(x = sMLH_39msat, y = residual_loocv)) + geom_smooth(method='lm') + geom_point()

summary(lmerTest::lmer(residual_loocv ~ sMLH_39msat + Sex + mean_SAM_before_sampling+ Age+ (1|SamplingYear), data = inbreeding)) # NS

