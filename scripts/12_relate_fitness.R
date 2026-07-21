pacman::p_load(readxl, dplyr, data.table, tibble, ggplot2)
fitness <- read_excel("data/fitness_data_epi_males[87].xlsx")
effort <- read_excel("data/days_ashore_epi_males[91].xlsx")
smlh <- read_excel("data/sMLH_msats_all_genotyped_individuals.xlsx")

#write.csv(prediction, file = "output/predicted_ages.csv", row.names = F, quote=F)
source("scripts/theme_ggplot.R")

load(file = "data/metadata_corrected.RData") 

load(file = "output/clock/clock_coef_all.RData")
samples     <- results_all$samples

#### sam data ####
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

#### calculate fitness proxy ####

# adults only
males <- subset(meta, Sex == "Male" & Age > 0)

# for adult males we want: total days present before sampling year 
#(because sampling is done at the start of the season) and total number of years present before that year
tenure <- left_join(males[,c("SID", "Age")], fitness[,c("SampleID", "uniqueID", "PupBirthyear", "SamplingYear", "sMLH_9msat", "sMLH_39msat")], by = c("SID" = "SampleID"))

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
    cum_days = cumsum(TotalDaysAshore),
    cum_years = row_number(),  # since each row = a year present
    days_before = lag(cum_days, default = 0),
    years_before = lag(cum_years, default = 0)
  ) %>%
  ungroup() %>%
  dplyr::select(uniqueID, SampleID, Season, days_before, years_before)

# join
tenure <- left_join(tenure, effort_cum, by = c("SID" = "SampleID", "SamplingYear" = "Season", "uniqueID"))

# merge with acceleration
tenure <- left_join(tenure, samples[,c("SID", "pred_loocv", "residual_loocv")], by = "SID")

# model
ggplot(tenure, aes(x = residual_loocv)) + geom_histogram()

# merge with sam, sam here is in the birth year of the individual
tenure <- left_join(tenure, sam, by = c("PupBirthyear" = "year")) # birthyear

m_males_days <- lmerTest::lmer(residual_loocv ~ days_before + detrended_annual_mean + Age + (1|SamplingYear), data = tenure)
summary(m_males_days)
plot(m_males_days)

m_males_years <- lmerTest::lmer(residual_loocv ~ years_before + detrended_annual_mean + Age + (1|SamplingYear), data = tenure)
summary(m_males_years)
plot(m_males_years)

predict <- subset(tenure, !is.na(residual_loocv))
predict$fitted_residual_loocv <- predict(m_males_days)
ggplot(predict, aes(x = years_before, y = fitted_residual_loocv)) +
  geom_point() + geom_smooth(method='lm')

ggplot(tenure, aes(x = days_before, y = residual_loocv)) + geom_smooth(method='lm') + geom_point()
ggplot(tenure, aes(x = years_before, y = residual_loocv)) + geom_smooth(method='lm') + geom_point()

save(tenure, file = "output/tenure_data.RData")

# also calculate average sam in past years
tenure <- tenure %>%
  rowwise() %>%
  mutate(
    mean_SAM_before_sampling = mean(
      sam$detrended_annual_mean[sam$year < SamplingYear & sam$year >= PupBirthyear],
      na.rm = TRUE
    )) %>%  ungroup()

summary(lmerTest::lmer(residual_loocv ~ days_before + mean_SAM_before_sampling + Age + (1|SamplingYear), data = tenure)) # pos tendency! more days, higher residual (higher age)
summary(lmerTest::lmer(residual_loocv ~ years_before + mean_SAM_before_sampling + Age + (1|SamplingYear), data = tenure)) # NS


#### female data ####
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

pups_cum <- mother_ids %>%
  left_join(pups_yearly, by = c("SID")) %>%
  filter(Samplingyear.y < Samplingyear.x) %>%   # keep only earlier years
  group_by(SID, year = Samplingyear.x) %>%
  summarise(
    pups_before = sum(n_pups, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  right_join(mother_ids, by = c("SID", "year" = "Samplingyear")) %>%
  mutate(pups_before = coalesce(pups_before, 0))

# merge with acceleration
pups_per_mom <- left_join(pups_cum, samples[,c("SID", "pred_loocv", "residual_loocv")], by = "SID")

# merge with sam
pups_per_mom <- left_join(pups_per_mom, sam, by = c("birthyear" = "year")) # birthyear

# model
ggplot(pups_per_mom, aes(x = residual_loocv)) + geom_histogram()

summary(lm(residual_loocv ~ pups_before , data = pups_per_mom)) # ns
summary(lmerTest::lmer(residual_loocv ~ pups_before + detrended_annual_mean + Age + (1|birthyear), data = pups_per_mom))

# sam
pups_per_mom <- pups_per_mom %>%
  rowwise() %>%
  mutate(
    mean_SAM_before_sampling = mean(
      sam$detrended_annual_mean[sam$year < SamplingYear & sam$year >= birthyear],
      na.rm = TRUE
    )) %>%  ungroup()

summary(lmerTest::lmer(residual_loocv ~ pups_before + mean_SAM_before_sampling + Age + (1|birthyear), data = pups_per_mom))

# control for SAM of birth year but could be sex-specific, given year then SAM also affects that reproduce
# average SAM across last years

ggplot(pups_per_mom, aes(x = pups_before, y = residual_loocv)) + geom_smooth(method='lm') + geom_point() + 
  labs(x= "Number of pups before focal year", y = "Residual (LOOCV)") -> plot_females

ggsave(plot_females, file = "plots/fitness/female_pups_residual.png", width=8, height = 6)

pups_per_mom <- left_join(pups_per_mom, smlh, by = c("SID" = "SampleID"))
summary(lmerTest::lmer(residual_loocv ~ sMLH_9msat + detrended_annual_mean + Age + (1|birthyear), data = pups_per_mom))
save(pups_per_mom, file = "output/pups_per_mom.RData")

summary(lmerTest::lmer(residual_loocv ~ sMLH_9msat + mean_SAM_before_sampling + Age + (1|birthyear), data = pups_per_mom))

##### now model pups - BW: development ####

pups <- subset(meta, Age == 0)
pups <- left_join(pups[,c("SID", "Sex")], data_f[,c("PupTissueID", "PupWeight", "PupBirthyear")], by = c("SID" = "PupTissueID"))
pups <- left_join(pups, samples[,c("SID", "pred_loocv", "residual_loocv")], by = "SID")

save(pups, file = "output/pups_weight.RData")

# model
ggplot(pups, aes(x = residual_loocv)) + geom_histogram()
summary(lmerTest::lmer(residual_loocv ~ PupWeight + Sex + (1|PupBirthyear), data = pups)) # NS
ggplot(pups, aes(x = PupWeight, y = residual_loocv)) + geom_smooth(method='lm') + geom_point()

### model inbreeding both for males and females ####
#inbreeding

pups_per_mom$SamplingYear = pups_per_mom$year
tenure$Sex <- "Male"
pups_per_mom$Sex <- "Female"
inbreeding <- rbind(tenure[,c("SID", "residual_loocv", "SamplingYear", "sMLH_9msat", "sMLH_39msat", "Sex", "Age", "detrended_annual_mean", "mean_SAM_before_sampling")],
                    pups_per_mom[,c("SID", "residual_loocv", "SamplingYear", "sMLH_9msat", "sMLH_39msat", "Sex", "Age", "detrended_annual_mean", "mean_SAM_before_sampling")])

summary(lmerTest::lmer(residual_loocv ~ sMLH_39msat + Sex + detrended_annual_mean+ Age+ (1|SamplingYear), data = inbreeding)) # NS
summary(lmerTest::lmer(residual_loocv ~ sMLH_9msat + Sex + detrended_annual_mean+Age+(1|SamplingYear), data = inbreeding)) # NS
ggplot(inbreeding, aes(x = sMLH_39msat, y = residual_loocv)) + geom_smooth(method='lm') + geom_point()

summary(lmerTest::lmer(residual_loocv ~ sMLH_39msat + Sex + mean_SAM_before_sampling+ Age+ (1|SamplingYear), data = inbreeding)) # NS
