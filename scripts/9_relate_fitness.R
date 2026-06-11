library(readxl); library(dplyr)
fitness <- read_excel("data/fitness_data_epi_males[37].xlsx")
effort <- read_excel("data/days_ashore_epi_males[39].xlsx")
load(file = "output/predicted_ages.RData")
write.csv(prediction, file = "output/predicted_ages.csv", row.names = F, quote=F)

load(file = "data/metadata_corrected.RData") 
 
# adults only
males <- subset(meta, Sex == "Male" & Age > 0)

# for adult males we want: total days present before sampling year 
#(because sampling is done at the start of the season) and total number of years present before that year
tenure <- left_join(males[,c("SID", "Age")], fitness[,c("SampleID", "uniqueID", "PupBirthyear", "SamplingYear", "sMLH_39msat")], by = c("SID" = "SampleID"))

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
tenure <- left_join(tenure, prediction[,c("SID", "pred_age", "residual")], by = "SID")

# model
ggplot(tenure, aes(x = residual)) + geom_histogram()

# both very zero-inflated and right-tailed, use MASS
summary(lm(residual ~ days_before, data = tenure)) # sig positive! more days, higher residual (higher age)
summary(lm(residual ~ years_before, data = tenure)) # sig positive! more years, higher residual (higher age)

ggplot(tenure, aes(x = residual, y = days_before)) + geom_smooth(method='lm') + geom_point()
ggplot(tenure, aes(x = residual, y = years_before)) + geom_smooth(method='lm') + geom_point()

#inbreeding
summary(lm(residual ~ sMLH_39msat, data = tenure)) # NS
ggplot(tenure, aes(x = residual, y = sMLH_39msat)) + geom_smooth(method='lm') + geom_point()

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
pups_per_mom <- left_join(pups_cum, prediction[,c("SID", "pred_age", "residual")], by = "SID")

# model
ggplot(pups_per_mom, aes(x = residual)) + geom_histogram()

summary(lm(residual ~ pups_before, data = pups_per_mom)) # sig positive! more pups, higher residual (higher age)
# control for SAM of birth year but could be sex-specific, given year then SAM also affects that reproduce
# average SAM across last years

ggplot(pups_per_mom, aes(x = residual, y = pups_before)) + geom_smooth(method='lm') + geom_point()

pups_per_mom <- left_join(pups_per_mom, sMLH_msats_all_genotyped_individuals, by = c("SID" = "SampleID"))
summary(lm(residual ~ sMLH_9msat, data = pups_per_mom))

##### now model pups - BW: development ####

pups <- subset(meta, Age == 0)
pups <- left_join(pups[,c("SID", "Sex")], data_f[,c("PupTissueID", "PupWeight")], by = c("SID" = "PupTissueID"))
pups <- left_join(pups, prediction[,c("SID", "pred_age", "residual")], by = "SID")

# model
ggplot(pups, aes(x = residual)) + geom_histogram()
summary(lm(residual ~ PupWeight + Sex, data = pups)) # NS
ggplot(pups, aes(x = residual, y = PupWeight)) + geom_smooth(method='lm') + geom_point()

