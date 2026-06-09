library(readxl); library(dplyr)
fitness <- read_excel("data/fitness_data_epi_males.xlsx")
effort <- read_excel("data/days_ashore_epi_males.xlsx")
load(file = "data/metadata_corrected.RData") 

ids <- unique(fitness[,c("SampleID", "uniqueID", "SamplingYear")])
effort <- left_join(effort, ids, by = c("uniqueID", "Season" = "SamplingYear"))

males <- subset(meta, Sex == "Male")
males <- left_join(males, fitness, by = c("SID" = "SampleID"))
males <- left_join(males, effort[,c("SampleID", "Season", "TotalDaysAshore", "TotalDaysAshoreCenter", "YearOfTenure")], by = c("SID" = "SampleID"))

# female data
data_f <- read_excel("data/Wrangled_metadata_2025.xlsx")
females <- subset(meta, Sex == "Female")
females_births <- left_join(females[,c("SID", "ID")], data_f[,c("MOTHER", "uniqueID_MOTHER", "PupBirthyear", "PupTissueID")], by = c("SID" = "MOTHER"))

#gen_match
