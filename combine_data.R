# this file takes the covariate data and the DO2 metrics data and combines them

library(tidyverse)

source("learn_density_functions.R")

flatfile <- readRDS("flatfile.RDS") %>%
  rename(c(SubjectID=subjectid, VisitID=visitid))

DO2_metrics <- readRDS("DO2_metrics.RDS")

combined_data <- flatfile %>%
  inner_join(DO2_metrics, by="VisitID") %>%
  # remove the column BSA since bmi covers adjusting on height and weight
  select(-BSA) %>%
  # remove the columns for subject id and visit id since they are only
  # needed for joining dataframes
  select(-c(SubjectID, VisitID)) %>%
  # drop missing values since some rows have missing values for area
  # calculations
  drop_na()

# standardize the data
standardized_data <- standardize_data(combined_data,
                                      c("age", "bmi", "creatlst", "hct", "hdef",
                                        "nadir_DO2", "area_below_270", "area_below_300",
                                        "area_below_290", "area_below_250", "area_below_230",
                                        "area_below_210", "area_below_190", "area_below_170",
                                        "area_above_400", "area_above_450", "area_above_500",
                                        "xclamp_duration"),
                                      c("times_below_270", "times_below_50", "times_below_220",
                                        "times_below_170"))

standardized_data <- standardized_data %>%
  # remove area below 170 because it does not have enough variability to
  # discretize
  select(-c(area_below_170, area_above_500))

# discretize the continuous exposure variables
standardized_data <- discretize_data(standardized_data, 
                                     c("nadir_DO2", "area_below_270", "area_below_300",
                                       "area_below_290", "area_below_250", "area_below_230",
                                       "area_below_210", "area_below_190", 
                                       "area_above_400", "area_above_450",
                                       "xclamp_duration"))

standardized_data %>% slice_head(n=5) %>% print()
print(nrow(standardized_data))

saveRDS(standardized_data, "standardized_data.RDS")