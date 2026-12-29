# code for processing the FLATFILE, which contains baseline covariates and
# the outcome variable

# load relevant libraries
# this library gives us functions for manipulating data
library(tidyverse)

# read the flatfile
flatfile <- data.frame(read.csv("../Data/FLATFILE.csv")) %>%
  # select relevant columns
  select(c(subjectid, visitid, age, gender, bmi, hypertn,
           dm, copd, chf, prior_mi, cva, pvd, redo, emergent,
           creatlst, hct, hdef, statin, acearb, iabpbinary,
           aki_by_48h, circarr, dialysis, weightkg, heightcm)) %>%
  # convert gender to a binary variable
  mutate(gender = if_else(gender=="MALE", 1, 0)) %>%
  # convert hypertn to a binary variable
  mutate(hypertn = if_else(hypertn=="YES", 1, 0)) %>%
  # convert aki to a binary variable
  mutate(aki_by_48h = if_else(aki_by_48h==TRUE, 1, 0)) %>%
  # keep only patients who did not have circulatory arrest
  filter(circarr == "NO") %>%
  # keep only patients who did not have pre-op dialysis
  filter(dialysis == "NO") %>%
  # remove columns not needed for analysis
  select(-c(circarr, dialysis)) %>%
  # compute BSA
  mutate(BSA = 0.007184 * weightkg^0.425 * heightcm^0.725) %>%
  # remove the columns for weight and height
  select(-c(weightkg, heightcm)) %>%
  # keep only rows that are fully observed, the most problematic
  # variable is hdef with 28 missing values
  drop_na()

print(head(flatfile))
print(length(unique(flatfile$visitid)))

saveRDS(flatfile, "flatfile.RDS")