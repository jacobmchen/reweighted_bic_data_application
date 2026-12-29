# code for selecting significant exposures for predicting aki

library(tidyverse)

source("global_variables.R")
source("select_exposures_functions.R")

# read the data
data <- readRDS("standardized_data.RDS")

data %>% slice_head(n=5) %>% print()

# read the weights
weights_stand <- readRDS("weights_stand.RDS")

# initialize weights that are all 1s to represent not adjusting
# for confounding
weights_ones <- rep(1, nrow(data))

print("sample size")
print(nrow(data))

A_star_adjusted_threefourthn <- select_exposures("aki_by_48h", exposures, weights_stand, data, \(n) n^(3/4))
print("adjusted, threefourth n")
print(A_star_adjusted_threefourthn)

A_star_adjusted_rootn <- select_exposures("aki_by_48h", exposures, weights_stand, data, \(n) n^(1/2))
print("adjusted, root n")
print(A_star_adjusted_rootn)

A_star_adjusted_logn <- select_exposures("aki_by_48h", exposures, weights_stand, data, \(n) log(n))
print("adjusted, log n")
print(A_star_adjusted_logn)

A_star_not_adjusted_threefourthn <- select_exposures("aki_by_48h", exposures, weights_ones, data, \(n) n^(3/4))
print("not adjusted, threefourth n")
print(A_star_not_adjusted_threefourthn)

A_star_not_adjusted_rootn <- select_exposures("aki_by_48h", exposures, weights_ones, data, \(n) n^(1/2))
print("not adjusted, root n")
print(A_star_not_adjusted_rootn)

A_star_not_adjusted_logn <- select_exposures("aki_by_48h", exposures, weights_ones, data, \(n) log(n))
print("not adjusted, log n")
print(A_star_not_adjusted_logn)