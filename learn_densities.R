# file for learning the densities of the DO2 metrics in the data

library(tidyverse)

source("global_variables.R")
source("learn_density_functions.R")

# read the standardized data
data <- readRDS("standardized_data.RDS")

data %>% slice_head(n=5) %>% print()

exposures_data_types <- c("discrete", "discrete", "discrete", "discrete",
                          "discrete", "discrete", "discrete", "discrete",
                          "discrete", "discrete", "discrete", "discrete",
                          "discrete", "discrete", "discrete")

# learn the conditional densities
conditional_densities <- learn_densities(read_from_rds=FALSE, exposures, exposures_data_types, covariates,
                                         data, "_conditional")
# save the conditional densities as an RDS file
saveRDS(conditional_densities, "conditional_densities.RDS")

# learn the marginal densities
marginal_densities <- learn_densities(read_from_rds=FALSE, exposures, exposures_data_types, c(),
                                         data, "_marginal")
# save the marginal densities as an RDS file
saveRDS(marginal_densities, "marginal_densities.RDS")
