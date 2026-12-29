# file for computing the weights after learning from learn_densities.R

source("global_variables.R")

# the weights are p(A_1, ..., A_k) / p(A_1, ..., A_k | C), which we computed
# via chain rule

# read the standardized dataset
data <- readRDS("standardized_data.RDS")

# declare the numerator and denominator
numerator <- numeric(nrow(data))
denominator <- numeric(nrow(data))

# to compute the weights, we compute the log of the products in the numerator
# and denominator
for (i in 1:length(exposures)) {
  # get the string for the current exposure
  cur_exposure <- exposures[i]
  
  # read the RDS file for the numerator, which is the vector of marginal probabilities
  # for each row
  marginal <- readRDS(paste0("density_rds_files/density_", cur_exposure, "_marginal", i, ".RDS"))
  
  # read the RDS file for the denominator, which is the conditional probability
  conditional <- readRDS(paste0("density_rds_files/density_", cur_exposure, "_conditional", i, ".RDS"))
  
  # add to the numerator the natural log of the marginal probabilities
  numerator <- numerator + log(marginal)
  
  # add to the denominator the natural log of the conditional probabilities
  denominator <- denominator + log(conditional)
}

# to get the logarithm of the ratio, take the numerator and subtract out the denominator
log_ratio <- numerator - denominator

# to get the weights, take the exponent of the log ratio
weights <- exp(log_ratio)

# standardize the weights so that they sum to n
weights_stand <- weights / mean(weights)

# save the standardized weights to an RDS file
saveRDS(weights_stand, "weights_stand.RDS")