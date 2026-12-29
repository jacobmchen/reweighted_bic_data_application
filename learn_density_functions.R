# code that implements functions for learning PMFs and PDFs of exposure variables

# library for maniputaling datasets
library(tidyverse)
# library for BART learner for flexibly learning a pmf
library(BART)
# library for learning densities using highly adaptive lasso
library(haldensify)

# function that takes in a dataframe as input and returns a new one with
# continuous variables properly scaled and discrete variables with number of categories truncated
# data: the dataset to scale
# scale_by_sd: a vector of strings containing the names of the columns to scale
# by the reciprocal of the standard deviation and mean
# truncate_categories: a vector of strings of the names of the columns to truncate
# the number of categories
# truncate_value: a number indicating the maximum value to keep for a discrete
# variable
standardize_data <- function(data, scale_by_sd, truncate_categories, truncate_value=3) {
  # make a copy of the data
  data_copy <- data
  
  data_copy <- data_copy %>%
      # across all of the columns in scale_by_sd, subtract the mean and divide
      # by the standard deviation
      mutate(across(all_of(scale_by_sd), \(x) (x - mean(x)) / sd(x)))

  data_copy <- data_copy %>%
      # across all of the columns in truncate_categories, if the value is greater
      # than truncate value replace it by truncate value
      mutate(across(all_of(truncate_categories), \(x) if_else(x > truncate_value, truncate_value, x)))

  return(data_copy)
}

# function that takes in a dataframe as input and returns a new one with
# with the specified variables discretized
discretize_data <- function(data, to_discretize, num_categories=4) {
  # make a copy of the data
  data_copy <- data

  # the continuous variables will have a lot 0s, which means there will
  # likely be a lot of ties, so we find the quantiles, make sure there are
  # at least two breaks, and discretize based on the quantiles; the maximum
  # number of categories is the user input num_categories
  bin_by_cut <- function(x, num_bins) {
    # find the quantiles of the observed data
    breaks <- quantile(x, probs=seq(0, 1, length.out=num_bins+1), names=FALSE)
    
    # get only the unique values of the quantiles
    breaks <- unique(breaks)
    print(breaks)

    # check if there is only one meaningful quantile
    if (length(breaks) <= 2) {
        stop("not enough quantiles when attempting to discretize")
    }

    # use the cut function to split the data into intervals
    return(as.integer(cut(x, breaks, include.lowest=TRUE)) - 1)
  }
  
  # discretize all the variables to discretize
  data_copy <- data_copy %>%
      mutate(across(all_of(to_discretize), \(x) bin_by_cut(x, num_categories)))

  return(data_copy)
}

# Learn the probability mass function for a discrete exposure given an adjustment
# set and dataset; this is used for discrete variables.
# read_from_rds: a boolean indicator for whether to use pre-computed RDS files
# exposure: the string containing the name of the exposure of interest
# adjustment_set: a vector containing the strings of the variables to adjust on
# analysis_data: the dataset
# filename_addon: a string containing the suffix of the filename of RDS files
# for the model and estimated densities
# RETURN: a list with two elements, the first element is the full probability matrix
# of the model's predicted probability of observing each possible value of the exposure,
# and the second element is the probability of observing the actual observed value
# of the exposure
learn_mass <- function(read_from_rds=FALSE, exposure, adjustment_set, analysis_data, filename_addon="") {
  # get the number of rows in the dataset
  n_obs <- nrow(analysis_data)
  
  # learn the mass p(exposure | adjustment_set) for discrete exposures
  
  # make a copy of the data
  analysis_data_copy <- analysis_data
  
  # get the exposure of interest
  A <- analysis_data_copy %>%
      select(all_of(exposure))
  # add 1 since mbart needs levels to start at 1
  A <- A + 1
  # cast the vector of exposures as a matrix
  A <- as.matrix(A)

  # get the covariates
  L <- analysis_data_copy %>%
    select(all_of(adjustment_set)) %>%
    as.matrix()

  # define the name of save file
  # the first file is the full probability matrix of predictions from BART
  filename_prob <- paste0("density_rds_files/prob_", exposure, filename_addon, ".RDS")
  # the second file is the vector of probabilities of observing the observed
  # value
  filename_density <- paste0("density_rds_files/density_", exposure, filename_addon, ".RDS")
  
  if (read_from_rds) {
    prob <- readRDS(filename_prob)
    
    density <- readRDS(filename_density)
    
    return(list(prob, density))
  } else {
    if (length(adjustment_set) == 0) {
        # if there is nothing to adjust for, then simply get the marginal probabilities
        # for observing each value, so the probability matrix will be the same for
        # each row

        # first, get a vector which is just repeating the observed probability table
        # n_obs times
        probabilities <- rep(prop.table(table(A)), times=n_obs)

        # then transform it into a matrix so that it has the same format as the BART
        # output
        prob <- matrix(probabilities, nrow=n_obs, byrow=TRUE)
    } else {
        # if there are variables to adjust for, then use BART to learn the probabilities
        bart_outputs <- mbart2(x.train=L, y.train=A, type="pbart", ndpost=1000, printevery=10000)
    
        # the raw output of prob.train.mean is just a vector of length sample size times number
        # of categories of outcome, so we can transform it to a matrix with number of rows equal
        # to the sample size where each column represents the probability of observing row i
        # to be equal to the observed value of row i for A
        prob <- matrix(bart_outputs$prob.train.mean, nrow=n_obs, byrow=TRUE)
    }

    saveRDS(prob, filename_prob)
    
    # iterate through the full probability matrix and extract the probability of observing the observed
    # treatment value for each row
    density <- c()
    for (i in 1:nrow(prob)) {
      # append to the vector the probability at row i of observing the actual value of A at row i
      density <- c(density, prob[i, A[i]])
    }
    
    # save the computed conditional density/PMF of A1
    saveRDS(density, filename_density)
    
    return(list(prob, density))
  }
}

# Learn the density for a continuous exposure given an adjustment set and dataset.
# read_from_rds: a boolean indicator for whether to use pre-computed RDS files
# exposure: the string containing the name of the exposure of interest
# adjustment_set: a vector containing the strings of the variables to adjust on
# analysis_data: the dataset
# filename_addon: a string containing the suffix of the filename of RDS files
# for the model and estimated densities
# RETURN: a list with two elements, the learned haldensify model and the predicted
# densities of each observation
learn_density <- function(read_from_rds=FALSE, exposure, adjustment_set, analysis_data, filename_addon="") {
  # compute the number of observations in our dataset
  n_obs <- nrow(analysis_data)
  
  # learn the density for f(exposure | adjustment_set)
  # make a copy of the data
  analysis_data_copy <- analysis_data
  
  # get the exposure of interest
  A <- analysis_data_copy %>%
      pull(exposure)
  
  # get the covariates
  L <- analysis_data_copy %>%
      select(all_of(adjustment_set))
  
  # define the name of save file
  filename_model <- paste0("density_rds_files/model_", exposure, filename_addon, ".RDS")
  filename_density <- paste0("density_rds_files/density_", exposure, filename_addon, ".RDS")
    
  if (read_from_rds) {
    model <- readRDS(filename_model)
    
    density <- readRDS(filename_density)
  
    return(list(model, density))
  } else {
    # use parameters same parameters as those specified in the example documentation
    model <- haldensify(A=A,  W=L,
                          n_bins=10,
                          grid_type="equal_range",
                          lambda_seq=exp(seq(-1, -10, length=10)),
                          max_degree=1,
                          reduce_basis=1/sqrt(n_obs))
    
    saveRDS(model, filename_model)
    
    density <- predict(model, new_A=A, new_W=L)
    saveRDS(density, filename_density)
    
    return(list(model, density))
  }
}

# learn the densities of a list of exposures using the chain rule
# read_from_rds: a boolean indicating whether we should use pre-computed RDS files
# exposures: a list of strings containing the exposures we want to learn the densities
# for
# exposures_data_types: a list of strings containing the data types of the exposures;
# the possible data types are either discrete or continuous
# covariates: a list of strings containing the covariates that need to always be adjusted on
# data: the dataset
# filename_addon: the suffix for the filename
learn_densities <- function(read_from_rds=TRUE, exposures, exposures_data_types, covariates, data, filename_addon) {
  index <- 1
  # declare the lists to store the learned models and densities
  learned_models <- list()
  learned_densities <- list()
  
  # keep track of a vector of the densities of the treatments that we have already
  # learned
  learned_exposures <- c()
  
  for (i in 1:length(exposures)) {
    # get the treatment whose density we want to learn
    cur_exposure <- exposures[i]
    
    # add the current treatment to a vector of those we don't want to adjust for
    learned_exposures <- c(learned_exposures, cur_exposure)
    
    # the adjustment set is all covariates, all treatments we have not learned yet,
    # excluding this one
    # (exposures %in% learned_exposures) returns a vector of booleans that tells us
    # whether each element in exposures is in the vector learned_exposures
    to_adjust <- c(covariates, exposures[! (exposures %in% learned_exposures)])
    print(paste("learning", cur_exposure, "with adjustment set"))
    print(to_adjust)

    # create a copy of the dataset
    data_copy <- data
  
    if (exposures_data_types[i] == "continuous") {
      # if length of to_adjust is empty, then create a column of 1's and adjust on that
      if (length(to_adjust) == 0) {
          data_copy <- data_copy %>%
              mutate(int=1)

          to_adjust <- c("int")
      }

      # if the exposure is continuous, then use haldensify to learn its density
      output <- learn_density(read_from_rds=read_from_rds, exposure=cur_exposure, adjustment_set=to_adjust, analysis_data=data_copy,
                              filename_addon=paste0(filename_addon, index))
    } else {
      # otherwise, the exposure is discrete, so use bart
      output <- learn_mass(read_from_rds=read_from_rds, exposure=cur_exposure, adjustment_set=to_adjust, analysis_data=data_copy,
                           filename_addon=paste0(filename_addon, index))
    }

    # save the learned model and density in two lists
    learned_models[[index]] <- output[[1]]
    learned_densities[[index]] <- output[[2]]

    # increment the index for the list
    index <- index + 1
  }
  
  return(learned_densities)
}
