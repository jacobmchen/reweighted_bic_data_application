# code that implements processes for selecting relevant exposures
# based on the reweighted BIC

# library for data manipulation
library(tidyverse)

# declare a function for computing the reweighted bic
# outcome: a string containing the outcome of interest
# exposures: a vector of strings containing the exposures we want
# to evaluate
# weights: the weights we use to fit the regression and compute the
# reweighted bic
# data: the dataset to use
# penalty_func: a function for computing the penalty term as a function of
# the sample size
# print_reg: a boolean flag for whether to print the fitted regression
compute_rbic <- function(outcome, exposures, weights, data, penalty_func, print_reg=FALSE) {
    # create the formula, if there are no exposures to fit, just put an 
    # intercept term
    if (length(exposures) == 0) formula <- as.formula(paste(outcome, "~ 1"))
    else formula <- as.formula(paste(outcome, "~", paste(exposures, collapse=" + ")))

    # fit a reweighted linear logistic regression
    model <- glm(formula, family=binomial(link="logit"), data=data, weights=weights)
    # print the regression if needed
    if (print_reg) {
      print(model)
    }

    # use the model to make predictions
    predicted_probs <- predict(model, newdata=data, type="response")

    # compute the reweighted log-likelihood
    reweighted_LL <- 0
    outcome_values <- data %>% pull(outcome)
    for (i in 1:nrow(data)) {
        reweighted_LL <- reweighted_LL + weights[i] * 
            log(outcome_values[i] * predicted_probs[i] + (1-outcome_values[i]) * (1-predicted_probs[i]))
    }

    # computed the reweighted BIC
    rbic <- reweighted_LL - length(exposures) / 2 * penalty_func(nrow(data))

    return(rbic)
}

# declare a function that searches through the potential exposures
# and returns whether there exists an exposure that improves the 
# rbic
# outcome: a string containing the outcome of interest
# A_star: a vector of strings containing the exposures that have already
# been selected
# exposures_remain: a vector of strings containing the exposures that are
# still available to be selected from
# weights: the weights we use to fit the regression and compute the
# reweighted bic
# data: the dataset to use
# penalty_func: a function for computing the penalty term as a function of
# the sample size for the rbic
check_add <- function(outcome, A_star, exposures_remain, weights, data, penalty_func) {
    # if there is nothing we can add, return null
    if (length(exposures_remain) == 0) {
        return(NULL)
    }

    # iterate through the remaining exposures
    for (i in 1:length(exposures_remain)) {
        # create the list of exposures of A_star plus one more element
        A_prime <- c(A_star, exposures_remain[i])

        # check if adding an extra element gives you a better score
        if (compute_rbic(outcome, A_star, weights, data, penalty_func) <
            compute_rbic(outcome, A_prime, weights, data, penalty_func)) {
            # if so, return the element
            return(exposures_remain[i])
        }
    }

    # if none of the selected exposures improve the score, return NULL
    return(NULL)
}

# declare a function that searches through the selected exposures and
# see if removing exposures improves the score
# outcome: a string containing the outcome of interest
# A_star: a vector of strings containing the exposures that have already
# been selected
# weights: the weights we use to fit the regression and compute the
# reweighted bic
# data: the dataset to use
# penalty_func: a function for computing the penalty term as a function of
# the sample size for the rbic
check_remove <- function(outcome, A_star, weights, data, penalty_func) {
    # if there is nothing we can add, return null
    if (length(A_star) == 0) {
        return(NULL)
    }

    # iterate through the selected exposures
    for (i in 1:length(A_star)) {
        # create the list of exposures of A_star minus one element
        A_prime <- A_star[A_star != A_star[i]]

        # check if removing the one element gives you a better score
        if (compute_rbic(outcome, A_star, weights, data, penalty_func) <
            compute_rbic(outcome, A_prime, weights, data, penalty_func)) {
            # if so, return the element
            return(A_star[i])
        }
    }

    # if removing none of the exposures in A_star gives a better score
    # return NULL
    return(NULL)
}

# declare a function for selecting the exposures of interest using a forward
# pass then a backward pass where we remove variables
# outcome: a string containing the outcome of interest
# exposures: a vector of strings containing the exposures we want to
# select from
# weights: the weights we use to fit the regression and compute the
# reweighted bic
# data: the dataset to use
# penalty_func: a function for computing the penalty term as a function of
# the sample size for the rbic
select_exposures <- function(outcome, exposures, weights, data, penalty_func) {
    # declare an empty A_star
    A_star <- c()
    # delcare a vector to keep track of the remaining exposures
    exposures_remain <- exposures

    # first, start with the forward pass
    # check if adding elements improves the score
    to_add <- check_add(outcome, A_star, exposures_remain, weights, data, penalty_func)
    while (!is.null(to_add)) {
        # add the exposure that improves the score to A_star
        A_star <- c(A_star, to_add)
        # update remaining exposures to ones that have not been selected
        exposures_remain <- exposures[!exposures %in% A_star]

        # check if there is another element to add
        to_add <- check_add(outcome, A_star, exposures_remain, weights, data, penalty_func)
    }

    # next, perform the backward pass
    # check if removing an element improves the score
    to_remove <- check_remove(outcome, A_star, weights, data, penalty_func)
    while(!is.null(to_remove)) {
        # remove the exposure that improves the score
        A_star <- A_star[A_star != to_remove]

        # check if removing an element improves the score
        to_remove <- check_remove(outcome, A_star, weights, data, penalty_func)
    }
    
    # print the final regression
    compute_rbic(outcome, A_star, weights, data, penalty_func, print_reg=TRUE)

    return(A_star)
}
