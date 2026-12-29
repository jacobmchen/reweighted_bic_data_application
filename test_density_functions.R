# code for testing the functions in learn_density_functions.R

# library for dataframe manipulations
library(tidyverse)

# import the learn density functions we seek to test
source("learn_density_functions.R")

# set the seed so that simulations are reproducible
set.seed(0)

# first, generate fake data
n <- 500
# create two uniform random variables
U1 <- runif(n, 0, 1)
U2 <- runif(n, 0, 1)
# a confounder C 
C <- rnorm(n, 0, 1)
# three treatment variables that depend on all previous
# variables
A1 <- rbinom(n, 1, plogis(C))
A2 <- rbinom(n, 1, plogis(C + A1))
# the third treatment variable is continuous
A3 <- rnorm(n, 0, 1) + C + A1 + A2
# put all the variables in a dataframe
data <- tibble(U1=U1, U2=U2, C=C, A1=A1, A2=A2, A3=A3)

# test discretizing the uniform random variables
# print(discretize_data(data, c("U1", "U2", "C")))

data <- standardize_data(data, c("C", "A3"), c("A1", "A2"))

learn_densities(FALSE, c("A1", "A2"), c("discrete", "discrete"), c(), data, "test")
