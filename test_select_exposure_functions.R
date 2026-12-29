# code that tests the functions in select_exposure_functions.R

library(tidyverse)

source("select_exposures_functions.R")

# generate synthetic data
# set the seed so that simulations are reproducible
set.seed(0)

# first, generate fake data
n <- 1000
# create two uniform random variables
U1 <- runif(n, 0, 1)
U2 <- runif(n, 0, 1)
# a confounder C 
C <- rnorm(n, 0, 1)
# three treatment variables that depend on all previous
# variables
A1 <- rbinom(n, 1, plogis(C))
A2 <- rbinom(n, 1, plogis(A1))
# the third treatment variable is continuous
A3 <- rnorm(n, 0, 1) + A1 + A2

# create an outcome variable
Y <- rbinom(n, 1, plogis(A1 + A3))
# put all the variables in a dataframe
data <- tibble(U1=U1, U2=U2, C=C, A1=A1, A2=A2, A3=A3, Y=Y)

select_exposures("Y", c("A1", "A2", "A3"), rep(1, n), data, \(n) log(n))
