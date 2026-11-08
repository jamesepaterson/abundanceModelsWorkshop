# ---------------------------
##
## Script name: simulate_abundance_counts.R
##
## Purpose of script: Simulate abundance counts for gitting GLMs and N-mixture models
##
## Author: James Paterson
## 
## Date Created: 2026-11-08
##
## Email: j_paterson@ducks.ca
##
## ---------------------------

# N-Mixture simulation

# Load libraries
library(unmarked) # occupancy models
library(AICcmodavg) # Goodness-of-fit tests
library(ggplot2) # plotting

##### 1. Load/simulate data ---------------------------------------------------------------

n_sites <- 50
n_surveys <- 3
K <- 30

# Load covariate data (re-using data from single-season occupancy data)
effort <- read.csv("data/single_effort.csv",
                   # First variable ("X") has row.names but not data
                   row.names = "X")[1:50,]
site_cov <- read.csv("data/single_site_cov.csv",
                     # First variable ("X") has row.names but not data
                     row.names = "X") [1:50,]

# Parameters for abundance sub-model
beta0 <- log(2) # Intercept
beta1_forest <- 0.08   # effect of forest
beta2_agri <- -0.10 # effect of agri

# lambda = log-link abundance. I've added some random noise.
lambda <- exp(beta0 + (beta1_forest*site_cov$forest) + (beta2_agri*site_cov$agri) + rnorm(length(site_cov$agri), mean = 0, sd = 0.6))

# Latent state (true abundance)
set.seed(2468)
N_true <- rpois(n_sites, lambda)
N_true 

# Setup parameters for detection sub-model
alpha0 <- qlogis(0.2)
alpha1_effort <- 0.15  # effort increases detection

# detection probability (logit link), with some noise
p <- plogis(alpha0 +
              (alpha1_effort + matrix(rnorm(length(effort)*nrow(effort), 
                                            mean = 0, sd = 0.05),
                                      nrow = nrow(effort),
                                      ncol = ncol(effort)))  * as.matrix(effort))

# Matrix to hold observed counts
y <- matrix(NA, n_sites, n_surveys)

for (i in 1:n_sites) {
  for (j in 1:n_surveys) {
    y[i, j] <- rbinom(1, size = N_true[i], prob = p[i, j])
  }
}

head(y)

write.csv(y, "data/nmixture_counts.csv")
