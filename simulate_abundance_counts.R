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

# Setup a survey effort covariate that affects detection
# It is an integer between 1 and 20 per survey, which could represent 
# things like trap-nights, survey hours, or number of recording minutes
set.seed(4321)
survey_effort <- matrix(nrow = n_sites,
                        ncol = n_surveys,
                        data = sample(1:20, 
                                      size = n_sites*n_surveys,
                                      replace = TRUE))

# Save
write.csv(survey_effort, "data/p_rainbowicus_survey_effort.csv")

# Setup a site covariate dataframe (one row per site, one column per variable)
site_cov <- data.frame(site = 1:n_sites,
                       wetland_prop = rnorm(n_sites,
                                            mean = 0.15,
                                            sd = 0.05),
                       crop_prop = rnorm(n_sites,
                                         mean = 0.5,
                                         sd = 0.15))

# Save
write.csv(site_cov, "data/p_rainbowicus_site_cov.csv")

# Parameters for abundance sub-model
beta0 <- log(3.5) # Intercept
beta1_wetland <- 0.2   # effect of forest
beta2_crop <- -0.08 # effect of agri

# lambda = log-link abundance. I've added some random noise.
lambda <- exp(beta0 + (beta1_wetland*site_cov$wetland_prop) + 
                (beta2_crop*site_cov$crop_prop) + 
                rnorm(length(site_cov$crop_prop), 
                      mean = 0, sd = 0.6))

# Latent state (true abundance)
set.seed(2468)
N_true <- rpois(n_sites, lambda)
N_true 

# Setup parameters for detection sub-model
alpha0 <- qlogis(0.2)
alpha1_effort <- 0.15  # effort increases detection

# detection probability (logit link), with some noise
p <- plogis(alpha0 +
              (alpha1_effort * as.matrix(survey_effort)) +
              matrix(data = rnorm(ncol(survey_effort)*nrow(survey_effort), 
                           mean = 0, sd = 0.05),
                     nrow = nrow(survey_effort),
                     ncol = ncol(survey_effort)))
              

# Matrix to hold observed counts
y <- matrix(NA, n_sites, n_surveys)

for (i in 1:n_sites) {
  for (j in 1:n_surveys) {
    y[i, j] <- rbinom(1, size = N_true[i], prob = p[i, j])
  }
}

head(y)

write.csv(y, "data/p_rainbowicus_observed_counts.csv")

## END
