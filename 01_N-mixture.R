## ---------------------------
##
## Script name: 01_N-mixture.R 
##
## Purpose of script: GLM and N-mixture models of abundance in R
##
## Author: James Paterson
##
## Date Created: 2026-11-08
##
## ---------------------------

# Outline
# 1. Load/simulate data
# 2. Fit N-mixture models
# 3. Fit N-mixture model with covariates
# 4. Goodness-of-fit tests for N-mixture models

##### 1. Load libraries and data ---------------------------------------------------------------

# Load libraries
library(dplyr) # data organization
library(unmarked) # occupancy and N-mixture models
library(AICcmodavg) # Goodness-of-fit tests
library(ggplot2) # plotting

# Here, our data represent the same sites for occupancy models, but with counts at 50 sites (vs occupancy at 100 sites)

# Load covariate data (re-using data from single-season occupancy data)
survey_effort <- read.csv("data/example_n-mixture_survey_effort.csv",
                          # First variable ("X") has row.names but not data
                          row.names = "X")
site_cov <- read.csv("data/example_n-mixture_site_cov.csv",
                     # First variable ("X") has row.names but not data
                     row.names = "X")

# Read csv of count detection history (50 sites, 3 visits)
y <- read.csv("data/example_n-mixture_counts.csv",
              # First variable ("X") has row.names but not data
              row.names = "X")

head(y)

##### 2. Fit N-mixture models -------------------------------------------------

# Setup unmarked frame
nmixture_unmarkedFrame <- unmarkedFramePCount(y = y,
                                              siteCovs = site_cov,
                                              obsCovs  = list(survey_effort = survey_effort))

# Summary of data
summary(nmixture_unmarkedFrame)

# Fit intercept only model
nmixture_m1 <- pcount(~ 1 # First formula is detection
                      ~ 1, # Second formula is state (i.e., abundance). No "," separating the formulas
                      K = 100, # Upper index of integration; higher = slower but should be higher than maximum observed count
                      data = nmixture_unmarkedFrame) # data is an unmarkedFramePCount object (not a dataframe)

# Summary of model
summary(nmixture_m1)

# Estimated Coefficients
coef(nmixture_m1, type = "state")  # abundance
coef(nmixture_m1, type = "det")    # detection

# Predicted mean abundance with 95% confidence interval
predict(nmixture_m1, 
        type = "state", 
        newdata = data.frame(wetland_prop = mean(site_cov$wetland_prop), 
                             crop_prop = mean(site_cov$crop_prop)))

# Predicted mean detection probability with 95% confidence interval
predict(nmixture_m1, 
        type = "det", 
        newdata = data.frame(survey_effort = mean(as.matrix(survey_effort))))


##### 3. Fit N-mixture model with covariates ----------------------------------

# Fit model with covariates
nmixture_m2 <- pcount(~ survey_effort # First formula is detection
                      ~ wetland_prop + crop_prop, # Second formula is state (i.e., abundance). No "," separating the formulas
                      K = 100, # Upper index of integration; higher = slower but should be higher than maximum observed count
                      data = nmixture_unmarkedFrame) # data is an unmarkedFramePCount object (not a dataframe)

# Summary of model
summary(nmixture_m2)

# Estimated Coefficients
coef(nmixture_m2, type = "state")  # abundance
coef(nmixture_m2, type = "det")    # detection

# Predicted abundance (at average covariate levels) with 95% confidence interval
predict(nmixture_m2, 
        type = "state", 
        newdata = data.frame(wetland_prop = mean(site_cov$wetland_prop), 
                             crop_prop = mean(site_cov$crop_prop)))

# Predicted detection probability (at average covariate levels) with 95% confidence interval
predict(nmixture_m2, 
        type = "det", 
        newdata = data.frame(survey_effort = mean(as.matrix(survey_effort))))

# Predict abundance across a range of wetland_prop
wetland_newdata <- data.frame(wetland_prop = seq(min(site_cov$wetland_prop), 
                                                 max(site_cov$wetland_prop), 
                                                 length = 100),
                              crop_prop = mean(site_cov$crop_prop))
wetland_predictions <- wetland_newdata |>
  cbind(predict(nmixture_m2, 
                type = "state", 
                newdata = wetland_newdata))

# Plot effect and uncertainty
ggplot(data = wetland_predictions, aes(x = wetland_prop, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x', se = FALSE) +
  labs(x = "Wetland (proportion)", y = "Predicted abundance per site") +
  scale_y_continuous(breaks = seq(0, 14, by = 2),
                     limits = c(0, 15)) +
  theme_classic()

# Predict abundance across a range of crop_prop
crop_newdata <- data.frame(crop_prop = seq(min(site_cov$crop_prop), 
                                           max(site_cov$crop_prop), 
                                           length = 100),
                           wetland_prop = mean(site_cov$wetland_prop))
crop_predictions <- crop_newdata |>
  cbind(predict(nmixture_m2, 
                type = "state", 
                newdata = crop_newdata))

# Plot effect and uncertainty
ggplot(data = crop_predictions, aes(x = crop_prop, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x') +
  labs(x = "Crop (proportion)", y = "Predicted abundance per site") +
  scale_y_continuous(breaks = seq(0, 20, by = 2),
                     limits = c(0, 20)) +
  theme_classic()

# Predict survey effort effect on detection probability across a range
survey_effort_newdata <- data.frame(survey_effort = seq(min(survey_effort), 
                                                        max(survey_effort), 
                                                        length = 100))
survey_effort_predictions <- survey_effort_newdata |>
  cbind(predict(nmixture_m2, 
                type = "det", 
                newdata = survey_effort_newdata))

# Plot effect and uncertainty
ggplot(data = survey_effort_predictions, aes(x = survey_effort, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x') +
  scale_y_continuous(limits = c(0, 1.0), breaks = seq(from = 0 , to = 1.0, by = 0.25)) +
  labs(x = "Survey Effort", y = "Predicted detection probability") +
  theme_classic()

##### 4. Goodness of Fit Tests for N-Mixture Models ---------------------------------------------------

# Similar to occupancy models, we can use a goodness-of-fit test that
# generates detection histories based on a model using bootstrapping, and
# compares those to observed data (compared chi-square in observed vs simulated data)
m1_Nmix_gof_boot <- Nmix.gof.test(nmixture_m1,
                                  # Demonstrate with small number of sims, 
                                  # but then change to large number (e.g. >1000)
                                  nsim = 500)

# View results
print(m1_Nmix_gof_boot)

# Similar to occupancy models, we can use a goodness-of-fit test that
# generates detection histories based on a model using bootstrapping, and
# compares those to observed data (compared chi-square in observed vs simulated data)
m2_Nmix_gof_boot <- Nmix.gof.test(nmixture_m2,
                                  # Demonstrate with small number of sims, 
                                  # but then change to large number (e.g. >1000)
                                  nsim = 500)

# View results
print(m2_Nmix_gof_boot)

## END