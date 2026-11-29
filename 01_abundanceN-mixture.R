## ---------------------------
##
## Script name: 01_abundanceN-mixture.R 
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
# 3. Goodness-of-fit tests for N-mixture models

# Load libraries
library(unmarked) # occupancy models
library(AICcmodavg) # Goodness-of-fit tests
library(ggplot2) # plotting

##### 1. Load data ---------------------------------------------------------------

# Here, our data represent the same sites for occupancy models, but with counts at 50 sites (vs occupancy at 100 sites)

# Load covariate data (re-using data from single-season occupancy data)
survey_effort <- read.csv("data/p_rainbowicus_survey_effort.csv",
                          # First variable ("X") has row.names but not data
                          row.names = "X")
site_cov <- read.csv("data/p_rainbowicus_site_cov.csv",
                            # First variable ("X") has row.names but not data
                            row.names = "X")

# Read csv of count detection history (50 sites, 3 visits)
y <- read.csv("data/p_rainbowicus_observed_counts.csv",
              # First variable ("X") has row.names but not data
              row.names = "X")

head(y)

# 2. Fit Generalized Linear Model (GLM) -----------------------------------

# Re-arrange data (every count as one row)
glm_count_data <- data.frame(count = y,
                             )


# Need to account for repeat observations at a site

count_glm <- glm(count ~ crop_prop + wetland_prop + (1|site),
                 data = glm_count_data)

##### 2. Fit N-mixture models -------------------------------------------------

# Setup unmarked frame
nmixture_unmarkedFrame <- unmarkedFramePCount(y = y,
                                              siteCovs = site_cov,
                                              obsCovs  = list(survey_effort = survey_effort))

# Summary of data
summary(nmixture_unmarkedFrame)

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
        newdata = data.frame(forest = 0, agri = 0))

# Predicted mean detection probability with 95% confidence interval
predict(nmixture_m1, 
        type = "det", 
        newdata = data.frame(effort = 0))

# Fit model with covariates
nmixture_m2 <- pcount(~ effort # First formula is detection
                      ~ forest + agri, # Second formula is state (i.e., abundance). No "," separating the formulas
                      K = 100, # Upper indect integration; higher = slower but should be higher than maximum observed count
                      data = nmixture_unmarkedFrame) # data is an unmarkedFramePCount object (not a dataframe)

# Summary of model
summary(nmixture_m2)

# Estimated Coefficients
coef(nmixture_m2, type = "state")  # abundance
coef(nmixture_m2, type = "det")    # detection

# Predicted abundance (at average covariate levels) with 95% confidence interval
predict(nmixture_m2, 
        type = "state", 
        newdata = data.frame(forest = 0, agri = 0))

# Predicted detection probability (at average covariate levels) with 95% confidence interval
predict(nmixture_m2, 
        type = "det", 
        newdata = data.frame(effort = 0))

# Predict abundance across a range of forest 
forest_newdata <- data.frame(forest = seq(min(site_cov$forest), 
                                  max(site_cov$forest), 
                                  length = 100),
                     agri = 0)
forest_predictions <- forest_newdata |>
  cbind(predict(nmixture_m2, 
                type = "state", 
                newdata = forest_newdata))

# Plot effect and uncertainty
ggplot(data = forest_predictions, aes(x = forest, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x', se = FALSE) +
  labs(x = "Forest (scaled)", y = "Predicted abundance per site") +
  theme_classic()

# Predict abundance across a range of agri 
agri_newdata <- data.frame(agri = seq(min(site_cov$agri), 
                                              max(site_cov$agri), 
                                              length = 100),
                                 forest = 0)
agri_predictions <- agri_newdata |>
  cbind(predict(nmixture_m2, 
                type = "state", 
                newdata = agri_newdata))

# Plot effect and uncertainty
ggplot(data = agri_predictions, aes(x = agri, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x') +
  labs(x = "Agriculture (scaled)", y = "Predicted abundance per site") +
  theme_classic()

# Predict effort effect on detection probability across a range
effort_newdata <- data.frame(effort = seq(min(effort), 
                                          max(effort), 
                                          length = 100))
effort_predictions <- effort_newdata |>
  cbind(predict(nmixture_m2, 
                type = "det", 
                newdata = effort_newdata))

# Plot effect and uncertainty
ggplot(data = effort_predictions, aes(x = effort, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x') +
  scale_y_continuous(limits = c(0, 1.0), breaks = seq(from = 0 , to = 1.0, by = 0.25)) +
  labs(x = "Effort (scaled)", y = "Predicted detection probability") +
  theme_classic()

##### 3. Goodness of Fit Tests for N-Mixture Models ---------------------------------------------------

# Similar to occupancy models, we can use a goodness-of-fit test that
# generates detection histories based on a model using bootstrapping, and
# compares those to observed data (compared chi-square in observed vs simulated data)
m1_Nmix_gof_boot <- Nmix.gof.test(nmixture_m1,
                                  # Demonstrate with small number of sims, 
                                  # but then change to large number (e.g. 1000)
                                  nsim = 100)

# View results
print(m1_Nmix_gof_boot)

# Similar to occupancy models, we can use a goodness-of-fit test that
# generates detection histories based on a model using bootstrapping, and
# compares those to observed data (compared chi-square in observed vs simulated data)
m2_Nmix_gof_boot <- Nmix.gof.test(nmixture_m2,
                                  # Demonstrate with small number of sims, 
                                  # but then change to large number (e.g. 1000)
                                  nsim = 100)

# View results
print(m2_Nmix_gof_boot)

## END