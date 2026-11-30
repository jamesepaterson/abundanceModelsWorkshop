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


##### 1. Load libraries and data ---------------------------------------------------------------

# Load libraries
library(dplyr) # data organization
library(unmarked) # occupancy models
library(AICcmodavg) # Goodness-of-fit tests
library(lme4) # GLMM
library(DHARMa) # GLMM diagnostics
library(ggplot2) # plotting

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

# Re-arrange data to long-form (every count as one row) with all covariates for GLMM
count_long_data <- y |>
  mutate(site = 1:nrow(y)) |>
  pivot_longer(cols = V1:V3,
               names_to = "survey",
               values_to = "count") |>
  mutate(survey = case_when(
    survey == "V1" ~ 1,
    survey == "V2" ~ 2 ,
    survey == "V3" ~ 3
  )
  ) |>
  left_join(site_cov,
            by = "site")

# Need to account for repeat observations at a site

count_glmer <- glmer(count ~ crop_prop + wetland_prop + (1|site),
                 family = "poisson",
                 data = count_long_data,
                 control = glmerControl(optimizer = "bobyqa", 
                                        optCtrl = list(maxfun = 2e5)))

# DHaRMA check of residuals
count_glmer_sim_resid <- simulateResiduals(count_glmer)

# Plot
plot(count_glmer_sim_resid)

# Test for overdispersion (not overdispersed)
testDispersion(count_glmer)

# Model summary
summary(count_glmer)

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
nmixture_m2 <- pcount(~ survey_effort # First formula is detection
                      ~ wetland_prop + crop_prop, # Second formula is state (i.e., abundance). No "," separating the formulas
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
                     crop_prop = 0)
wetland_predictions <- wetland_newdata |>
  cbind(predict(nmixture_m2, 
                type = "state", 
                newdata = wetland_newdata))

# Plot effect and uncertainty
ggplot(data = wetland_predictions, aes(x = wetland_prop, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x', se = FALSE) +
  labs(x = "Wetland (proportion)", y = "Predicted abundance per site") +
  theme_classic()

# Predict abundance across a range of agri 
crop_newdata <- data.frame(crop_prop = seq(min(site_cov$crop_prop), 
                                              max(site_cov$crop_prop), 
                                              length = 100),
                                 wetland_prop = 0)
crop_predictions <- crop_newdata |>
  cbind(predict(nmixture_m2, 
                type = "state", 
                newdata = crop_newdata))

# Plot effect and uncertainty
ggplot(data = crop_predictions, aes(x = crop_prop, y = Predicted)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "lightgray", alpha = 0.5) +
  stat_smooth(col = "black", method = "loess", formula = 'y ~ x') +
  labs(x = "Crop (proportion)", y = "Predicted abundance per site") +
  theme_classic()

# Predict effort effect on detection probability across a range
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
                                  nsim = 500)

# View results
print(m2_Nmix_gof_boot)

## END