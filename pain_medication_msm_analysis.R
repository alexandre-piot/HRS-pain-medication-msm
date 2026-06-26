################################################################################
# Loneliness and Social Isolation as Predictors of Pain Medication Use
# Transitions in Older Adults
#
# Analysis code for the multi-state Markov models (msm) and coefficient plots.
#
# Data source: Health and Retirement Study (HRS), waves 2014-2022.
#   Data are not distributed with this repository. They are available from the
#   HRS repository and the RAND Center for the Study of Aging:
#   https://hrs.isr.umich.edu/
################################################################################


# ------------------------------------------------------------------------------
# Packages
# ------------------------------------------------------------------------------
# install.packages(c("msm", "haven", "tidyverse", "readr", "dplyr",
#                    "ggplot2"))

library(msm)
library(haven)
library(tidyverse) 
library(readr)
library(dplyr)
library(ggplot2)


# ------------------------------------------------------------------------------
# Data
# ------------------------------------------------------------------------------
mydata <- read_dta("HRS_R_Data/main_R.dta")

# Household wealth treated as a categorical covariate
mydata$hwealth <- as.factor(mydata$hwealth)

# Generator matrix shared by all models.
# States: 1 = medication use, 2 = no medication use, 3 = death (absorbing).
# Transitions are reciprocal between states 1 and 2, and unidirectional into
# death from both states 1 and 2.
Q <- rbind(c(0, 1, 1),
           c(1, 0, 1),
           c(0, 0, 0))

# msm optimiser control settings shared by all models
msm_control <- list(fnscale = 4000, maxit = 500, trace = 1,
                    REPORT = 1, reltol = 1e-16)


################################################################################
# PART 1: OPIOID MODELS (outcome = state1)
################################################################################

statetable.msm(state1, hhidpn, data = mydata)

# --- Unconditional model (no covariates) -------------------------------------
msm0 <- msm(state1 ~ time,
            subject = hhidpn,
            data = mydata,
            qmatrix = Q,
            control = msm_control,
            gen.inits = TRUE)
msm0

# --- Loneliness --------------------------------------------------------------
# Model 1: unadjusted (exposure only)
lone.msm1 <- msm(state1 ~ time,
                 subject = hhidpn,
                 data = mydata,
                 qmatrix = Q,
                 control = msm_control,
                 covariates = ~lonely3, gen.inits = TRUE)
lone.msm1

# Model 2: sociodemographic-adjusted
lone.msm2 <- msm(state1 ~ time,
                 subject = hhidpn,
                 data = mydata,
                 qmatrix = Q,
                 control = msm_control,
                 covariates = ~lonely3 +
                   age + male + ethnic + edu + hwealth, gen.inits = TRUE)
lone.msm2

# Model 3: fully adjusted (sociodemographic + health)
lone.msm3 <- msm(state1 ~ time,
                 subject = hhidpn,
                 data = mydata,
                 qmatrix = Q,
                 control = msm_control,
                 covariates = ~lonely3 +
                   age + male + ethnic + edu + hwealth + cond + dep,
                 gen.inits = TRUE)
lone.msm3


# --- Social isolation ---------------------------------------------------------
# Model 1: unadjusted
soc3.msm1 <- msm(state1 ~ time,
                 subject = hhidpn,
                 data = mydata,
                 qmatrix = Q,
                 control = msm_control,
                 covariates = ~iso3, gen.inits = TRUE)
soc3.msm1

# Model 2: sociodemographic-adjusted
soc3.msm2 <- msm(state1 ~ time,
                 subject = hhidpn,
                 data = mydata,
                 qmatrix = Q,
                 control = msm_control,
                 covariates = ~iso3 +
                   age + male + ethnic + edu + hwealth, gen.inits = TRUE)
soc3.msm2

# Model 3: fully adjusted
soc3.msm3 <- msm(state1 ~ time,
                 subject = hhidpn,
                 data = mydata,
                 qmatrix = Q,
                 control = msm_control,
                 covariates = ~iso3 +
                   age + male + ethnic + edu + hwealth + cond + dep,
                 gen.inits = TRUE)
soc3.msm3


################################################################################
# PART 2: OTC MODELS (outcome = state2)
################################################################################

statetable.msm(state2, hhidpn, data = mydata)

# --- Unconditional model (no covariates) -------------------------------------
msm0_otc <- msm(state2 ~ time,
                subject = hhidpn,
                data = mydata,
                qmatrix = Q,
                control = msm_control,
                gen.inits = TRUE)
msm0_otc

# --- Loneliness --------------------------------------------------------------
# Model 1: unadjusted
lone.msm1_otc <- msm(state2 ~ time,
                     subject = hhidpn,
                     data = mydata,
                     qmatrix = Q,
                     control = msm_control,
                     covariates = ~lonely3, gen.inits = TRUE)
lone.msm1_otc

# Model 2: sociodemographic-adjusted
lone.msm2_otc <- msm(state2 ~ time,
                     subject = hhidpn,
                     data = mydata,
                     qmatrix = Q,
                     control = msm_control,
                     covariates = ~lonely3 +
                       age + male + ethnic + edu + hwealth, gen.inits = TRUE)
lone.msm2_otc

# Model 3: fully adjusted
lone.msm3_otc <- msm(state2 ~ time,
                     subject = hhidpn,
                     data = mydata,
                     qmatrix = Q,
                     control = msm_control,
                     covariates = ~lonely3 +
                       age + male + ethnic + edu + hwealth + cond + dep,
                     gen.inits = TRUE)
lone.msm3_otc


# --- Social isolation----------------------------------------------------------
# Model 1: unadjusted
soc3.msm1_otc <- msm(state2 ~ time,
                     subject = hhidpn,
                     data = mydata,
                     qmatrix = Q,
                     control = msm_control,
                     covariates = ~iso3, gen.inits = TRUE)
soc3.msm1_otc

# Model 2: sociodemographic-adjusted
soc3.msm2_otc <- msm(state2 ~ time,
                     subject = hhidpn,
                     data = mydata,
                     qmatrix = Q,
                     control = msm_control,
                     covariates = ~iso3 +
                       age + male + ethnic + edu + hwealth, gen.inits = TRUE)
soc3.msm2_otc

# Model 3: fully adjusted
soc3.msm3_otc <- msm(state2 ~ time,
                     subject = hhidpn,
                     data = mydata,
                     qmatrix = Q,
                     control = msm_control,
                     covariates = ~iso3 +
                       age + male + ethnic + edu + hwealth + cond + dep,
                     gen.inits = TRUE)
soc3.msm3_otc


################################################################################
# PART 3: COEFFICIENT PLOTS
################################################################################

# ---- Opioid coefficient plot (Figure 2) -------------------------------------
hr_data <- read_csv('HRS_R_Data/opioid_model_results_updated.csv')

hr_plot_data <- hr_data %>%
  mutate(
    CovariateGroup = case_when(
      Covariate == "lonely3" ~ "Loneliness",
      Covariate == "iso3"    ~ "Social Isolation",
      TRUE ~ "Other"
    )
  ) %>%
  mutate(
    Model = factor(Model, levels = c(
      "lone.msm3", "lone.msm2", "lone.msm1",
      "soc3.msm3", "soc3.msm2", "soc3.msm1"
    )),
    CovariateGroup = factor(CovariateGroup,
                            levels = c("Loneliness", "Social Isolation")),
    
    # Numeric prefixes to control transition ordering in the facets
    Transition = case_when(
      Transition == "No Opioid Use -> Opioid Use" ~ "1. No Opioid Use -> Opioid Use",
      Transition == "Opioid Use -> No Opioid Use" ~ "2. Opioid Use -> No Opioid Use",
      Transition == "Opioid Use -> Death"         ~ "3. Opioid Use -> Death",
      Transition == "No Opioid Use -> Death"       ~ "4. No Opioid Use -> Death",
      TRUE ~ Transition
    ),
    Transition = factor(Transition, levels = c(
      "1. No Opioid Use -> Opioid Use",
      "2. Opioid Use -> No Opioid Use",
      "3. Opioid Use -> Death",
      "4. No Opioid Use -> Death"
    )),
    
    # Model names for the plot
    Model = case_when(
      Model == "lone.msm3" ~ "Fully Adjusted Model",
      Model == "lone.msm2" ~ "Sociodemographic-\nAdjusted Model",
      Model == "lone.msm1" ~ "Unadjusted Model",
      Model == "soc3.msm3" ~ "Fully Adjusted Model",
      Model == "soc3.msm2" ~ "Sociodemographic-\nAdjusted Model",
      Model == "soc3.msm1" ~ "Unadjusted Model",
      TRUE ~ as.character(Model)
    ),
    Model = factor(Model, levels = c("Fully Adjusted Model",
                                     "Sociodemographic-\nAdjusted Model",
                                     "Unadjusted Model"))
  ) %>%
  mutate(
    Significant = ifelse(Lower > 1 | Upper < 1, TRUE, FALSE)
  )

# Replace arrow notation for display
hr_plot_data$Transition <- gsub("->", "\u2192", hr_plot_data$Transition)

ggplot(hr_plot_data, aes(x = HR, y = Model, colour = Model)) +
  geom_point(size = 5) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0.2, size = 1.2) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  facet_grid(CovariateGroup ~ Transition, scales = "free_y", switch = "y",
             labeller = labeller(
               Transition = function(x) gsub("^[0-9]+\\. ", "", x))) +
  labs(x = "Hazard Ratio and 95% CI", y = NULL) +
  theme_minimal(base_size = 14) +
  theme(
    strip.placement = "outside",
    strip.text.x = element_text(size = 14, face = "bold"),
    strip.text.x.top = element_text(margin = margin(b = 10)),
    strip.text.y.left = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 14),
    panel.spacing = unit(2, "lines"),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    axis.title.x = element_text(size = 15, vjust = -1)
  )

#ggsave(filename = "Coeffplot_msm_opioid.png",
#       plot = last_plot(),
#      path = "output",
#       width = 180, height = 130, units = "mm",
#       dpi = 600, scale = 2.2, bg = "white")

# ---- OTC coefficient plot (Figure 3) ----------------------------------------
hr_data_oc <- read_csv('HRS_R_Data/otc_model_results_updated.csv')

hr_plot_data_oc <- hr_data_oc %>%
  mutate(
    CovariateGroup = case_when(
      Covariate == "lonely3" ~ "Loneliness",
      Covariate == "iso3"    ~ "Social Isolation",
      TRUE ~ "Other"
    )
  ) %>%
  mutate(
    Model = factor(Model, levels = c(
      "lone.msm3_otc", "lone.msm2_otc", "lone.msm1_otc",
      "soc3.msm3_otc", "soc3.msm2_otc", "soc3.msm1_otc"
    )),
    CovariateGroup = factor(CovariateGroup,
                            levels = c("Loneliness", "Social Isolation")),
    
    Transition = case_when(
      Transition == "No OTC Use -> OTC Use" ~ "1. No OTC Use -> OTC Use",
      Transition == "OTC Use -> No OTC Use" ~ "2. OTC Use -> No OTC Use",
      Transition == "OTC Use -> Death"      ~ "3. OTC Use -> Death",
      Transition == "No OTC Use -> Death"   ~ "4. No OTC Use -> Death",
      TRUE ~ Transition
    ),
    Transition = factor(Transition, levels = c(
      "1. No OTC Use -> OTC Use",
      "2. OTC Use -> No OTC Use",
      "3. OTC Use -> Death",
      "4. No OTC Use -> Death"
    )),
    
    Model = case_when(
      Model == "lone.msm3_otc" ~ "Fully Adjusted Model",
      Model == "lone.msm2_otc" ~ "Sociodemographic-\nAdjusted Model",
      Model == "lone.msm1_otc" ~ "Unadjusted Model",
      Model == "soc3.msm3_otc" ~ "Fully Adjusted Model",
      Model == "soc3.msm2_otc" ~ "Sociodemographic-\nAdjusted Model",
      Model == "soc3.msm1_otc" ~ "Unadjusted Model",
      TRUE ~ as.character(Model)
    ),
    Model = factor(Model, levels = c("Fully Adjusted Model",
                                     "Sociodemographic-\nAdjusted Model",
                                     "Unadjusted Model"))
  )

# Replace arrow notation for display
hr_plot_data_oc$Transition <- gsub("->", "\u2192", hr_plot_data_oc$Transition)

ggplot(hr_plot_data_oc, aes(x = HR, y = Model, colour = Model)) +
  geom_point(size = 5) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0.2, size = 1.2) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  facet_grid(CovariateGroup ~ Transition, scales = "free_y", switch = "y",
             labeller = labeller(
               Transition = function(x) gsub("^[0-9]+\\. ", "", x))) +
  labs(x = "Hazard Ratio and 95% CI", y = NULL) +
  theme_minimal(base_size = 14) +
  theme(
    strip.placement = "outside",
    strip.text.x = element_text(size = 14, face = "bold"),
    strip.text.y.left = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 14),
    panel.spacing = unit(2, "lines"),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    axis.title.x = element_text(size = 15, vjust = -1)
  )

#ggsave(filename = "Coeffplot_msm_otc.png",
#       plot = last_plot(),
#       path = "output",
#       width = 180, height = 130, units = "mm",
#       dpi = 600, scale = 2.2, bg = "white")

################################################################################
# End of file
################################################################################