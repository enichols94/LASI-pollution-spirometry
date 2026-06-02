###############################################################################
# Purpose: LASI Pollution-Spirometry paper main analysis
# R version: 4.4.0
###############################################################################

# Options
rm(list = ls())
cat("\014")

# File paths
lasi_dir <- "PATH/TO/H_LASI/"
paper_dir <- "PATH/TO/LASI Pollution Spirometry Paper/"
basic_plots_dir <- paste0(paper_dir, "Figures/Basic Plots/")

# Load libraries
library(cowplot) # Combine plots
library(data.table) # Data management
library(ggplot2) # Plot
library(gtsummary) # Quick descriptive statistics
library(haven) # Load in Stata data
library(lubridate) # Work with dates
library(parameters) # Model parameters
library(readr) # Load in RDS data
library(srvyr) # Survey data analyses
library(survey) # Survey data analyses
library(DescTools) # Find weighted IQR
library(writexl) # Write Excel files
library(doBy)
library(geepack)
library(patchwork)
library(srvyr) # Survey data analyses
library(survey) # Survey data analyses
library(ggh4x) # create plots with different axis levels
library(splines) # ns() for splines
library(effects)
library(rspiro)
library(tidyverse)

# Save current date
date <- gsub("-", "_", Sys.Date())

## Load data
load(paste0(paper_dir, "Data/spiro_pollution_with_weights.rda"))

weight_design <- svydesign(ids = ~1, data = dt, weight = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt <- weight_design

################################################################################
### Function to create pctpred GLIgl
################################################################################
# Create variable using unweighted object
dat <- dt$variables

# Age cannot be greater than 95, so this leads to some missing values

# Use pctpred_GLIgl function to get percent predicted spirometry values
dat$FEV1_pct <- pctpred_GLIgl(
  FEV1 = dat$fev1,
  age = dat$agey,
  height = dat$heightm,
  gender = dat$gender
)

dat$FVC_pct <- pctpred_GLIgl(
  FVC = dat$fvc,
  age = dat$agey,
  height = dat$heightm,
  gender = dat$gender
)

dat$FEV1FVC_pct <- pctpred_GLIgl(
  FEV1FVC = (dat$fev1fvc / 100),
  age = dat$agey,
  height = dat$heightm,
  gender = dat$gender
)

# Get lung disease using LLN
dat$FEV1FVC_LLN <- LLN_GLIgl(
  age = dat$agey,
  height = dat$heightm,
  gender = dat$gender,
  param = "fev1fvc"
)

dat$lungdisease_pct <- ifelse((dat$fev1fvc / 100) < dat$FEV1FVC_LLN, 1, 0)
dt$variables <- dat

################################################################################
### Function to create linear regression models
################################################################################
# Base model
create_linearformula <- function(outcome, pred, covs) {
  string <- paste0(outcome, " ~ ", pred)
  string <- paste0(string, " + ", paste(covs, collapse = " + "))
  as.formula(string)
}

## Exposures
characteristics <- c("no2_10yr_iqr", "pm25_10yr_iqr")

## Covariates
covs <- c(
  "educat", "rural", "pucca", "gender", "caste",
  "agey", "agey2", "heightm", "heightm2", "hh1state",
  "cperc3", "bmicat_indian", "smkstat"
)

covsl <- c("agey", "agey2", "gender", "heightm", "heightm2", "rural", "hh1state")

param_dt <- data.table(expand.grid(characteristic = characteristics))

get_coefficients <- function(row) {
  char <- param_dt[, as.character(characteristic)][row]

  if (pois == T) {
    model <- svyglm(create_linearformula(outcome, char, covs), design = dt, family = "poisson"(link = "log"))
    modell <- svyglm(create_linearformula(outcome, char, covsl), design = dt, family = "poisson"(link = "log"))
  } else {
    model <- svyglm(create_linearformula(outcome, char, covs), design = dt)
    modell <- svyglm(create_linearformula(outcome, char, covsl), design = dt)
  }
  print(summary(model))
  params <- model_parameters(model, ci_method = "wald")
  paramsl <- model_parameters(modell, ci_method = "wald")
  coefficients <- data.table(
    characteristic = char, type = "Full",
    mean = params[2, 2], lower = params[2, 5], upper = params[2, 6]
  )
  coefficientsl <- data.table(
    characteristic = char, type = "Limited",
    mean = paramsl[2, 2], lower = paramsl[2, 5], upper = paramsl[2, 6]
  )

  all_coefs <- rbind(coefficientsl, coefficients)

  return(all_coefs)
}


pois <- F
outcome <- "FEV1_pct"
linear_coefficients_1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "FVC_pct"
linear_coefficients_2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "FEV1FVC_pct"
linear_coefficients_3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- T
outcome <- "lungdisease_pct"
linear_coefficients_4 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- F

################################################################################
## Simple Model
################################################################################

tab1 <- linear_coefficients_1
tab2 <- linear_coefficients_2
tab3 <- linear_coefficients_3
tab4 <- linear_coefficients_4

tab1$outcome <- "fev1"
tab2$outcome <- "fvc"
tab3$outcome <- "fev1fvc"
tab4$outcome <- "lungdisease"

# Stack outcome-specific coefficient tables and set factor order for plotting
coefs <- rbind(tab1, tab2, tab3, tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels = unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels = rev(unique(coefs$characteristic)))

levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Airflow Obstruction")
# Add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))

# Drop limited
coefs <- coefs %>% filter(type != "Limited")

# Relative-risk tick marks are stored on the natural scale and logged for plotting
breaks2 <- c(1, 1.1, 1.2, 1.3, 1.5)
breaks3 <- log(breaks2)

################################################################################
## Plotting
################################################################################

# Fixed row slices select the two pollutant coefficients for each outcome
p1_1 <- ggplot(coefs[1:2, ], aes(y = mean, x = characteristic, color = characteristic)) +
  geom_point(position = position_dodge(width = .5), show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
    position = position_dodge(width = .5),
    show.legend = FALSE
  ) +
  guides(linetype = "none") +
  labs(x = "", y = "Difference (% points)") +
  scale_color_manual(labels = c(expression("PM"[2.5]), expression("NO"[2])), values = c("#b20000", "#0000b2")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_1 <- p1_1 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FEV[1]" ~ scale_y_continuous(limits = c(NA, NA))
  ))

p1_2 <- ggplot(coefs[3:4, ], aes(y = mean, x = characteristic, color = characteristic)) +
  geom_point(position = position_dodge(width = .5), show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
    position = position_dodge(width = .5),
    show.legend = FALSE
  ) +
  guides(linetype = "none") +
  labs(x = "", y = "Difference (% points)") +
  scale_color_manual(labels = c(expression("PM"[2.5]), expression("NO"[2])), values = c("#b20000", "#0000b2")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_2 <- p1_2 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FVC" ~ scale_y_continuous(limits = c(NA, NA))
  ))

p1_3 <- ggplot(coefs[5:6, ], aes(y = mean, x = characteristic, color = characteristic)) +
  geom_point(position = position_dodge(width = .5), show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
    position = position_dodge(width = .5),
    show.legend = FALSE
  ) +
  guides(linetype = "none") +
  labs(x = "", y = "Difference (Percentage Points)") +
  scale_color_manual(labels = c(expression("PM"[2.5]), expression("NO"[2])), values = c("#b20000", "#0000b2")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_3 <- p1_3 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FEV[1]/FVC" ~ scale_y_continuous(limits = c(NA, NA))
  ))

p1_4 <- ggplot(coefs[7:8, ], aes(y = mean, x = characteristic, color = characteristic)) +
  geom_point(position = position_dodge(width = .5)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1), position = position_dodge(width = .5)) +
  guides(linetype = "none") +
  labs(x = "", y = "Relative Risk") +
  scale_color_manual(labels = c(expression("PM"[2.5]), expression("NO"[2])), values = c("#b20000", "#0000b2")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_4 <- p1_4 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "Airflow~Obstruction" ~ scale_y_continuous(limits = c(log(.95), log(1.6)), breaks = breaks3, labels = breaks2)
  ))


# Export the combined four-panel percent-predicted figure
pdf(file = paste0(basic_plots_dir, "Main_Analysis_pctpred.pdf"), width = 12, height = 4)
p1_1 + p1_2 + p1_3 + p1_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A", tag_suffix = ".")
dev.off()
