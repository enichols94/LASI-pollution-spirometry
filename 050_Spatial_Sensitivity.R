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
sensitivity_plots_dir <- paste0(paper_dir, "Figures/Sensitivity Plots/")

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

# Save current date
date <- gsub("-", "_", Sys.Date())

## Load data
load(paste0(paper_dir, "Data/spiro_pollution_with_weights.rda"))

weight_design <- svydesign(ids = ~1, data = dt, weight = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt <- weight_design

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
  "educat", "rural", "pucca", "gender", "caste", "agecat",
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

  all_coefs <- rbind(coefficients, coefficientsl)

  return(all_coefs)
}

pois <- F
outcome <- "fev1_ml"
linear_coefficients_1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fvc_ml"
linear_coefficients_2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fev1fvc"
linear_coefficients_3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- T
outcome <- "lungdisease"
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

coefs <- rbind(tab1, tab2, tab3, tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels = unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels = rev(unique(coefs$characteristic)))

levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Lung Disease")
# Add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))
coefs$type <- factor(coefs$type, levels = c("Limited", "Full"))

# Drop limited
coefs <- coefs %>% filter(type != "Limited")

# Label model specification
coefs$region <- "State (Main Model)"
coefs_state <- coefs

breaks2 <- c(1, 1.25, 1.5)
breaks3 <- log(breaks2)

################################################################################
## Spatial sensitivity
################################################################################

# Each sensitivity specification replaces state fixed effects with alternate spatial controls
# Climate region
covs <- c(
  "educat", "rural", "pucca", "gender", "caste", "agecat",
  "agey", "agey2", "heightm", "heightm2", "climate_zone",
  "cperc3", "bmicat_indian", "smkstat"
)
covsl <- c("agey", "agey2", "gender", "heightm", "heightm2", "rural", "climate_zone")

pois <- F
outcome <- "fev1_ml"
linear_coefficients_1.1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fvc_ml"
linear_coefficients_2.1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fev1fvc"
linear_coefficients_3.1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- T
outcome <- "lungdisease"
linear_coefficients_4.1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- F

# Spatial spline 10
covs <- c(
  "educat", "rural", "pucca", "gender", "caste", "agecat",
  "agey", "agey2", "heightm", "heightm2", "spatialbasis1of10",
  "spatialbasis2of10", "spatialbasis3of10", "spatialbasis4of10",
  "spatialbasis5of10", "spatialbasis6of10", "spatialbasis7of10",
  "spatialbasis8of10", "spatialbasis9of10", "spatialbasis10of10",
  "cperc3", "bmicat_indian", "smkstat"
)
covsl <- c(
  "agey", "agey2", "gender", "heightm", "heightm2", "rural", "spatialbasis1of10",
  "spatialbasis2of10", "spatialbasis3of10", "spatialbasis4of10",
  "spatialbasis5of10", "spatialbasis6of10", "spatialbasis7of10",
  "spatialbasis8of10", "spatialbasis9of10", "spatialbasis10of10"
)

pois <- F
outcome <- "fev1_ml"
linear_coefficients_1.2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fvc_ml"
linear_coefficients_2.2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fev1fvc"
linear_coefficients_3.2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- T
outcome <- "lungdisease"
linear_coefficients_4.2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- F

# Spatial spline 15
covs <- c(
  "educat", "rural", "pucca", "gender", "caste", "agecat",
  "agey", "agey2", "heightm", "heightm2", "spatialbasis1of15",
  "spatialbasis2of15", "spatialbasis3of15", "spatialbasis4of15",
  "spatialbasis5of15", "spatialbasis6of15", "spatialbasis7of15",
  "spatialbasis8of15", "spatialbasis9of15", "spatialbasis10of15",
  "spatialbasis11of15", "spatialbasis12of15", "spatialbasis13of15",
  "spatialbasis14of15", "spatialbasis15of15",
  "cperc3", "bmicat_indian", "smkstat", "cookfuel"
)

covsl <- c(
  "agey", "agey2", "gender", "heightm", "heightm2", "rural", "spatialbasis1of15",
  "spatialbasis2of15", "spatialbasis3of15", "spatialbasis4of15",
  "spatialbasis5of15", "spatialbasis6of15", "spatialbasis7of15",
  "spatialbasis8of15", "spatialbasis9of15", "spatialbasis10of15",
  "spatialbasis11of15", "spatialbasis12of15", "spatialbasis13of15",
  "spatialbasis14of15", "spatialbasis15of15"
)

pois <- F
outcome <- "fev1_ml"
linear_coefficients_1.3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fvc_ml"
linear_coefficients_2.3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fev1fvc"
linear_coefficients_3.3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- T
outcome <- "lungdisease"
linear_coefficients_4.3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois <- F


################################################################################
## Climate
################################################################################

tab1 <- linear_coefficients_1.1
tab2 <- linear_coefficients_2.1
tab3 <- linear_coefficients_3.1
tab4 <- linear_coefficients_4.1

tab1$outcome <- "fev1"
tab2$outcome <- "fvc"
tab3$outcome <- "fev1fvc"
tab4$outcome <- "lungdisease"

coefs <- rbind(tab1, tab2, tab3, tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels = unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels = rev(unique(coefs$characteristic)))

levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Lung Disease")
# Add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))
coefs$type <- factor(coefs$type, levels = c("Limited", "Full"))


# Drop limited
coefs <- coefs %>% filter(type != "Limited")

# Label model specification
coefs$region <- "Climate Zone"
coefs_climate <- coefs

################################################################################
## Spatial spline 10
################################################################################
tab1 <- linear_coefficients_1.2
tab2 <- linear_coefficients_2.2
tab3 <- linear_coefficients_3.2
tab4 <- linear_coefficients_4.2

tab1$outcome <- "fev1"
tab2$outcome <- "fvc"
tab3$outcome <- "fev1fvc"
tab4$outcome <- "lungdisease"

coefs <- rbind(tab1, tab2, tab3, tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels = unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels = rev(unique(coefs$characteristic)))

levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Lung Disease")
# Add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))
coefs$type <- factor(coefs$type, levels = c("Limited", "Full"))

# Drop limited
coefs <- coefs %>% filter(type != "Limited")

# Label model specification
coefs$region <- "Spatial Spline 10"
coefs_spline10 <- coefs

################################################################################
## Spatial spline 15
################################################################################
tab1 <- linear_coefficients_1.3
tab2 <- linear_coefficients_2.3
tab3 <- linear_coefficients_3.3
tab4 <- linear_coefficients_4.3

tab1$outcome <- "fev1"
tab2$outcome <- "fvc"
tab3$outcome <- "fev1fvc"
tab4$outcome <- "lungdisease"

coefs <- rbind(tab1, tab2, tab3, tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels = unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels = rev(unique(coefs$characteristic)))

levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Lung Disease")
# Add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))
coefs$type <- factor(coefs$type, levels = c("Limited", "Full"))

# Drop limited
coefs <- coefs %>% filter(type != "Limited")

# Label model specification
coefs$region <- "Spatial Spline 15"
coefs_spline15 <- coefs


################################################################################
## Plot results
################################################################################

# Plot combined coefficient estimates
breaks2 <- c(1, 1.25, 1.5)
breaks3 <- log(breaks2)

# Combine all spatial specifications into one table for comparison
coefs <- rbind(coefs_state, coefs_climate, coefs_spline10, coefs_spline15)
coefs <- coefs[order(coefs$outcome), ]
coefs$region <- factor(coefs$region,
  levels = c("State (Main Model)", "Climate Zone", "Spatial Spline 10", "Spatial Spline 15")
)

# Fixed row slices select the two pollutant coefficients for each outcome and spatial specification
p1_1 <- ggplot(coefs[1:8, ], aes(y = mean, x = characteristic, color = region)) +
  geom_point(position = position_dodge(width = .5), show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
    position = position_dodge(width = .5),
    show.legend = FALSE
  ) +
  guides(linetype = "none") +
  labs(x = "", y = "Difference (mL)") +
  scale_color_manual(values = c("#4477AA", "#EE6677", "#22CCAA", "#CCBB44")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_1 <- p1_1 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FEV[1]" ~ scale_y_continuous(limits = c(NA, NA))
  ))

p1_2 <- ggplot(coefs[9:16, ], aes(y = mean, x = characteristic, color = region)) +
  geom_point(position = position_dodge(width = .5), show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
    position = position_dodge(width = .5),
    show.legend = FALSE
  ) +
  guides(linetype = "none") +
  labs(x = "", y = "Difference (mL)") +
  scale_color_manual(values = c("#4477AA", "#EE6677", "#22CCAA", "#CCBB44")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_2 <- p1_2 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FVC" ~ scale_y_continuous(limits = c(NA, NA))
  ))

p1_3 <- ggplot(coefs[17:24, ], aes(y = mean, x = characteristic, color = region)) +
  geom_point(position = position_dodge(width = .5), show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
    position = position_dodge(width = .5),
    show.legend = FALSE
  ) +
  guides(linetype = "none") +
  labs(x = "", y = "Difference (Percentage Points)") +
  scale_color_manual(values = c("#4477AA", "#EE6677", "#22CCAA", "#CCBB44")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_3 <- p1_3 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FEV[1]/FVC" ~ scale_y_continuous(limits = c(NA, NA))
  ))

p1_4 <- ggplot(coefs[25:32, ], aes(y = mean, x = characteristic, color = region)) +
  geom_point(position = position_dodge(width = .5)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = upper, width = .1), position = position_dodge(width = .5)) +
  guides(linetype = "none") +
  labs(x = "", y = "Relative Risk") +
  scale_color_manual(values = c("#4477AA", "#EE6677", "#22CCAA", "#CCBB44")) +
  scale_x_discrete(breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"), labels = c(expression("PM"[2.5]), expression("NO"[2]))) +
  theme_bw() +
  theme(legend.title = element_blank())
p1_4 <- p1_4 + facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "Airflow~Obstruction" ~ scale_y_continuous(limits = c(log(.95), log(1.6)), breaks = breaks3, labels = breaks2)
  ))

# Export the combined spatial sensitivity figure
pdf(file = paste0(sensitivity_plots_dir, "All_Spatial_Plots_3-2026.pdf"), width = 9.5, height = 4)
p1_1 + p1_2 + p1_3 + p1_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A", tag_suffix = ".")
dev.off()
