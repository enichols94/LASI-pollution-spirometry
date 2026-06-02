###############################################################################
# Purpose: LASI Pollution-Spirometry paper linear regression
# R version: 4.4.0
###############################################################################

# Options
rm(list = ls())
cat("\014")

# File paths
lasi_dir <- "PATH/TO/H_LASI/"
paper_dir <- "PATH/TO/LASI Pollution Spirometry Paper/"
spline_plots_dir <- paste0(paper_dir, "Figures/Spline Plots/")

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
# Base model
################################################################################

create_linearformula_base <- function(outcome, pred, covs) {
  p5 <- svyquantile(~ get(pred), design = dt, .05, ci = F)
  p90 <- svyquantile(~ get(pred), design = dt, .90, ci = F)
  string <- paste0(outcome, " ~  ns(", pred, ", df=3, Boundary.knots = c(", p5, ",", p90, "))")
  string <- paste0(string, " + ", paste(covs, collapse = " + "))
  as.formula(string)
}

## Exposures
characteristics_1 <- c("no2_10yr", "pm25_10yr")

## Covariates
covs <- c(
  "educat", "rural", "pucca", "gender", "caste", "agecat",
  "agey", "agey2", "heightm", "heightm2", "hh1state",
  "cperc3", "bmicat_indian", "smkstat"
)

param_dt_1 <- data.table(expand.grid(characteristic = characteristics_1))

get_coefficients_base <- function(row) {
  char <- param_dt_1[, as.character(characteristic)][row]

  if (pois == T) {
    model <- svyglm(create_linearformula_base(outcome, char, covs), design = dt, family = "poisson"(link = "log"))
  } else {
    model <- svyglm(create_linearformula_base(outcome, char, covs), design = dt)
  }
  print(summary(model))
  params <- model_parameters(model, ci_method = "wald")

  predictions <- Effect(char, model, xlevels = 200)
  if (pois == T) {
    predpois <- as.data.table(predictions)
    pred_dt <- data.table(
      characteristic = char, xvalue = predictions$x[, 1],
      mean = predpois$fit, lower = predpois$lower, upper = predpois$upper
    )
  } else {
    pred_dt <- data.table(
      characteristic = char, xvalue = predictions$x[, 1],
      mean = predictions$fit[, 1], lower = predictions$lower[, 1], upper = predictions$upper[, 1]
    )
  }

  return(pred_dt)
}


pois <- F
outcome <- "fev1_ml"
linear_coefficients_b1 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
outcome <- "fvc_ml"
linear_coefficients_b2 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
outcome <- "fev1fvc"
linear_coefficients_b3 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
pois <- T
outcome <- "lungdisease"
linear_coefficients_b4 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
pois <- F

################################################################################
# Combine base tables
################################################################################

tab1 <- linear_coefficients_b1
tab2 <- linear_coefficients_b2
tab3 <- linear_coefficients_b3
tab4 <- linear_coefficients_b4

tab1$outcome <- "fev1"
tab2$outcome <- "fvc"
tab3$outcome <- "fev1fvc"
tab4$outcome <- "lungdisease"

# Stack outcome-specific spline predictions and set factor order for plotting
coefs <- rbind(tab1, tab2, tab3, tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels = unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels = rev(unique(coefs$characteristic)))


levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Airflow~Obstruction")
# Add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))
levels(coefs$characteristic) <- c(expression("PM[2.5]"), expression("NO[2]"))

################################################################################
# Plotting
################################################################################

# Relative-risk tick marks are stored on the natural scale and logged for plotting
breaks2 <- c(1.1, 1.2)
breaks3 <- log(breaks2)

dput(unique(coefs$characteristic))

# PM2.5 main target AQG 5
# PM2.5 interim targets 1:35, 2:25, 3:15, 4:10
# NO2 was converted from micrograms per cubic meter to ppb by dividing by 1.9455
# NO2 main target AQG 5.14
# NO2 interim targets 1:20.56, 2:15.42, 3:10.28
vline_pm_dashed <- data.frame(
  characteristic = c("PM[2.5]", "PM[2.5]", "PM[2.5]", "PM[2.5]"),
  xint = c(35, 25, 15, 10) # lines for PM2.5 column
)

vline_no_dashed <- data.frame(
  characteristic = c("NO[2]", "NO[2]", "NO[2]"),
  xint = c(20.56, 15.42, 10.28) # lines for NO2 column
)


# PM2.5 histogram limits
xlims_pm25 <- c(0, max(dt1$pm25_10yr, na.rm = TRUE))
xbreaks_pm25 <- pretty(xlims_pm25, n = 5)

# NO2 histogram limits (also start at 0)
xlims_no2 <- c(0, max(dt1$no2_10yr, na.rm = TRUE))
xbreaks_no2 <- pretty(xlims_no2, n = 5)

# Manual axis settings keep exposure histograms aligned with the spline panels
xbreaks_list <- list(
  "pm25_10yr" = c(0, 20, 40, 60, 80, 100, 120, 140),
  "no2_10yr"  = c(0, 5, 10, 15, 20, 25, 30)
)

xlims_list <- list(
  "pm25_10yr" = c(0, 140),
  "no2_10yr"  = c(0, 40)
)


# Create custom x-axis and y-axis labels
outcome_labs <- c(
  "FEV[1]" = "'mL'",
  "FVC" = "'mL'",
  "FEV[1]/FVC" = "'Percentage Points'",
  "Airflow~Obstruction" = "'Percent'"
)

char_labs <- c(
  "PM[2.5]" = "mu*g/m^3",
  "NO[2]" = "'ppb'"
)
# Create separate plots
p_pm_fev1 <- ggplot(
  coefs[characteristic == "PM[2.5]" & outcome == "FEV[1]", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(
    x = expression(PM[2.5] ~ "(" * mu * "g/" * m^3 * ")"),
    y = "mL"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_pm_fvc <- ggplot(
  coefs[characteristic == "PM[2.5]" & outcome == "FVC", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(x = paste0("PM[2.5] (", expression(mu * g / m^3), ")"), y = "FVC (mL)") +
  labs(
    x = expression(PM[2.5] ~ "(" * mu * "g/" * m^3 * ")"),
    y = expression("mL")
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_pm_rat <- ggplot(
  coefs[characteristic == "PM[2.5]" & outcome == "FEV[1]/FVC", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(
    x = expression(PM[2.5] ~ "(" * mu * "g/" * m^3 * ")"),
    y = "Percentage Points"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_pm_lung <- ggplot(
  coefs[characteristic == "PM[2.5]" & outcome == "Airflow~Obstruction", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(x = paste0("PM[2.5] (", expression(mu * g / m^3), ")"), y = "Airflow Obstruction (Percent)") +
  labs(
    x = expression(PM[2.5] ~ "(" * mu * "g/" * m^3 * ")"),
    y = "Percent"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_no_fev1 <- ggplot(
  coefs[characteristic == "NO[2]" & outcome == "FEV[1]", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(x = "NO[2] (ppb)", y = "FEV[1] (mL)") +
  labs(
    x = expression(NO[2] ~ "(ppb)"),
    y = "mL"
  ) +
  facet_wrap(
    ~outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_no_fvc <- ggplot(
  coefs[characteristic == "NO[2]" & outcome == "FVC", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(x = "NO[2] (ppb)", y = "FVC (mL)") +
  labs(
    x = expression(NO[2] ~ "(ppb)"),
    y = "mL"
  ) +
  facet_wrap(
    ~outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_no_rat <- ggplot(
  coefs[characteristic == "NO[2]" & outcome == "FEV[1]/FVC", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(x = "NO[2] (ppb)", y = "FEV[1]/FVC (Percentage Points)") +
  labs(
    x = expression(NO[2] ~ "(ppb)"),
    y = "Percentage Points"
  ) +
  facet_wrap(
    ~outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_no_lung <- ggplot(
  coefs[characteristic == "NO[2]" & outcome == "Airflow~Obstruction", ],
  aes(y = mean, x = xvalue, color = "red")
) +
  geom_line(size = 1, alpha = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, color = NA) +
  labs(x = "NO[2] (ppb)", y = "Airflow Obstruction (Percent)") +
  labs(
    x = expression(NO[2] ~ "(ppb)"),
    y = "Percent"
  ) +
  facet_wrap(
    ~outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")


# Append exposure histograms under the four outcome-specific spline panels
col_no <- plot_grid(
  p_no_fev1,
  p_no_fvc,
  p_no_rat,
  p_no_lung,
  p1.2,
  ncol = 1,
  rel_heights = c(1, 1, 1, 1, 1),
  align = "v",
  axis = "lr"
)


col_pm <- plot_grid(
  p_pm_fev1,
  p_pm_fvc,
  p_pm_rat,
  p_pm_lung,
  p1.1,
  ncol = 1,
  rel_heights = c(1, 1, 1, 1, 1),
  align = "v",
  axis = "lr"
)


final_plot <- plot_grid(
  col_pm,
  col_no,
  ncol = 2,
  rel_widths = c(1, 1)
)

# Add one shared x-axis label under the pollutant columns
gg_axis <- cowplot::get_plot_component(ggplot() +
  labs(x = "Pollution Estimate"), "xlab-b")


final <- plot_grid(
  final_plot,
  gg_axis,
  ncol = 1,
  rel_heights = c(1, 0.05)
)

pdf(file = paste0(spline_plots_dir, "base_plots_density_3-2026.pdf"), width = 8, height = 9)

final
dev.off()
