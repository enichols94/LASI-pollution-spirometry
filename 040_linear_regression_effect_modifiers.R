###############################################################################
# Purpose: LASI Pollution-Spirometry paper linear regression (Main Analysis)
# R version: 4.4.0
###############################################################################

# Options
rm(list = ls())
cat("\014")

# File paths
lasi_dir <- "PATH/TO/H_LASI/"
paper_dir <- "PATH/TO/LASI Pollution Spirometry Paper/"
basic_plots_dir <- paste0(paper_dir, "Figures/Basic Plots/")
tables_dir <- paste0(paper_dir, "Tables/")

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
library(ggh4x)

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

create_linearformula <- function(outcome, pred, modifier, covs = NULL, modf = NULL) {
  if (!is.null(modf)) {
    string <- paste0(outcome, " ~ ", pred, "*", modifier)
  } else {
    string <- paste0(outcome, " ~ ", pred, "+", modifier)
  }
  if (!is.null(covs)) string <- paste0(string, " + ", paste(covs, collapse = " + "))
  as.formula(string)
}

## Exposures
characteristics <- c("no2_10yr_iqr", "pm25_10yr_iqr")

## Modifiers
modifiers <- c("rural", "gender", "pucca", "agecat", "smkstat")

## Covariates for each modifier-specific model
rural_covs <- c(
  "educat", "pucca", "gender", "caste",
  "agey", "agey2", "heightm", "heightm2", "hh1state",
  "cperc3", "bmicat_indian", "smkstat"
)
gender_covs <- c(
  "educat", "pucca", "rural", "caste",
  "agey", "agey2", "heightm", "heightm2", "hh1state",
  "cperc3", "bmicat_indian", "smkstat"
)
pucca_covs <- c(
  "educat", "rural", "caste", "gender",
  "agey", "agey2", "heightm", "heightm2", "hh1state",
  "cperc3", "bmicat_indian", "smkstat"
)
agecat_covs <- c(
  "educat", "gender", "caste", "rural", "pucca",
  "agey", "agey2", "heightm", "heightm2", "hh1state",
  "cperc3", "bmicat_indian", "smkstat"
)
smkstat_covs <- c(
  "educat", "pucca", "gender", "caste",
  "agey", "agey2", "heightm", "heightm2", "hh1state",
  "cperc3", "bmicat_indian", "rural"
)

param_dt <- data.table(expand.grid(characteristic = characteristics, modifier = modifiers))

# Estimate interaction p-values and stratum-specific coefficients
get_coefficients <- function(row) {
  char <- param_dt[, as.character(characteristic)][row]
  modifier <- param_dt[, as.character(modifier)][row]
  covs <- get(paste0(modifier, "_covs"))

  # Get levels of modifier
  mod_levels <- levels(as.factor(dt$variables[[modifier]]))

  ## -----------------------------
  ## (1) Interaction model for p-value
  ## -----------------------------
  if (pois) {
    model_int <- svyglm(
      create_linearformula(outcome, char, modifier, covs, modf = TRUE),
      design = dt,
      family = poisson(link = "log")
    )

    model_main <- svyglm(
      create_linearformula(outcome, char, modifier, covs, modf = NULL),
      design = dt,
      family = poisson(link = "log")
    )
  } else {
    model_int <- svyglm(
      create_linearformula(outcome, char, modifier, covs, modf = TRUE),
      design = dt
    )

    model_main <- svyglm(
      create_linearformula(outcome, char, modifier, covs, modf = NULL),
      design = dt
    )
  }

  comparison <- anova(model_main, model_int)
  p_int <- comparison$p

  ## -----------------------------
  ## (2) Stratified models
  ## -----------------------------
  results_list <- lapply(mod_levels, function(lvl) {
    # Subset survey design
    dt_sub <- subset(dt, dt$variables[[modifier]] == lvl)

    # Run model without interaction
    if (pois) {
      model <- svyglm(
        as.formula(
          paste0(outcome, " ~ ", char, " + ", paste(covs, collapse = " + "))
        ),
        design = dt_sub,
        family = poisson(link = "log")
      )
    } else {
      model <- svyglm(
        as.formula(
          paste0(outcome, " ~ ", char, " + ", paste(covs, collapse = " + "))
        ),
        design = dt_sub
      )
    }

    params <- model_parameters(model, ci_method = "wald")

    # Extract coefficient for characteristic
    coef_row <- params[params$Parameter == char, ]

    data.table(
      characteristic = char,
      modify = modifier,
      category = lvl,
      mean = coef_row$Coefficient,
      lower = coef_row$CI_low,
      upper = coef_row$CI_high,
      anova_p = p_int
    )
  })

  return(rbindlist(results_list))
}


pois <- FALSE
outcome <- "fev1_ml"
linear_coefficients_1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))

outcome <- "fvc_ml"
linear_coefficients_2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))

outcome <- "fev1fvc"
linear_coefficients_3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))

pois <- TRUE
outcome <- "lungdisease"
linear_coefficients_4 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))

pois <- FALSE


################################################################################
# Combine tables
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

# Manual modifier labels match the row order returned by expand.grid and outcome stacking
coefs$mods <- as.factor(rep(c(
  "rural", "urban", "rural", "urban", "female", "male", "female", "male",
  "perm", "temp", "perm", "temp", "1", "2", "3", "4", "1", "2", "3", "4",
  "former", "never", "current", "former", "never", "current"
), 4))
coefs$mods <- factor(coefs$mods, levels = unique(coefs$mods))

# Flag confidence intervals that cross the null value
coefs$linetype <- as.factor(ifelse(coefs$lower < 0 &
  coefs$upper > 0, 1, 0))
levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Airflow Obstruction")
# Add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))

################################################################################
# Create graphs
################################################################################

coefs_1 <- coefs[coefs$mods %in% c("rural", "urban")]
coefs_2 <- coefs[coefs$mods %in% c("female", "male")]
coefs_3 <- coefs[coefs$mods %in% c("perm", "temp")]
coefs_4 <- coefs[coefs$mods %in% c("1", "2", "3", "4")]
coefs_5 <- coefs[coefs$mods %in% c("former", "never", "current")]

# Create plotting function to create all plots at once
base_plot <- function(df, outcome_name, ylab, color_vals, color_labs) {
  ggplot(df |> dplyr::filter(outcome == outcome_name), aes(y = mean, x = characteristic, color = mods)) +
    geom_point(position = position_dodge(width = .5)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
      position = position_dodge(width = .5)
    ) +
    guides(linetype = "none") +
    labs(x = "", y = ylab) +
    scale_color_manual(values = color_vals, labels = color_labs) +
    scale_x_discrete(
      breaks = c("pm25_10yr_iqr", "no2_10yr_iqr"),
      labels = c(expression("PM"[2.5]), expression("NO"[2]))
    ) +
    theme_bw() +
    theme(legend.title = element_blank()) +
    facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y")
}

##### Make FEV1 plot
make_plot1 <- function(df, color_vals, color_labs) {
  base_plot(df, "FEV[1]", "Difference (mL)", color_vals, color_labs) +
    ggh4x::facetted_pos_scales(y = list(
      outcome == "FEV[1]" ~ scale_y_continuous(limits = c(NA, NA))
    )) + theme(legend.position = "none")
}

##### Make FVC plot
make_plot2 <- function(df, color_vals, color_labs) {
  base_plot(df, "FVC", "Difference (mL)", color_vals, color_labs) +
    ggh4x::facetted_pos_scales(y = list(
      outcome == "FVC" ~ scale_y_continuous(limits = c(NA, NA))
    )) + theme(legend.position = "none")
}

##### Make FEV1/FVC plot
make_plot3 <- function(df, color_vals, color_labs) {
  base_plot(df, "FEV[1]/FVC", "Difference\n(Percentage Points)", color_vals, color_labs) +
    ggh4x::facetted_pos_scales(y = list(
      outcome == "FEV[1]/FVC" ~ scale_y_continuous(limits = c(NA, NA))
    )) + theme(legend.position = "none")
}

# Make lung disease plot
make_plot4 <- function(df, color_vals, color_labs, breaks2, breaks3, limits_vec) {
  base_plot(df, "Airflow~Obstruction", "Relative Risk", color_vals, color_labs) +
    facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y") +
    ggh4x::facetted_pos_scales(y = list(
      outcome == "Airflow~Obstruction" ~
        scale_y_continuous(
          limits = limits_vec,
          breaks = breaks3,
          labels = breaks2
        )
    )) +
    theme(
      legend.position = "right", # 🔑 put legend on right
      legend.title = element_blank(),
      legend.text = element_text()
    )
}

# Parallel lists keep colors, labels, and axis limits aligned with the modifier-specific data
coef_list <- list(coefs_1, coefs_2, coefs_3, coefs_4, coefs_5)

color_values_list <- list(
  c("#9999ff", "#0000b2"), # coefs_1
  c("#60a3d9", "#FF7F50"), # coefs_2
  c("#b20000", "#ff4c4c"), # coefs_3
  c("#99cc99", "#4ca64c", "#006600", "#003300"), # coefs_4
  c("darkgreen", "orange", "red") # coefs_5
)

color_labels_list <- list(
  c("Rural", "Urban"),
  c("Male", "Female"),
  c("Permanent Housing", "Temporary Housing"),
  c("45-54", "55-64", "65-74", "75+"),
  c("Never Smoked", "Former Smoker", "Current Smoker")
)

limits_list <- list(
  c(log(.65), log(1.6)), # coefs_1
  c(log(.9), log(2)), # coefs_2
  c(log(.9), log(1.6)), # coefs_3
  c(log(.8), log(2.6)), # coefs_4
  c(log(.7), log(2)) # coefs_5
)


breaks2_list <- list(
  c(.75, 1, 1.25, 1.5),
  c(1, 1.2, 1.5, 1.9),
  c(1, 1.2, 1.4, 1.6),
  c(.9, 1.2, 1.7, 2.5),
  c(.7, 1, 1.4, 1.9)
)


plots1 <- lapply(1:5, function(i) {
  make_plot1(coef_list[[i]], color_values_list[[i]], color_labels_list[[i]])
})

plots2 <- lapply(1:5, function(i) {
  make_plot2(coef_list[[i]], color_values_list[[i]], color_labels_list[[i]])
})

plots3 <- lapply(1:5, function(i) {
  make_plot3(coef_list[[i]], color_values_list[[i]], color_labels_list[[i]])
})

plots4 <- lapply(1:5, function(i) {
  b2 <- breaks2_list[[i]]
  b3 <- log(b2)
  make_plot4(coef_list[[i]], color_values_list[[i]], color_labels_list[[i]],
    breaks2 = b2, breaks3 = b3, limits_list[[i]]
  )
})

# Preserve the existing p*_# object names used in the patchwork assembly below
for (i in 1:5) {
  assign(paste0("p", i, "_1"), plots1[[i]])
  assign(paste0("p", i, "_2"), plots2[[i]])
  assign(paste0("p", i, "_3"), plots3[[i]])
  assign(paste0("p", i, "_4"), plots4[[i]])
}


p1 <- p1_1 + p1_2 + p1_3 + p1_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A")

p2 <- p2_1 + p2_2 + p2_3 + p2_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A")

p3 <- p3_1 + p3_2 + p3_3 + p3_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A")

p4 <- p4_1 + p4_2 + p4_3 + p4_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A")

p5 <- p5_1 + p5_2 + p5_3 + p5_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A")


# Tag only the first panel in each modifier block
tags <- c("A.", "", "", "", "B.", "", "", "", "C.", "", "", "", "D.", "", "", "", "E.", "", "", "")

pdf(file = paste0(basic_plots_dir, "effect_mods_main_effect_3-2026.pdf"), width = 10, height = 9)
fullplot <- p1 / plot_spacer() / p2 / plot_spacer() / p3 / plot_spacer() /
  p4 / plot_spacer() / p5 / plot_spacer() + plot_annotation(tag_levels = list(tags)) +
  plot_layout(heights = unit(c(2.5, -.9, 2.5, -.9, 2.5, -.9, 2.5, -.9, 2.5, -1.1), c("cm")))

fullplot
dev.off()

################################################################################
## Tables for statistical significance
#################################################################################

# Chi-squared tables
# Row indices select interaction p-values for each modifier, pollutant, and outcome
modifers <- c("Gender", "Smoking Status", "Age", "Rurality", "Housing")
fev1_n <- linear_coefficients_1[c(5, 21, 13, 1, 9), 7]
fvc_n <- linear_coefficients_2[c(5, 21, 13, 1, 9), 7]
fev1fvc_n <- linear_coefficients_3[c(5, 21, 13, 1, 9), 7]
lungd_n <- linear_coefficients_4[c(5, 21, 13, 1, 9), 7]
no2_chi <- data.frame(modifers, fev1_n, fvc_n, fev1fvc_n, lungd_n)

modifers <- c("Gender", "Smoking Status", "Age", "Rurality", "Housing")
fev1_p <- linear_coefficients_1[c(7, 24, 17, 3, 11), 7]
fvc_p <- linear_coefficients_2[c(7, 24, 17, 3, 11), 7]
fev1fvc_p <- linear_coefficients_3[c(7, 24, 17, 3, 11), 7]
lungd_p <- linear_coefficients_4[c(7, 24, 17, 3, 11), 7]
pm25_chi <- data.frame(modifers, fev1_p, fvc_p, fev1fvc_p, lungd_p)

chitable <- rbind(pm25_chi, no2_chi)
write.csv(chitable, paste0(tables_dir, "Eff_mod_Table_3-2026.csv"))
