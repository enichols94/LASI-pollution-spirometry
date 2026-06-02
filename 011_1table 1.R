###############################################################################
# Purpose: LASI Pollution-Spirometry paper
###############################################################################

# Options
rm(list = ls())
cat("\014")

# File paths
lasi_dir <- "PATH/TO/H_LASI/"
paper_dir <- "PATH/TO/LASI Pollution Spirometry Paper/"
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

# Save current date
date <- gsub("-", "_", Sys.Date())

# Load prepared analysis data from the data-preparation script
load(paste0(paper_dir, "Data/spiro_pollution_with_weights.rda"))

# Build the survey design and keep the complete-case analytic sample
weight_design <- svydesign(ids = ~1, data = dt, weight = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt <- weight_design

################################################################################
# Stratify by median pollutant
med_pm25 <- median(dt$variables$pm25_10yr, na.rm = T)
med_no2 <- median(dt$variables$no2_10yr, na.rm = T)


# Add pollutant median groups and publication labels used in Table 1
dt <- update(
  dt,
  pm25_group = as.factor(ifelse(pm25_10yr < med_pm25, "PM2.5 < 41.46", "PM2.5 ≥ 41.46")),
  no2_group = as.factor(ifelse(no2_10yr < med_no2, "NO2 < 5.0", "NO2 ≥ 5.0")),
  rural = factor(rural, labels = c("Rural", "Urban")),
  caste = factor(caste, labels = c("No/Other", "OBC", "SC", "ST"))
)


# Variables to summarize in the descriptive table
vars <- c(
  "agey", "agecat", "gender", "educat", "rural", "caste", "pucca",
  "heightm", "cperc3", "bmicat_indian", "smkstat", "fev1_ml", "fvc_ml",
  "fev1fvc", "lungdisease"
)


dt_sub <- subset(dt, nonmiss == 1)


# Overall descriptive table for the analytic sample
t_overall <- tbl_svysummary(
  dt_sub,
  include = all_of(vars),
  statistic = list(
    all_continuous() ~ "{mean} ({p25}, {p75})",
    all_categorical() ~ "{p}% ({N_unweighted})"
  ),
  missing = "no"
)


# Pollutant-stratified descriptive tables
t_var1 <- tbl_svysummary(subset(dt, nonmiss == 1),
  by = pm25_group,
  include = all_of(vars),
  statistic = all_categorical() ~ "{p}% ({n_unweighted})",
  all_continuous() ~ "{mean} ({p25} - {p75})"
) |>
  add_overall()

t_var2 <- tbl_svysummary(subset(dt, nonmiss == 1),
  by = no2_group,
  include = all_of(vars),
  statistic = all_categorical() ~ "{p}% ({n_unweighted})",
  all_continuous() ~ "{mean} ({p25} - {p75})"
) |>
  add_overall()


# Combine PM2.5- and NO2-stratified summaries into one export table
final_table <- tbl_merge(
  tbls = list(t_var1, t_var2),
  tab_spanner = c("Var1", "Var2")
)

tab1 <- gtsummary::as_tibble(final_table)

summary(dt$variables$pm25_group)
summary(dt$variables$no2_group)


# Save tables as Excel
write_xlsx(tab1, paste0(tables_dir, "weighted_descriptive_stats_4-8.xlsx"))
