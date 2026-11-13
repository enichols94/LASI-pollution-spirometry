###############################################################################
# Purpose: LASI Pollution-Spirometry paper
# Original analysis by: Michael Markot
###############################################################################
# Options
rm(list = ls())
cat("\014")

# Shared generic paths and output directories.
source("config.R")

# Load packages used by this script.
library(data.table)
library(survey)
library(gtsummary)
library(writexl)

# Save current date
date <- gsub("-", "_", Sys.Date())


load(output_files$prepared_data)


weight_design <- svydesign(ids = ~hhid, data = dt, weights = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt<- weight_design

################################################################################
# stratified by median pollutant
med_pm25 <- median(dt$variables$pm25_10yr, na.rm = T)
med_no2 <- median(dt$variables$no2_10yr, na.rm = T)
med_o3 <- median(dt$variables$o3_10yr, na.rm = T)


# Display actual unweighted complete-case medians instead of fixed labels.
median_group <- function(values, cutoff, label) {
  factor(ifelse(values < cutoff,
                paste0(label, " < ", sprintf("%.2f", cutoff)),
                paste0(label, " >= ", sprintf("%.2f", cutoff))))
}
dt <- update(
  dt,
  pm25_group = median_group(pm25_10yr, med_pm25, "PM2.5"),
  no2_group = median_group(no2_10yr, med_no2, "NO2"),
  o3_group = median_group(o3_10yr, med_o3, "O3"),
  rural = factor(rural, levels = c("rural", "urban"), labels = c("Rural", "Urban")),
  caste = factor(caste, levels = c("no or other caste", "other backward caste", "sch caste", "sch tribe"),
                 labels = c("No/Other", "OBC", "SC", "ST"))
)

vars <- c("agey", "agecat", "gender", "educat", "rural", "caste", "pucca",
          "heightm", "cperc3", "bmicat_indian", "smkstat", "year", "season",
          "fev1_ml", "fvc_ml", "fev1fvc", "lungdisease")


t_var1 <- tbl_svysummary(
  dt,
  by = pm25_group,
  include = all_of(vars),
  statistic = list(
    all_categorical() ~ "{p}% ({n_unweighted})",
    all_continuous() ~ "{mean} ({p25} - {p75})"
  )
) |>
  add_overall() |>
  modify_header(all_stat_cols() ~ "**{level}**, N = {n_unweighted}")

t_var2<- tbl_svysummary(
  dt,
  by = no2_group,
  include = all_of(vars),
  statistic = list(
    all_categorical() ~ "{p}% ({n_unweighted})",
    all_continuous() ~ "{mean} ({p25} - {p75})"
  )
) |>
  modify_header(all_stat_cols() ~ "**{level}**, N = {n_unweighted}")

t_var3<- tbl_svysummary(
  dt,
  by = o3_group,
  include = all_of(vars),
  statistic = list(
    all_categorical() ~ "{p}% ({n_unweighted})",
    all_continuous() ~ "{mean} ({p25} - {p75})"
  )
) |>
  modify_header(all_stat_cols() ~ "**{level}**, N = {n_unweighted}")


final_table <- tbl_merge(
  tbls = list(t_var1, t_var2, t_var3),
  tab_spanner = c("PM2.5", "NO2", "Ozone")
)

tab1 <- gtsummary::as_tibble(final_table)

# The overall column is included once, in the PM2.5 summary.

summary(dt$variables$pm25_group)
summary(dt$variables$no2_group)
summary(dt$variables$o3_group)


# weighted mean and SD of all pollutants
# Weighted mean
svymean(~pm25_10yr, dt, na.rm = TRUE)
svymean(~no2_10yr, dt, na.rm = TRUE)
svymean(~o3_10yr, dt, na.rm = TRUE)
# Weighted SD = sqrt of weighted variance
sqrt(coef(svyvar(~pm25_10yr, dt, na.rm = TRUE)))
sqrt(coef(svyvar(~no2_10yr, dt, na.rm = TRUE)))
sqrt(coef(svyvar(~o3_10yr, dt, na.rm = TRUE)))


# Save the descriptive table with a generic output path.
write_xlsx(tab1, output_files$table1)
