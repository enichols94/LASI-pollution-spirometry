###############################################################################
# Purpose: LASI Pollution-Spirometry paper
# Original analysis by: Hunter Green and Michael Markot
###############################################################################

# Options
rm(list = ls())
cat("\014")

# Shared generic paths and output directories.
source("config.R")

# Load packages used by this script.
library(data.table)

# Save current date
date <- gsub("-", "_", Sys.Date())


###############################################################################
# Load data
###############################################################################
load(output_files$prepared_without_monthly_pm25)

# Preserve original monthly column names, including the decimal point.
pm25monthly <- fread(
  input_files$monthly_pm25,
  colClasses = c(ID = "character"), check.names = FALSE
)
stopifnot(!anyNA(pm25monthly$ID), !anyDuplicated(pm25monthly$ID))
pm_cols <- grep("^PM2\\.5_[0-9]{6}$", names(pm25monthly), value = TRUE)
if (!length(pm_cols)) stop("No PM2.5_YYYYMM columns found in monthly exposure input.")

# Select the previous calendar month, including rollover for January interviews.
lag_year <- fifelse(dt$r1iwm == 1, dt$year - 1, dt$year)
lag_month <- fifelse(dt$r1iwm == 1, 12, dt$r1iwm - 1)
target_col <- sprintf("PM2.5_%d%02d", lag_year, lag_month)

# Match without an inner merge: absent linkage must not change other analyses.
row_idx <- match(as.character(dt$prim_key), pm25monthly$ID)
col_idx <- match(target_col, pm_cols)
pm_mat <- as.matrix(pm25monthly[, ..pm_cols])
dt[, PM2.5_lag1 := NA_real_]
available <- which(!is.na(row_idx) & !is.na(col_idx))
dt[available, PM2.5_lag1 := as.numeric(pm_mat[cbind(row_idx[available], col_idx[available])])]
message("Previous-month PM2.5 unavailable for ", sum(is.na(dt$PM2.5_lag1)), " participants.")

# Month is no longer needed after lagged exposure linkage.
dt[, r1iwm := NULL]
save(dt, file = output_files$prepared_data)
