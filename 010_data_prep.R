###############################################################################
# Purpose: LASI Pollution-Spirometry paper
###############################################################################

# Options
rm(list = ls())
cat("\014")

# File paths
lasi_dir <- "PATH/TO/H_LASI/"
paper_dir <- "PATH/TO/LASI Pollution Spirometry Paper/"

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
library(dplyr)

# Save current date
date <- gsub("-", "_", Sys.Date())


###############################################################################
# Load data
###############################################################################
# Load Harmonized LASI data
h_lasi <- as.data.table(read_dta(paste0(lasi_dir, "Derived/H_LASI.dta"),
  col_select = c(
    "prim_key", "hhid", "inw1", "r1iwy", "r1iwm",
    "r1agey", "ragender", "raeduc_l", "hh1rural",
    "hh1state", "r1caste", "r1smokev", "r1smoken",
    "hh1cperc", "r1mheight", "r1mbmi", "hh1pucca"
  )
))

# Load LASI household data
lasi_hh <- as.data.table(read_dta(paste0(lasi_dir, "ToUpload/Raw/Data/LASI_w1b_Stata/lasi_w1b_hh.dta"),
  col_select = c("hhid", "he014")
))

# Load LASI exposome data
exposome <- fread(paste0(lasi_dir, "Raw/Pollution/Environmental_Data/Data/Processed/Linkage/lasi_exposome_combine.csv"),
  colClasses = c("prim_key" = "character")
)

# Load LASI spirometry data
spiro <- read_rds((paste0(paper_dir, "Data/processed_data_withweights.rds")))


###############################################################################
# Prepare Harmonized LASI data for exposome data
###############################################################################
# Copy Harmonized LASI data
h_lasi_dt <- copy(h_lasi)

# Keep prim_key and date of interview
h_lasi_dt <- h_lasi_dt[, c("prim_key", "r1iwy", "r1iwm")]


###############################################################################
# Prepare exposome data, averages of monthly PM2.5
###############################################################################
# Copy exposome data
pm25_exposome_dt <- copy(exposome)

# Merge Harmonized LASI and exposome data
pm25_exposome_dt <- h_lasi_dt[pm25_exposome_dt, on = "prim_key"]

# Make month and year of interview from date
pm25_exposome_dt[, w1date := make_date(r1iwy, r1iwm)]

# Keep pollution variables of interest
#   Identify monthly Van Donkelaar PM2.5 variables
cols <- grep("pm25_vd_\\d{4}_\\d{2}", names(exposome), value = TRUE)

# Keep spatial basis variables
cols1 <- grep("spatialbasis", names(exposome), value = TRUE)
cols1 <- c("prim_key", cols1)
spatbasis <- pm25_exposome_dt[, ..cols1]

#   Add identifier and date variables needed for exposure construction
cols <- c("prim_key", "w1date", cols)
pm25_exposome_dt <- pm25_exposome_dt[, ..cols]

# Rename variables, so wide to long conversion will work correctly
setnames(pm25_exposome_dt, gsub("pm25_vd_", "pm25_", names(pm25_exposome_dt)))

# Convert from wide to long
pm25_exposome_dt <- melt(pm25_exposome_dt, id.vars = c("prim_key", "w1date"), measure.vars = measure(value.name, year, month, sep = "_"))

# Create exposome date
pm25_exposome_dt[, exposomedate := make_date(year, month)]

# Order data by prim_key and date
pm25_exposome_dt <- pm25_exposome_dt[order(prim_key, exposomedate), ]

# Create exposures - mean of PM2.5 in 1, 5, 10 years before month of interview (not including month of interview), by prim_key
#   For example, if the respondent was interviewed in June 2018:
#     1 year variable would include the mean exposure from June 2017 - May 2018
#     5 year variable would include the mean exposure from June 2013 - May 2018
#     10 year variable would include the mean exposure from June 2008 - May 2018
pm25_exposome_dt[, pm25_1yr := data.table:::shift(frollapply(pm25, 12, mean), 1), by = prim_key]
pm25_exposome_dt[, pm25_5yr := data.table:::shift(frollapply(pm25, 60, mean), 1), by = prim_key]
pm25_exposome_dt[, pm25_10yr := data.table:::shift(frollapply(pm25, 120, mean), 1), by = prim_key]

# Keep observations where w1date equals exposomedate
pm25_exposome_dt <- pm25_exposome_dt[w1date == exposomedate, ]

# Remove variables
pm25_exposome_dt <- pm25_exposome_dt[, !c("w1date", "year", "month", "pm25", "exposomedate")]


###############################################################################
# Prepare exposome data, averages of yearly NO2
###############################################################################
# Copy exposome data
no2_exposome_dt <- copy(exposome)

# Merge Harmonized LASI and exposome data
no2_exposome_dt <- h_lasi_dt[no2_exposome_dt, on = "prim_key"]

# Make year of interview from date
no2_exposome_dt[, w1date := make_date(r1iwy)]

# Keep pollution variables of interest (date of interview, annual NO2)
no2_exposome_dt <- no2_exposome_dt[, c(
  "prim_key", "w1date",
  "no2_2005_i", "no2_2006_i", "no2_2007_i", "no2_2008_i",
  "no2_2009_i", "no2_2010_i", "no2_2011_i", "no2_2012_i",
  "no2_2013_i", "no2_2014_i", "no2_2015_i", "no2_2016_i",
  "no2_2017_i", "no2_2018_i", "no2_2019_i", "no2_2020_i"
)]

# Create empty pollution variable for 2021, so people interviewed in 2021 will have a value once exposures are created later
no2_exposome_dt[, no2_2021_i := NA]

# Rename variables, so wide to long conversion will work correctly
setnames(no2_exposome_dt, gsub("_i", "", names(no2_exposome_dt)))
setnames(no2_exposome_dt, gsub("prim_key", "primkey", names(no2_exposome_dt)))

# Convert from wide to long
no2_exposome_dt <- melt(no2_exposome_dt, id.vars = c("primkey", "w1date"), measure.vars = measure(value.name, year, sep = "_"))

# Rename prim_key
setnames(no2_exposome_dt, gsub("primkey", "prim_key", names(no2_exposome_dt)))

# Create exposome date
no2_exposome_dt[, exposomedate := make_date(year)]

# Order data by prim_key and date
no2_exposome_dt <- no2_exposome_dt[order(prim_key, exposomedate), ]

# Create exposures - mean of NO2 in 1, 5, 10 years before year of interview (not including year of interview), by prim_key
#   For example, if the respondent was interviewed in 2018:
#     1 year variable would include the exposure in 2017
#     5 year variable would include the mean exposure from 2013-2017
#     10 year variable would include the mean exposure from 2008-2017
no2_exposome_dt[, no2_1yr := data.table:::shift(frollapply(no2, 1, mean), 1), by = prim_key]
no2_exposome_dt[, no2_5yr := data.table:::shift(frollapply(no2, 5, mean), 1), by = prim_key]
no2_exposome_dt[, no2_10yr := data.table:::shift(frollapply(no2, 10, mean), 1), by = prim_key]

# Keep observations where w1date equals exposomedate
no2_exposome_dt <- no2_exposome_dt[w1date == exposomedate, ]

# Remove variables
no2_exposome_dt <- no2_exposome_dt[, !c("w1date", "year", "no2", "exposomedate")]


###############################################################################
# Prepare spirometry data
###############################################################################
# Copy spirometry data
spiro_dt <- copy(spiro)

# Keep variables of interest
spiro_dt <- spiro_dt[, c("prim_key", "combined_weight", "fev1fvc", "fev1", "fvc", "lungdisease")]


###############################################################################
# Merge Harmonized and raw data
###############################################################################
# Merge Harmonized LASI with household data
dt <- lasi_hh[h_lasi, on = "hhid"]

# Merge PM2.5 exposome data
dt <- pm25_exposome_dt[dt, on = "prim_key"]

# Merge NO2 exposome data
dt <- no2_exposome_dt[dt, on = "prim_key"]

# Merge spirometry data
dt <- spiro_dt[dt, on = "prim_key"]

# Merge spatial data
dt <- spatbasis[dt, on = "prim_key"]


###############################################################################
# Create analysis variables
###############################################################################
# Create age, age squared (agey2), categorical age - categories from prior spirometry paper
dt[, agey := r1agey]
dt[, agey2 := r1agey^2]
dt[, agecat := as.factor(fcase(
  r1agey > 44 & r1agey < 55, "45-54",
  r1agey > 54 & r1agey < 65, "55-64",
  r1agey > 64 & r1agey < 75, "65-74",
  r1agey > 74, "75+"
))]

# Create gender
dt[, gender := as.factor(fcase(
  ragender == 1, "male",
  ragender == 2, "female"
))]

# Create education category - categories from prior spirometry paper
dt[, educat := as.factor(fcase(
  raeduc_l == 0, "none",
  raeduc_l %in% c(1, 2), "less than secondary",
  raeduc_l %in% c(3, 4, 5, 6, 7, 8, 9), "secondary or higher"
))]

# Create urbanicity
dt[, rural := as.factor(fcase(
  hh1rural == 0, "urban",
  hh1rural == 1, "rural"
))]

# Create caste
dt[, caste := as.factor(fcase(
  r1caste == 1, "sch caste",
  r1caste == 2, "sch tribe",
  r1caste == 3, "other backward caste",
  r1caste == 4, "no or other caste"
))]

# Create smoking status - categories from prior spirometry paper
dt[, smkstat := as.factor(fcase(
  r1smokev == 0, "never",
  r1smokev == 1 & r1smoken == 0, "former",
  r1smoken == 1 & r1smoken == 1, "smoker"
))]

# Create height, height squared (height2)
dt[, heightm := r1mheight]
dt[, heightm2 := r1mheight^2]

# Create BMI category (Indian) - categories from prior spirometry paper
dt[, bmicat_indian := as.factor(fcase(
  r1mbmi < 18, "underweight",
  r1mbmi >= 18 & r1mbmi < 23, "normal",
  r1mbmi >= 23 & r1mbmi < 25, "overweight",
  r1mbmi >= 25, "obese"
))]

# Create BMI category (WHO) - categories from prior spirometry paper
dt[, bmicat_who := as.factor(fcase(
  r1mbmi < 18.5, "underweight",
  r1mbmi >= 18.5 & r1mbmi < 25, "normal",
  r1mbmi >= 25 & r1mbmi < 30, "overweight",
  r1mbmi >= 30, "obese"
))]

# Create housing material
dt[, pucca := as.factor(fcase(
  hh1pucca == 0, "temporary material or combi temp/perm",
  hh1pucca == 1, "permanent material"
))]


# Factorize variables
dt$hh1state <- as.factor(dt$hh1state)
dt$inw1 <- as.factor(dt$inw1)

# FEV1 and FVC are in liters (L), create milliliters (mL) variables - prior literature often presents regression results in mL
dt[, fev1_ml := fev1 * 1000]
dt[, fvc_ml := fvc * 1000]

# Scale the exposure to an IQR unit increase in the pollutant
#   In the pollution literature, regression results are usually not presented as the difference per 1 unit
#     increase in pollutant, because the impact of a 1 unit increase is often very small
#   It is common to scale results to a 10 unit, IQR, or SD increase

# Limit to observations with spirometry weights before calculating analytic-sample IQRs
dt <- subset(dt, !is.na(combined_weight))
# Calculate weighted and unweighted IQR values
IQRw(dt$pm25_10yr, weights = dt$combined_weight, na.rm = TRUE) # 36.55083
IQR(dt$pm25_10yr, na.rm = TRUE) # 29.03833 (unweighted IQR for spirometry data)
IQRw(dt$no2_10yr, weights = dt$combined_weight, na.rm = TRUE) # 3.8
IQR(dt$no2_10yr, na.rm = TRUE) # 4 (unweighted IQR for spirometry data)

dt[, pm25_10yr_iqr := pm25_10yr / 36.55083]
dt[, no2_10yr_iqr := no2_10yr / 3.8]


# Remove variables
dt <- dt[, !c(
  "hhid", "r1iwy", "r1iwm", "r1agey", "ragender", "raeduc_l", "hh1rural", "r1caste",
  "r1smokev", "r1smoken", "r1mheight", "r1mbmi", "hh1pucca", "he014"
)]


# Subset to nonmissing data
dt_nonmiss <- na.omit(dt, cols = c(
  "pm25_10yr", "no2_10yr",
  "fev1", "fvc", "fev1fvc", "lungdisease", "combined_weight",
  "agey", "gender", "educat", "rural", "caste", "smkstat",
  "heightm", "bmicat_indian", "pucca", "hh1state", "hh1cperc"
))


# Create household per capita consumption tertile from nonmissing in all variables
dt_nonmiss[, cperc3 := as.factor(cut(hh1cperc, quantile(hh1cperc, probs = 0:3 / 3, na.rm = TRUE), include.lowest = TRUE))]

# Identify respondents in nonmissing sample
dt_nonmiss[, nonmiss := 1]

# Merge back with full dataset
dt_nonmiss <- dt_nonmiss[, c("prim_key", "cperc3", "nonmiss")]
dt <- dt_nonmiss[dt, on = "prim_key"]

# Remove variables
dt <- dt[, !c("hh1cperc")]

# Subset data to nonmissing weight
dt <- subset(dt, !is.na(combined_weight))


# Create Climate Zone
## The six climate zones of India are based on average annual and monthly temperatures, annual precipitation and seasonal variation in precipitation using the Koppen-Geiger Climate Classification System (Geiger, 1954)
climatezone_dt <- data.table(
  hh1state = c(
    8, # Rajasthan
    18, 10, 4, 22, 20, 23, 14, 17, 15, 13, 3, 16, 5, 9, # Assam, Bihar, Chandigarh, Chhatisgarh, Jharkhand, Madhya Pradesh, Manipur, Meghalaya, Mizoram, Nagaland, Punjab, Tripura, Uttarakhand, Uttar Pradesh
    12, 2, 1, 11, # Arunachal, Himachal Pradesh, Jammu and Kashmir, Sikkim
    25, 24, 6, 7, # Daman and Diu, Gujarat, Haryana, Delhi
    35, 30, 32, 31, # Andaman and Nicobar Islands, Goa, Kerala, Lakshadweep
    28, 26, 29, 27, 21, 34, 33, 36, 19
  ), # Andhra Pradesh, Dadra and Nagar Haveli, Karnataka, Maharashtra, Odisha, Puducherry, Tamil Nadu, Telangana, West Bengal
  climate_zone = c(
    "Arid",
    rep("Humid subtropical", 14),
    rep("Montane", 4),
    rep("Semi-arid", 4),
    rep("Tropical wet", 4),
    rep("Tropical wet+dry", 9)
  )
)

climatezone_dt$hh1state <- as.factor(climatezone_dt$hh1state)
climatezone_dt$climate_zone <- as.factor(climatezone_dt$climate_zone)

# Add the state-level climate zone lookup used in spatial sensitivity models
dt <- merge(climatezone_dt, dt, by = "hh1state")


# Save the prepared analysis dataset used by downstream scripts
save(dt, file = paste0(paper_dir, "Data/spiro_pollution_with_weights.rda"))
