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
library(haven)
library(lubridate)
library(readr)
library(DescTools)

# Save current date
date <- gsub("-", "_", Sys.Date())


###############################################################################
# Load data
###############################################################################
# Load Harmonized LASI data
# Use Harmonized LASI with corrected individual interview dates. The reviewer
# source notes date errors in version A.3; confirm input release before analysis.
h_lasi <- as.data.table(read_dta(input_files$harmonized_lasi,
                                 col_select = c("prim_key", "hhid", "inw1", "r1iwy", "r1iwm",
                                                "r1agey", "ragender", "raeduc_l", "hh1rural",
                                                "hh1state", "r1caste", "r1smokev", "r1smoken",
                                                "hh1cperc", "r1mheight", "r1mbmi", "hh1pucca")))

# Load LASI household data
lasi_hh <- as.data.table(read_dta(input_files$lasi_household,
                                  col_select = c("hhid", "he014")))

# Load LASI moving data
lasi_bm <- as.data.table(read_dta(input_files$lasi_background,
                                  col_select = c("prim_key", "dm016")))

# Load LASI exposome data
exposome <- read_dta(input_files$exposure_summaries)


# Load LASI exposome data
spatial <- fread(input_files$spatial_basis,
                  colClasses = c("prim_key"="character"))


# Load LASI spirometry data
spiro <- read_rds(input_files$spirometry)


###############################################################################
# Prepare Harmonized LASI data for exposome data
###############################################################################

###############################################################################
# Keep exposome vars we need
###############################################################################
exposome$pm25_1yr <- exposome$pm25_monthly_1yr
exposome$pm25_5yr <- exposome$pm25_monthly_5yr
exposome$pm25_10yr <- exposome$pm25_monthly_10yr
exposome$no2_1yr <- exposome$no2_1000m_1yr
exposome$no2_5yr <- exposome$no2_1000m_5yr
exposome$no2_10yr <- exposome$no2_1000m_10yr
exposome$o3_1yr <- exposome$ozone_1yr
exposome$o3_5yr <- exposome$ozone_5yr
exposome$o3_10yr <- exposome$ozone_10yr

exposome <- as.data.table(exposome[,c("prim_key", "pm25_1yr", "pm25_5yr", "pm25_10yr",
              "no2_1yr", "no2_5yr", "no2_10yr", "o3_1yr", "o3_5yr", "o3_10yr")])


# keep spatial basis variables
cols1 <- grep("spatialbasis", names(spatial), value = TRUE)
cols1 <- c("prim_key", cols1)
spatbasis <- spatial[, ..cols1]
###############################################################################
# Prepare spirometry data
###############################################################################
# Copy spirometry data
spiro_dt <- copy(spiro)

# Keep variables of interest
spiro_dt <-  spiro_dt[, c("prim_key", "combined_weight", "fev1fvc", "fev1", "fvc", "lungdisease")]

###############################################################################
# Merge Harmonized and raw data
###############################################################################
# Merge Harmonized LASI with household data
dt <- lasi_hh[h_lasi, on = "hhid"]

# Merge exposome data
dt <- exposome[dt, on = "prim_key"]

# Merge spirometry data
dt <- spiro_dt[dt, on = "prim_key"]

# Merge spatial data
dt <- spatbasis[dt, on = "prim_key"]

# Merge moving data
dt <- lasi_bm[dt, on = "prim_key"]

###############################################################################
# Create analysis variables
###############################################################################
# Create age, age squared (agey2), categorical age 
dt[, agey := r1agey]
dt[, agey2 := r1agey^2]
dt[, agecat := as.factor(fcase(r1agey > 44 & r1agey < 55, "45-54",
                               r1agey > 54 & r1agey < 65, "55-64",
                               r1agey > 64 & r1agey < 75, "65-74",
                               r1agey > 74, "75+"))]

# Create gender
dt[, gender := as.factor(fcase(ragender == 1, "male",
                               ragender == 2, "female"))]

# Create education category 
dt[, educat := as.factor(fcase(raeduc_l == 0, "none",
                               raeduc_l %in% c(1,2), "less than secondary",
                               raeduc_l %in% c(3,4,5,6,7,8,9), "secondary or higher"))]

# Create urbanicity
dt[, rural := as.factor(fcase(hh1rural == 0, "urban",
                              hh1rural == 1, "rural"))]

# Create caste
dt[, caste := as.factor(fcase(r1caste == 1, "sch caste",
                              r1caste == 2, "sch tribe",
                              r1caste == 3, "other backward caste",
                              r1caste == 4, "no or other caste"))]

# Create smoking status
dt[, smkstat := as.factor(fcase(r1smokev == 0, "never",
                                r1smokev == 1 & r1smoken == 0, "former",
                                r1smoken == 1 & r1smoken == 1, "smoker"))]

# Create height, height squared (height2)
dt[, heightm := r1mheight]
dt[, heightm2 := r1mheight^2]

# Create BMI category (Indian) 
dt[, bmicat_indian := as.factor(fcase(r1mbmi < 18, "underweight",
                                      r1mbmi >= 18 & r1mbmi < 23, "normal",
                                      r1mbmi >= 23 & r1mbmi < 25, "overweight",
                                      r1mbmi >= 25, "obese"))]

# Create BMI category (WHO) 
dt[, bmicat_who := as.factor(fcase(r1mbmi < 18.5, "underweight",
                                   r1mbmi >= 18.5 & r1mbmi < 25, "normal",
                                   r1mbmi >= 25 & r1mbmi < 30, "overweight",
                                   r1mbmi >= 30, "obese"))]

# Create housing material
dt[, pucca := as.factor(fcase(hh1pucca == 0, "temporary material or combi temp/perm",
                              hh1pucca == 1, "permanent material"))]

# Create main source of cooking fuel
#   Clean fuel - liquified petroleum gas (LPG), biogas, electric
#   Unclean fuel - kerosene, charcoal/lignite/coal, crop residue, wood/shrub, dung cake
dt[, cookfuel := as.factor(fcase(he014 %in% c(3,5,6,7,8), "unclean",
                                 he014 %in% c(1,2,4), "clean"))]


# add year and season
# Indian Meteorological Department (IMD) cllassifcation of seasons
# Winter	December – February
# Summer / Pre-monsoon	March – May
# Monsoon / Rainy	June – September
# Post-monsoon / Autumn	October – November
dt[, year := r1iwy]

dt[, season := as.factor(fcase(r1iwm %in% c(12,1,2), "Winter",
                              r1iwm %in% c(3,4,5), "Summer",
                              r1iwm %in% c(6,7,8,9), "Monsoon",
                              r1iwm %in% c(10,11), "Autumn"))]


# keep household for clustering
dt$hhid <- as.character(dt$hhid)


# Factorize variables
dt$hh1state <- as.factor(dt$hh1state)
dt$inw1 <- as.factor(dt$inw1)

# FEV1 and FVC are in liters (L), create milliliters (mL) variables - prior literature often presents regression results in mL
dt[, fev1_ml := fev1*1000]
dt[, fvc_ml := fvc*1000]

# Scale the exposure to an IQR unit increase in the pollutant
#   In the pollution literature, regression results are usually not presented as the difference per 1 unit
#     increase in pollutant, because the impact of a 1 unit increase is often very small
#   It is common to scale results to a 10 unit, IQR, or SD increase
#create dt with only observations with spiro data
dt <- subset(dt, !is.na(combined_weight))
# Reviewer-analysis weighted IQRs; fixed scale constants below match the ZIP.
IQRw(dt$pm25_10yr,weights=dt$combined_weight, na.rm = TRUE) # 36.38359
IQR(dt$pm25_10yr, na.rm = TRUE) # 28.93333 (unweighted IQR for spiro data)
IQRw(dt$no2_10yr,weights=dt$combined_weight, na.rm = TRUE) # 3.457281
IQR(dt$no2_10yr, na.rm = TRUE) # 3.620401 (unweighted IQR for spiro data)
IQRw(dt$o3_10yr,weights=dt$combined_weight, na.rm = TRUE) # 9.312941
IQR(dt$o3_10yr, na.rm = TRUE) # 11.23233 (unweighted IQR for spiro data)


dt[, pm25_10yr_iqr := pm25_10yr/36.38359]
dt[, no2_10yr_iqr := no2_10yr/3.457281]
dt[, o3_10yr_iqr := o3_10yr/9.312941]


# Remove variables
dt <- dt[, !c("r1iwy", "r1agey", "ragender", "raeduc_l", "hh1rural", "r1caste",
              "r1smokev", "r1smoken", "r1mheight", "r1mbmi", "hh1pucca", "he014")]


# Subset to nonmissing data
dt_nonmiss <- na.omit(dt, cols = c("pm25_10yr", "no2_10yr", "o3_10yr",
                                   "fev1", "fvc", "fev1fvc", "lungdisease", "combined_weight",
                                   "agey", "gender", "educat", "rural", "caste", "smkstat",
                                   "heightm", "bmicat_indian", "pucca", "hh1state", "hh1cperc", "year", "season"))


# Create household per capita consumption tertile from nonmissing in all variables
dt_nonmiss[, cperc3 := as.factor(cut(hh1cperc, quantile(hh1cperc, probs = 0:3/3, na.rm = TRUE), include.lowest = TRUE))]

# Identify respondents in nonmissing sample
dt_nonmiss[, nonmiss := 1]

# Merge back with full dataset
dt_nonmiss <- dt_nonmiss[, c("prim_key", "cperc3", "nonmiss")]
dt <- dt_nonmiss[dt, on = "prim_key"]

# Remove variables
dt <- dt[, !c("hh1cperc")]

# Subset data to nonmissing weight
dt <- subset(dt, !is.na(combined_weight))


#Create Climate Zone
## The six climate zones of India are based on average annual and monthly temperatures, annual precipitation and seasonal variation in precipitation using the Koppen-Geiger Climate Classification System (Geiger, 1954)
climatezone_dt <- data.table(hh1state = c(8, # Rajasthan
                                          18,10,4,22,20,23,14,17,15,13,3,16,5,9, # Assam, Bihar, Chandigarh, Chhatisgarh, Jharkhand, Madhya Pradesh, Manipur, Meghalaya, Mizoram, Nagaland, Punjab, Tripura, Uttarakhand, Uttar Pradesh
                                          12,2,1,11, # Arunachal, Himachal Pradesh, Jammu and Kashmir, Sikkim
                                          25,24,6,7, # Daman and Diu, Gujarat, Haryana, Delhi
                                          35,30,32,31, # Andaman and Nicobar Islands, Goa, Kerala, Lakshadweep
                                          28,26,29,27,21,34,33,36,19), # Andhra Pradesh, Dadra and Nagar Haveli, Karnataka, Maharashtra, Odisha, Puducherry, Tamil Nadu, Telangana, West Bengal
                             climate_zone = c("Arid",
                                              rep("Humid subtropical", 14),
                                              rep("Montane", 4),
                                              rep("Semi-arid",4),
                                              rep("Tropical wet", 4),
                                              rep("Tropical wet+dry",9)))

climatezone_dt$hh1state <- as.factor(climatezone_dt$hh1state)
climatezone_dt$climate_zone <- as.factor(climatezone_dt$climate_zone)
dt <- merge(climatezone_dt,dt, by="hh1state")

setcolorder(dt, c("prim_key", "hhid", setdiff(names(dt), c("prim_key", "hhid"))))

# Intermediate dataset: run 011_data_prep_add_pm25_1_month.R next.
save(dt, file=output_files$prepared_without_monthly_pm25)
