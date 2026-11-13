###############################################################################
# Purpose: LASI Pollution-Spirometry paper main analysis
# Original analysis by: Michael Markot
# R version: 4.4.0
###############################################################################

# Options
rm(list = ls())
cat("\014")

# Shared generic paths and output directories.
source("config.R")

# Load packages used by this script.
library(data.table)
library(survey)
library(parameters)
library(ggplot2)
library(patchwork)
library(ggh4x)
library(mice)
library(mitools)

# Save current date
date <- gsub("-", "_", Sys.Date())

load(output_files$prepared_data)
# Preserve the unmodified dataset for the primary-model comparison.
dt1 <- copy(dt)

################################################################################
### Use MICE to impute missing exposures and covariates but not spirometry.
################################################################################
# need to collapse state 31 into nearby states because of lack of diverse data for this state
# collapsing Lakshadweep into Kerala
dt[, new_state := factor(fifelse(as.character(hh1state) == "31", "32", as.character(hh1state)))]


vars_to_impute <- c("no2_10yr_iqr", "pm25_10yr_iqr", "o3_10yr_iqr", "educat",
                    "rural", "pucca","gender", "caste", "agey", "heightm",
                     "new_state", "cperc3", "bmicat_indian", "smkstat", "year", "season", "cookfuel")  # need to remove heightm2 due to collinearity. recalcualte it later


imputation_dt <- copy(dt)
imputation_dt[, c("pm25_10yr", "no2_10yr", "o3_10yr", "pm25_5yr", "no2_5yr", "o3_5yr",
                  "pm25_1yr", "no2_1yr", "o3_1yr") := NULL]
df <- as.data.frame(imputation_dt)


# Exclude identifiers, spatial bases, derived variables, and sample flags by name.
exclude_vars <- intersect(names(df), c(
  grep("spatialbasis", names(df), value = TRUE),
  "prim_key", "hhid", "PM2.5_lag1", "heightm2", "agey2", "climate_zone",
  "agecat", "fev1fvc", "bmicat_who", "hh1state", "nonmiss"
))

# Quick summary of missingness
sapply(df[vars_to_impute], function(x) sum(is.na(x)))
# Visual/pattern check
md.pattern(df[, vars_to_impute])


# Initialize based on the variable types in df
init <- mice(df, maxit = 0)
meth <- init$method
predM <- init$predictorMatrix

# no imputation for these vars
meth[!(names(df) %in% vars_to_impute)] <- ""

# dont use spatial basis or ID vars as predictors
predM[, exclude_vars] <- 0


# run mice
imp <- mice(df,
            method = meth,
            predictorMatrix = predM,
            m = 5,        # number of imputed datasets
            maxit = 20,   # iterations per imputation
            seed = 12345)   # for reproducibility


# save imputed values
saveRDS(imp, output_files$imputations)


# Save diagnostics for inspection by the analyst.
pdf(output_files$imputation_diagnostics, width = 10, height = 8)
print(plot(imp))
dev.off()

# fix heightm2
long_data <- complete(imp, action = "long", include = TRUE)
# include = TRUE also keeps .imp == 0 (the original data with NAs) — needed for as.mids()

## 2. Recompute heightm2 from the (now complete) heightm, for every row/imputation
setDT(long_data)
long_data[, `:=`(heightm2 = heightm^2, agey2 = agey^2)]

## 3. Convert back into a mids object
imp_fixed <- as.mids(as.data.frame(long_data))

################################################################################

# use pooling to recreate main analysis using imputed data

################################################################################
### Build one svydesign object PER imputation stored in imp_fixed
################################################################################

# Extract all m completed datasets from the mids object as a list
completed_list <- complete(imp_fixed, action = "all")

designs <- lapply(completed_list, function(d) {
  d <- as.data.table(d)
  des <- svydesign(ids = ~hhid, data = d, weights = ~combined_weight)
  des
})


################################################################################
### Function to create linear regression models
################################################################################
#Base model
create_linearformula <- function(outcome,pred, covs){
  string <- paste0(outcome, " ~ ", pred)
  string <- paste0(string, " + ", paste(covs, collapse = " + "))
  as.formula(string)
}


characteristics <- c("no2_10yr_iqr", "pm25_10yr_iqr", "o3_10yr_iqr")


covs <- c("educat", "rural", "pucca","gender", "caste",
          "agey", "agey2", "heightm", "heightm2", "new_state",
          "cperc3", "bmicat_indian", "smkstat", "year", "season")


param_dt <- data.table(expand.grid(characteristic = characteristics))


################################################################################
### Pooled coefficient extraction — fit on each imputation, pool with MIcombine
################################################################################
get_coefficients <- function(row){
  char <- param_dt[, as.character(characteristic)][row]
  form <- create_linearformula(outcome, char, covs)

  models <- lapply(designs, function(des) {
    if (pois == TRUE) {
      svyglm(form, design = des, family = quasipoisson(link = "log"))
    } else {
      svyglm(form, design = des)
    }
  })

  pooled <- MIcombine(models)

  est <- coef(pooled)[2]
  ci  <- confint(pooled)[2, ]

  coefficients <- data.table(characteristic = char, type = "Full",
                             mean = est, lower = ci[1], upper = ci[2])

  all_coefs <- rbind(coefficients)
  return(all_coefs)
}


pois<-F
outcome <- "fev1_ml"
linear_coefficients_1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fvc_ml"
linear_coefficients_2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fev1fvc"
linear_coefficients_3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois<-T
outcome <- "lungdisease"
linear_coefficients_4 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois<-F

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

coefs <- rbind(tab1,tab2,tab3,tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels=unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels=rev(unique(coefs$characteristic)))

levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Airflow Obstruction")
#add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))

################################################################################
## Redo Main Analysis
################################################################################
################################################################################
################################################################################
################################################################################
################################################################################
weight_design <- svydesign(ids = ~hhid, data = dt1, weights = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt<- weight_design


#Base model
create_linearformula <- function(outcome,pred, covs){
  string <- paste0(outcome, " ~ ", pred)
  string <- paste0(string, " + ", paste(covs, collapse = " + "))
  as.formula(string)
}


characteristics <- c("no2_10yr_iqr", "pm25_10yr_iqr", "o3_10yr_iqr")


covs <- c("educat", "rural", "pucca","gender", "caste",
          "agey", "agey2", "heightm", "heightm2", "hh1state",
          "cperc3", "bmicat_indian", "smkstat", "year", "season")


param_dt <- data.table(expand.grid(characteristic = characteristics))

get_coefficients <- function(row){
  char <- param_dt[, as.character(characteristic)][row]

  if(pois==T){
    model <- svyglm(create_linearformula(outcome,char,covs), design = dt, family = "poisson"(link = "log"))
  }
  else{
    model <- svyglm(create_linearformula(outcome,char, covs), design = dt)
  }
  print(summary(model))
  params <- model_parameters(model, ci_method = "wald")
  coefficients <- data.table(characteristic = char, type="Full",
                             mean = params[2,2], lower = params[2,5], upper = params[2,6])

  all_coefs <- rbind(coefficients)

  return(all_coefs)
}


pois<-F
outcome <- "fev1_ml"
linear_coefficients_1 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fvc_ml"
linear_coefficients_2 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
outcome <- "fev1fvc"
linear_coefficients_3 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois<-T
outcome <- "lungdisease"
linear_coefficients_4 <- rbindlist(lapply(1:nrow(param_dt), get_coefficients))
pois<-F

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

coefsm <- rbind(tab1,tab2,tab3,tab4)
coefsm$characteristic <- as.factor(coefsm$characteristic)
coefsm$outcome <- factor(coefsm$outcome, levels=unique(coefsm$outcome))
coefsm$characteristic <- factor(coefsm$characteristic, levels=rev(unique(coefsm$characteristic)))

levels(coefsm$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Airflow Obstruction")
#add subscripts to FEV1
levels(coefsm$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))


# differentiate between mice and original
coefs$type <- "Imputed"
coefsm$type <- "Primary"
coefs <- rbind(coefs, coefsm)

breaks2 <- c(0.8, 1, 1.25, 1.5)
breaks3 <- log(breaks2)

################################################################################
################################################################################

# Set the order of pollutants
poll_order <- c("pm25_10yr_iqr", "no2_10yr_iqr", "o3_10yr_iqr")

coefs$characteristic <- factor(coefs$characteristic, levels = poll_order)
coefs$type <- factor(coefs$type, levels = c("Primary", "Imputed"))

# Shared y-limits across FEV1 and FVC (including 0 so the dashed line always shows)
sub <- coefs[coefs$outcome %in% c("FEV[1]", "FVC"), ]
shared_ylim <- range(c(sub$lower, sub$upper, 0), na.rm = TRUE)


p1_1 <- ggplot(coefs[coefs$outcome=="FEV[1]",], aes(y=mean, x = characteristic, color = characteristic,
                                                    linetype = type, group = interaction(characteristic, type))) +
  geom_point(position = position_dodge(width=.5), show.legend = c(color = FALSE, linetype = FALSE)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin=lower, ymax=upper, width=.1), position = position_dodge(width=.5),
                show.legend = FALSE) +
  scale_linetype_manual(values = c("Primary" = "solid", "Imputed" = "dashed")) +
  guides(linetype = "none") +
  labs(x="", y = "Difference (mL)") +
  scale_color_manual(breaks=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3])), values = c("#b20000", "#0000b2", "#00b200")) +
  scale_x_discrete(limits=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3]))) +
  theme_bw() +
  theme(legend.title=element_blank())
p1_1 <- p1_1 + facet_wrap(~outcome, labeller = label_parsed,nrow = 1, scales="free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FEV[1]" ~ scale_y_continuous(limits = shared_ylim)
  ))

p1_2 <- ggplot(coefs[coefs$outcome=="FVC",], aes(y=mean, x = characteristic, color = characteristic,
                                                 linetype = type, group = interaction(characteristic, type))) +
  geom_point(position = position_dodge(width=.5), show.legend = c(color = FALSE, linetype = FALSE)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin=lower, ymax=upper, width=.1), position = position_dodge(width=.5),
                show.legend = FALSE) +
  scale_linetype_manual(values = c("Primary" = "solid", "Imputed" = "dashed")) +
  guides(linetype = "none") +
  labs(x="", y = "Difference (mL)") +
  scale_color_manual(breaks=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3])), values = c("#b20000", "#0000b2", "#00b200")) +
  scale_x_discrete(limits=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3]))) +
  theme_bw() +
  theme(legend.title=element_blank())
p1_2 <- p1_2 + facet_wrap(~outcome, labeller = label_parsed,nrow = 1, scales="free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FVC" ~ scale_y_continuous(limits = shared_ylim)
  ))

p1_3 <- ggplot(coefs[coefs$outcome=="FEV[1]/FVC",], aes(y=mean, x = characteristic, color = characteristic,
                                                        linetype = type, group = interaction(characteristic, type))) +
  geom_point(position = position_dodge(width=.5), show.legend = c(color = FALSE, linetype = FALSE)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin=lower, ymax=upper, width=.1), position = position_dodge(width=.5),
                show.legend = FALSE) +
  scale_linetype_manual(values = c("Primary" = "solid", "Imputed" = "dashed")) +
  guides(linetype = "none") +
  labs(x="", y = "Difference (Percentage Points)") +
  scale_color_manual(breaks=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3])), values = c("#b20000", "#0000b2", "#00b200")) +
  scale_x_discrete(limits=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3]))) +
  theme_bw() +
  theme(legend.title=element_blank())
p1_3 <- p1_3 + facet_wrap(~outcome, labeller = label_parsed,nrow = 1, scales="free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "FEV[1]/FVC" ~ scale_y_continuous(limits = c(NA, NA))
  ))

p1_4 <- ggplot(coefs[coefs$outcome=="Airflow~Obstruction",], aes(y=mean, x = characteristic, color = characteristic,
                                                                 linetype = type, group = interaction(characteristic, type))) +
  geom_point(position = position_dodge(width=.5), show.legend = c(color = TRUE, linetype = TRUE)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin=lower, ymax=upper, width=.1), position = position_dodge(width=.5)) +
  scale_linetype_manual(values = c("Primary" = "solid", "Imputed" = "dashed")) +
  #guides(linetype = "none") +
  labs(x="", y = "Relative Risk") +
  scale_color_manual(breaks=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3])), values = c("#b20000", "#0000b2", "#00b200")) +
  scale_x_discrete(limits=poll_order, labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3]))) +
  theme_bw() +
  theme(legend.title=element_blank())
p1_4 <- p1_4 + facet_wrap(~outcome, labeller = label_parsed,nrow = 1, scales="free_y") +
  ggh4x::facetted_pos_scales(y = list(
    outcome == "Airflow~Obstruction" ~ scale_y_continuous(limits = c(log(.75),log(1.6)), breaks = breaks3, labels = breaks2)
  ))


pdf(file =output_files$imputation_sensitivity, width = 12, height = 4)
p1_1 + p1_2 + p1_3 + p1_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A",tag_suffix = ".")
dev.off()
