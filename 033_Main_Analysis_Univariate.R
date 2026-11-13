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

# Save current date
date <- gsub("-", "_", Sys.Date())

load(output_files$prepared_data)


weight_design <- svydesign(ids = ~hhid, data = dt, weights = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt<- weight_design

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
          "agey", "agey2", "heightm", "heightm2", "hh1state",
          "cperc3", "bmicat_indian", "smkstat", "year", "season")

covsnone <- c("1")


param_dt <- data.table(expand.grid(characteristic = characteristics))

get_coefficients <- function(row){
  char <- param_dt[, as.character(characteristic)][row]

  if(pois==T){
    model <- svyglm(create_linearformula(outcome,char,covs), design = dt, family = "poisson"(link = "log"))
    modell <- svyglm(create_linearformula(outcome,char,covsnone), design = dt, family = "poisson"(link = "log"))
  }
  else{
    model <- svyglm(create_linearformula(outcome,char, covs), design = dt)
    modell <- svyglm(create_linearformula(outcome,char, covsnone), design = dt)
  }
  print(summary(model))
  params <- model_parameters(model, ci_method = "wald")
  paramsl <- model_parameters(modell, ci_method = "wald")
  coefficients <- data.table(characteristic = char, type="Full",
                             mean = params[2,2], lower = params[2,5], upper = params[2,6])
  coefficientsl <- data.table(characteristic = char, type="Univariate",
                              mean = paramsl[2,2], lower = paramsl[2,5], upper = paramsl[2,6])

  all_coefs <- rbind(coefficientsl, coefficients)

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


breaks2 <- c(0.8, 1, 1.25, 1.5)
breaks3 <- log(breaks2)

################################################################################
################################################################################

# Set the order of pollutants
poll_order <- c("pm25_10yr_iqr", "no2_10yr_iqr", "o3_10yr_iqr")

coefs$characteristic <- factor(coefs$characteristic, levels = poll_order)

# Shared y-limits across FEV1 and FVC (including 0 so the dashed line always shows)
sub <- coefs[coefs$outcome %in% c("FEV[1]", "FVC"), ]
shared_ylim <- range(c(sub$lower, sub$upper, 0), na.rm = TRUE)


p1_1 <- ggplot(coefs[coefs$outcome=="FEV[1]",], aes(y=mean, x = characteristic, color = characteristic,
                                                    linetype = type, group = interaction(characteristic, type))) +
  geom_point(position = position_dodge(width=.5), show.legend = c(color = FALSE, linetype = FALSE)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin=lower, ymax=upper, width=.1), position = position_dodge(width=.5),
                show.legend = FALSE) +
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


pdf(file =output_files$univariate_comparison, width = 12, height = 4)
p1_1 + p1_2 + p1_3 + p1_4 +
  plot_layout(nrow = 1, ncol = 4) +
  plot_annotation(tag_levels = "A",tag_suffix = ".")
dev.off()
