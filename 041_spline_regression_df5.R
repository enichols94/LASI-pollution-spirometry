###############################################################################
# Purpose: LASI Pollution-Spirometry paper linear regression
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
library(splines)
library(effects)
library(cowplot)
library(grid)

# Save current date
date <- gsub("-", "_", Sys.Date())

load(output_files$prepared_data)


weight_design <- svydesign(ids = ~hhid, data = dt, weights = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt<- weight_design


################################################################################
#Base model
create_linearformula_base <- function(outcome,pred, covs){
  p5 <- svyquantile(~get(pred),design=dt, .05, ci=F)
  p90 <- svyquantile(~get(pred),design=dt, .90, ci=F)
  string <- paste0(outcome," ~  ns(", pred,", df=5, Boundary.knots = c(",p5, ",", p90,"))")
  string <- paste0(string, " + ", paste(covs, collapse = " + "))
  as.formula(string)
}

characteristics_1 <- c("no2_10yr", "pm25_10yr", "o3_10yr")


covs <- c("educat", "rural", "pucca","gender", "caste",
          "agey", "agey2", "heightm", "heightm2", "hh1state",
          "cperc3", "bmicat_indian", "smkstat", "year", "season")


param_dt_1 <- data.table(expand.grid(characteristic = characteristics_1))


get_coefficients_base <- function(row){
  char <- param_dt_1[, as.character(characteristic)][row]

  if(pois==T){
    model <- svyglm(create_linearformula_base(outcome,char,covs), design = dt, family = "poisson"(link = "log"))
  }
  else{
    model <- svyglm(create_linearformula_base(outcome,char, covs), design = dt)
  }
  print(summary(model))
  params <- model_parameters(model, ci_method = "wald")

  predictions <- Effect(char, model, xlevels = 200)
  if(pois==T){
    predpois <- as.data.table(predictions)
    pred_dt <- data.table(characteristic = char, xvalue = predictions$x[,1],
                          mean = predpois$fit, lower = predpois$lower, upper = predpois$upper)
  }
  else{
    pred_dt <- data.table(characteristic = char, xvalue = predictions$x[,1],
                          mean = predictions$fit[,1], lower = predictions$lower[,1], upper = predictions$upper[,1])
  }

  return(pred_dt)
}


pois<-F
outcome <- "fev1_ml"
linear_coefficients_b1 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
outcome <- "fvc_ml"
linear_coefficients_b2 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
outcome <- "fev1fvc"
linear_coefficients_b3 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
pois<-T
outcome <- "lungdisease"
linear_coefficients_b4 <- rbindlist(lapply(1:nrow(param_dt_1), get_coefficients_base))
pois<-F

################################################################################
#combine base tables
################################################################################
tab1 <- linear_coefficients_b1
tab2 <- linear_coefficients_b2
tab3 <- linear_coefficients_b3
tab4 <- linear_coefficients_b4

tab1$outcome <- "fev1"
tab2$outcome <- "fvc"
tab3$outcome <- "fev1fvc"
tab4$outcome <- "lungdisease"

coefs <- rbind(tab1,tab2,tab3,tab4)
coefs$characteristic <- as.factor(coefs$characteristic)
coefs$outcome <- factor(coefs$outcome, levels=unique(coefs$outcome))
coefs$characteristic <- factor(coefs$characteristic, levels=c("pm25_10yr", "no2_10yr", "o3_10yr"))


levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Airflow~Obstruction")
#add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))
levels(coefs$characteristic) <- c(expression("PM[2.5]"), expression("NO[2]"), expression("O[3]"))
################################################################################

breaks2 <- c(1.1, 1.2)
breaks3 <- log(breaks2)

dput(unique(coefs$characteristic))

# PM2.5 main target AQG 5
# PM2.5 interim targets 1:35, 2:25, 3:15, 4:10
# NO2 was converted from mug/m3 (divide mug/m3 by 1.882 to get ppb, using 25 degree C and 1atm assumption)
# NO2 main target AQG 5.31
# NO2 interim targets 1:21.25, 2:15.94, 3:10.63
# Ozone was converted from mug/m3 (divide mug/m3 by 1.963 to get ppb, using 25 degree C and 1atm assumption)
# Ozone main target AQG 30.57
# Ozone interim targets 1:50.94 2:35.66
vline_pm_dashed <- data.frame(
  characteristic = c("PM[2.5]", "PM[2.5]", "PM[2.5]", "PM[2.5]"),
  xint = c(35, 25, 15, 10)  # lines for PM2.5 column
)

vline_no_dashed <- data.frame(
  characteristic = c("NO[2]", "NO[2]", "NO[2]"),
  xint = c(21.25, 15.94, 10.63)  # lines for NO2 column
)

vline_o3_dashed <- data.frame(
  characteristic = c("O[3]", "O[3]"),
  xint = c(50.94, 35.66)  # lines for O3 column
)


# PM2.5 histogram limits
xlims_pm25 <- c(0, max(dt1$pm25_10yr, na.rm = TRUE))
xbreaks_pm25 <- pretty(xlims_pm25, n = 5)

# NO2 histogram limits (also start at 0)
xlims_no2 <- c(0, max(dt1$no2_10yr, na.rm = TRUE))
xbreaks_no2 <- pretty(xlims_no2, n = 5)

# O3 histogram limits (also start at 0)
xlims_o3 <- c(0, max(dt1$o3_10yr, na.rm = TRUE))
xbreaks_o3 <- pretty(xlims_o3, n = 5)

xbreaks_list <- list(
  "pm25_10yr" = c(0, 20, 40, 60, 80, 100, 120, 140),
  "no2_10yr"  = c(0, 5, 10, 15, 20, 25, 30),
  "o3_10yr"  = c(0, 10, 20, 30, 40, 50, 60, 70)
)

xlims_list <- list(
  "pm25_10yr" = c(0, 140),
  "no2_10yr"  = c(0, 40),
  "o3_10yr"  = c(0, 70)
)


#
# create custom x axis and y axis labels
outcome_labs <- c(
  "FEV[1]" = "'mL'",
  "FVC" = "'mL'",
  "FEV[1]/FVC" = "'Percentage Points'",
  "Airflow~Obstruction" = "'Percent'"
)

char_labs <- c(
  "PM[2.5]" = "mu*g/m^3",
  "NO[2]" = "'ppb'",
  "O[3]" = "'ppb'"
)
#


# create hisotgrams
p1.1 <- ggplot(dt1, aes(x = pm25_10yr)) +
  geom_histogram(alpha = .5) +
  geom_vline(
    data = vline_pm_dashed,
    aes(xintercept = xint),
    linetype = "dashed"
  ) +
  geom_vline(aes(xintercept = 5)) +
  labs(x = expression(PM[2.5] ~ "(" * mu * "g/" * m^3 * ")"), y = "Number of People") +
  scale_x_continuous(
    breaks = c(0, 25, 50, 75, 100, 125),
    expand = c(0, 0)
  ) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p1.2 <- ggplot(dt1, aes(x = no2_10yr)) +
  geom_histogram(alpha = .5) +
  labs(x = expression(NO[2] ~ "(ppb)"), y = "Number of People") +
  scale_x_continuous(
    breaks = c(0, 10, 20),
    expand = c(0, 0)
  ) +
  geom_vline(
    data = vline_no_dashed,
    aes(xintercept = xint),
    linetype = "dashed"
  ) +
  geom_vline(aes(xintercept = 5.14)) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p1.3 <- ggplot(dt1, aes(x = o3_10yr)) +
  geom_histogram(alpha = .5) +
  labs(x = expression(O[3] ~ "(ppb)"), y = "Number of People") +
  coord_cartesian(expand = FALSE) +
  scale_x_continuous(
    breaks = c(30, 40, 50, 60),
    limits = c(28, NA),
    expand = c(0, 0)
  ) +
  geom_vline(
    data = vline_o3_dashed,
    aes(xintercept = xint),
    linetype = "dashed"
  ) +
  geom_vline(aes(xintercept = 30.57)) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")


# create separate plots
p_pm_fev1 <- ggplot(coefs[characteristic=="PM[2.5]" & outcome=="FEV[1]",],
                    aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(
     x = expression(PM[2.5]~"(" * mu * "g/" * m^3 * ")"),
     y = "mL"
   ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_pm_fvc <- ggplot(coefs[characteristic=="PM[2.5]" & outcome=="FVC",],
                    aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = paste0("PM[2.5] (",expression(mu*g/m^3),")"), y = "FVC (mL)") +
  labs(
    x = expression(PM[2.5]~"(" * mu * "g/" * m^3 * ")"),
    y = expression("mL")
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_pm_rat <- ggplot(coefs[characteristic=="PM[2.5]" & outcome=="FEV[1]/FVC",],
                   aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(
    x = expression(PM[2.5]~"(" * mu * "g/" * m^3 * ")"),
    y = "Percentage Points"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_pm_lung <- ggplot(coefs[characteristic=="PM[2.5]" & outcome=="Airflow~Obstruction",],
                   aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = paste0("PM[2.5] (",expression(mu*g/m^3),")"), y = "Airflow Obstruction (Percent)") +
  labs(
    x = expression(PM[2.5]~"(" * mu * "g/" * m^3 * ")"),
    y = "Percent"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_no_fev1 <- ggplot(coefs[characteristic=="NO[2]" & outcome=="FEV[1]",],
                    aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "NO[2] (ppb)", y = "FEV[1] (mL)") +
  labs(
    x = expression(NO[2]~"(ppb)"),
    y = "mL"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_no_fvc <- ggplot(coefs[characteristic=="NO[2]" & outcome=="FVC",],
                   aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "NO[2] (ppb)", y = "FVC (mL)") +
  labs(
    x = expression(NO[2]~"(ppb)"),
    y = "mL"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_no_rat <- ggplot(coefs[characteristic=="NO[2]" & outcome=="FEV[1]/FVC",],
                   aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "NO[2] (ppb)", y = "FEV[1]/FVC (Percentage Points)") +
  labs(
    x = expression(NO[2]~"(ppb)"),
    y = "Percentage Points"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_no_lung <- ggplot(coefs[characteristic=="NO[2]" & outcome=="Airflow~Obstruction",],
                    aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "NO[2] (ppb)", y = "Airflow Obstruction (Percent)") +
  labs(
    x = expression(NO[2]~"(ppb)"),
    y = "Percent"
  ) +
  coord_cartesian(expand = FALSE) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")


p_o3_fev1 <- ggplot(coefs[characteristic=="O[3]" & outcome=="FEV[1]",],
                    aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "O[3] (ppb)", y = "FEV[1] (mL)") +
  labs(
    x = expression(O[3]~"(ppb)"),
    y = "mL"
  ) +
  facet_wrap(
    ~ outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  coord_cartesian(expand = FALSE) +
  scale_x_continuous(
    breaks = c(30, 40, 50, 60),
    limits = c(28, NA),
    expand = c(0, 0)
  ) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_o3_fvc <- ggplot(coefs[characteristic=="O[3]" & outcome=="FVC",],
                   aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "O[3] (ppb)", y = "FVC (mL)") +
  labs(
    x = expression(O[3]~"(ppb)"),
    y = "mL"
  ) +
  facet_wrap(
    ~ outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  coord_cartesian(expand = FALSE) +
  scale_x_continuous(
    breaks = c(30, 40, 50, 60),
    limits = c(28, NA),
    expand = c(0, 0)
  ) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_o3_rat <- ggplot(coefs[characteristic=="O[3]" & outcome=="FEV[1]/FVC",],
                   aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "O[3] (ppb)", y = "FEV[1]/FVC (Percentage Points)") +
  labs(
    x = expression(O[3]~"(ppb)"),
    y = "Percentage Points"
  ) +
  facet_wrap(
    ~ outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  coord_cartesian(expand = FALSE) +
  scale_x_continuous(
    breaks = c(30, 40, 50, 60),
    limits = c(28, NA),
    expand = c(0, 0)
  ) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")

p_o3_lung <- ggplot(coefs[characteristic=="O[3]" & outcome=="Airflow~Obstruction",],
                    aes(y=mean, x = xvalue, color="red")) +
  geom_line(size=1, alpha=1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=.2, color=NA) +
  labs(x = "O[3] (ppb)", y = "Airflow Obstruction (Percent)") +
  labs(
    x = expression(O[3]~"(ppb)"),
    y = "Percent"
  ) +
  facet_wrap(
    ~ outcome,
    strip.position = "right",
    labeller = label_parsed
  ) +
  coord_cartesian(expand = FALSE) +
  coord_cartesian(expand = FALSE) +
  scale_x_continuous(
    breaks = c(30, 40, 50, 60),
    limits = c(28, NA),
    expand = c(0, 0)
  ) +
  theme_bw()+
  theme(legend.title=element_blank(), legend.position = "none")


col_o3 <- plot_grid(
  p_o3_fev1,
  p_o3_fvc,
  p_o3_rat,
  p_o3_lung,
  p1.3,
  ncol = 1,
  rel_heights = c(1,1,1,1,1),
  align = "v",
  axis = "lr"
)


col_no <- plot_grid(
  p_no_fev1,
  p_no_fvc,
  p_no_rat,
  p_no_lung,
  p1.2,
  ncol = 1,
  rel_heights = c(1,1,1,1,1),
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
  rel_heights = c(1,1,1,1,1),
  align = "v",
  axis = "lr"
)


final_plot <- plot_grid(
  col_pm,
  col_no,
  col_o3,
  ncol = 3,
  rel_widths = c(1, 1, 1)
)

gg_axis <- cowplot::get_plot_component(ggplot() +
                                         labs(x = "Pollution Estimate"), "xlab-b")


final <- plot_grid(
  final_plot,
  gg_axis,
  ncol = 1,
  rel_heights = c(1, 0.05)
)

pdf(file =output_files$spline_df5, width = 13, height = 9)

final
dev.off()
