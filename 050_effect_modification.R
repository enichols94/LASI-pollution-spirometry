###############################################################################
# Purpose: LASI Pollution-Spirometry paper linear regression (Main Analysis)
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
library(cowplot)
library(grid)

# Save current date
date <- gsub("-", "_", Sys.Date())

load(output_files$prepared_data)

weight_design <- svydesign(ids = ~hhid, data = dt, weights = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt<- weight_design

################################################################################
### Function to create linear regression models
################################################################################

create_linearformula <- function(outcome,pred, modifier, covs = NULL, modf=NULL){
  if (!is.null(modf)) string <- paste0(outcome," ~ ", pred, "*", modifier) else
    string <- paste0(outcome," ~ ", pred, "+", modifier)
  if (!is.null(covs)) string <- paste0(string, " + ", paste(covs, collapse = " + "))
  as.formula(string)
}

create_linearformula_interaction <- function(outcome, pred, modifier, covs = NULL, modf = NULL){
  # Exposure part: interacted with modifier only in Model 2
  exp_part <- if (!is.null(modf)) paste0(pred, " * ", modifier) else pred

  # Covariate part: always interacted with modifier (both models)
  cov_part <- if (!is.null(covs)) {
    paste0(" + (", paste(covs, collapse = " + "), ") * ", modifier)
  } else {
    paste0(" + ", modifier)
  }

  as.formula(paste0(outcome, " ~ ", exp_part, cov_part))
}


characteristics <- c("no2_10yr_iqr", "pm25_10yr_iqr", "o3_10yr_iqr")

modifiers <- c("rural", "gender", "pucca", "agecat", "smkstat")

rural_covs <- c("educat", "pucca","gender", "caste",
                "agey", "agey2", "heightm", "heightm2", "hh1state",
                "cperc3", "bmicat_indian", "smkstat", "year", "season")
gender_covs <- c("educat", "pucca","rural", "caste",
                 "agey", "agey2", "heightm", "heightm2", "hh1state",
                 "cperc3", "bmicat_indian", "smkstat", "year", "season")
pucca_covs <- c("educat", "rural", "caste", "gender",
                "agey", "agey2", "heightm", "heightm2", "hh1state",
                "cperc3", "bmicat_indian", "smkstat", "year", "season")
agecat_covs <- c("educat", "gender", "caste", "rural", "pucca",
                 "agey", "agey2", "heightm", "heightm2", "hh1state",
                 "cperc3", "bmicat_indian", "smkstat", "year", "season")
smkstat_covs <- c("educat", "pucca","gender", "caste",
                  "agey", "agey2", "heightm", "heightm2", "hh1state",
                  "cperc3", "bmicat_indian", "rural", "year", "season")


param_dt <- data.table(expand.grid(characteristic = characteristics, modifier = modifiers))

# new version with subetting
get_coefficients <- function(row){


  char <- param_dt[, as.character(characteristic)][row]; modifier <- param_dt[, as.character(modifier)][row]
  covs <- get(paste0(modifier, "_covs"))

  # Get levels of modifier
  mod_levels <- levels(as.factor(dt$variables[[modifier]]))

  ## -----------------------------
  ## (1) Interaction model for p-value
  ## -----------------------------
  # Allow adjustment covariates to vary by modifier.
  # Test the exposure-by-modifier interaction using survey-adjusted Wald inference.
  fam <- if (pois) quasipoisson(link = "log") else gaussian()
  interaction_model <- svyglm(
    create_linearformula_interaction(outcome, char, modifier, covs, modf = TRUE),
    design = dt, family = fam
  )
  interaction_term <- as.formula(paste0("~", char, ":", modifier))
  p_int <- as.numeric(survey::regTermTest(interaction_model, interaction_term, method = "Wald")$p)

  ## -----------------------------
  ## (2) Stratified models
  ## -----------------------------
  results_list <- lapply(mod_levels, function(lvl){

    # Subset survey design
    dt_sub <- subset(dt, dt$variables[[modifier]] == lvl)

    # Run model WITHOUT interaction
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
#combine tables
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
# Map category labels by value instead of relying on row positions.
coefs[, mods := fcase(
  modify == "pucca" & as.character(category) == "permanent material", "perm",
  modify == "pucca", "temp",
  modify == "agecat", as.character(match(as.character(category), c("45-54", "55-64", "65-74", "75+"))),
  as.character(category) == "smoker", "current",
  default = as.character(category)
)]
coefs$mods <- factor(coefs$mods, levels=unique(coefs$mods))


coefs$linetype <-  as.factor(ifelse(coefs$lower<0 &
                               coefs$upper>0, 1,0))
levels(coefs$outcome) <- c("FEV1", "FVC", "FEV1/FVC", "Airflow Obstruction")
#add subscripts to FEV1
levels(coefs$outcome) <- c(expression("FEV[1]"), "FVC", expression("FEV[1]/FVC"), expression("Airflow~Obstruction"))
################################################################################
#create graphs
################################################################################
# Set the order of pollutants
poll_order <- c("pm25_10yr_iqr", "no2_10yr_iqr", "o3_10yr_iqr")

coefs$characteristic <- factor(coefs$characteristic, levels = poll_order)


coefs_1 <- coefs[coefs$mods %in% c("rural", "urban")]
coefs_2 <- coefs[coefs$mods %in% c("female", "male")]
coefs_3 <- coefs[coefs$mods %in% c("perm", "temp")]
coefs_4 <- coefs[coefs$mods %in% c("1", "2", "3", "4")]
coefs_5 <- coefs[coefs$mods %in% c("former", "never", "current")]


# y-limits shared across FEV1 and FVC *within* one effect modifier
# (includes 0 so the dashed line always shows)
get_shared_ylim <- function(df) {
  sub <- df[df$outcome %in% c("FEV[1]", "FVC"), ]
  range(c(sub$lower, sub$upper, 0), na.rm = TRUE)
}
################################################################################
################################################################################


# create plotting function to create all plots at once
base_plot <- function(df, outcome_name, ylab, color_vals, color_labs) {

  ggplot(df[df$outcome == outcome_name], aes(y = mean, x = characteristic, color = mods)) +
    geom_point(position = position_dodge(width = .5)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_errorbar(aes(ymin = lower, ymax = upper, width = .1),
                  position = position_dodge(width = .5)) +
    guides(linetype = "none") +
    labs(x = "", y = ylab) +
    scale_color_manual(values = color_vals, labels = color_labs) +
    scale_x_discrete(
      breaks = c("pm25_10yr_iqr", "no2_10yr_iqr", "o3_10yr_iqr"),
      labels = c(expression("PM"[2.5]), expression("NO"[2]), expression("O"[3]))
    ) +
    theme_bw() +
    theme(legend.title = element_blank()) +
    facet_wrap(~outcome, labeller = label_parsed, nrow = 1, scales = "free_y")
}

##### Make fev1 plot
make_plot1 <- function(df, color_vals, color_labs) {
  base_plot(df, "FEV[1]", "Difference (mL)", color_vals, color_labs) +
    ggh4x::facetted_pos_scales(y = list(
      outcome == "FEV[1]" ~ scale_y_continuous(limits = get_shared_ylim(df))
    )) + theme(legend.position = "none")
}

##### make fvc plot
make_plot2 <- function(df, color_vals, color_labs) {
  base_plot(df, "FVC", "Difference (mL)", color_vals, color_labs) +
    ggh4x::facetted_pos_scales(y = list(
      outcome == "FVC" ~ scale_y_continuous(limits = get_shared_ylim(df))
    )) + theme(legend.position = "none")
}

##### make fev1fvc plot
make_plot3 <- function(df, color_vals, color_labs) {
  base_plot(df, "FEV[1]/FVC", "Difference\n(Percentage Points)", color_vals, color_labs) +
    ggh4x::facetted_pos_scales(y = list(
      outcome == "FEV[1]/FVC" ~ scale_y_continuous(limits = c(NA, NA))
    )) + theme(legend.position = "none")
}

# make lung disease plot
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
      legend.position = "right",   # 🔑 put legend on right
      legend.title = element_blank(),
      legend.text = element_text()
    )
}

coef_list <- list(coefs_1, coefs_2, coefs_3, coefs_4, coefs_5)


color_values_list <- list(
  c(rural = "#9999ff", urban = "#0000b2"),
  c(male = "#60a3d9", female = "#FF7F50"),
  c(perm = "#b20000", temp = "#ff4c4c"),
  c("1" = "#99cc99", "2" = "#4ca64c", "3" = "#006600", "4" = "#003300"),
  c(never = "darkgreen", former = "orange", current = "red")
)

color_labels_list <- list(
  c(rural = "Rural", urban = "Urban"),
  c(male = "Male", female = "Female"),
  c(perm = "Permanent Housing", temp = "Temporary Housing"),
  c("1" = "45-54", "2" = "55-64", "3" = "65-74", "4" = "75+"),
  c(never = "Never Smoked", former = "Former Smoker", current = "Current Smoker")
)

coef_list <- lapply(seq_along(coef_list), function(i) {
  d <- coef_list[[i]]
  d$mods <- factor(d$mods, levels = names(color_values_list[[i]]))
  d
})

limits_list <- list(
  c(log(.55), log(1.6)),  # coefs_1
  c(log(.65), log(2)),  # coefs_2
  c(log(.65), log(1.75)),  # coefs_3
  c(log(.55), log(2.45)),  # coefs_4
  c(log(.35), log(2))  # coefs_5

)


breaks2_list <- list(
  c(.75, 1, 1.25, 1.5),
  c(.75, 1.2, 1.5, 1.9),
  c(.75, 1.2, 1.4, 1.75),
  c(.75, 1.2, 1.7, 2.3),
  c(.5, 1, 1.4, 2)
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
             breaks2=b2, breaks3=b3, limits_list[[i]])
})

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


tags <- c("A.", "", "", "", "B.", "", "", "", "C.", "", "", "", "D.", "", "", "", "E.", "", "", "")

pdf(file = output_files$effect_modification, width = 10, height = 9)
fullplot <- p1 / plot_spacer() / p2 / plot_spacer() / p3 / plot_spacer() /
  p4 / plot_spacer() / p5 / plot_spacer()  + plot_annotation(tag_levels = list(tags)) +
  plot_layout(heights = unit(c(2.5,-.9,2.5,-.9,2.5,-.9,2.5,-.9,2.5, -1.1),c('cm')))

fullplot
dev.off()

################################################################################
################################################################################
#################################################################################
# Export one interaction p-value per pollutant, modifier, and outcome.
pvalue_table <- unique(coefs[, .(characteristic, modify, outcome, anova_p)])
pvalue_table <- dcast(pvalue_table, characteristic + modify ~ outcome, value.var = "anova_p")
fwrite(pvalue_table, output_files$effect_modification_pvalues)
