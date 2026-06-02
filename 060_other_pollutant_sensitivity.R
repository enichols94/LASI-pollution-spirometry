###############################################################################
# Purpose: LASI Pollution-Spirometry paper sensitivity analysis, other pollutant
# R version: 4.4.0
###############################################################################

# Options
rm(list = ls())
cat("\014")

# File paths
lasi_dir <- "PATH/TO/H_LASI/"
paper_dir <- "PATH/TO/LASI Pollution Spirometry Paper/"
for_graphs_dir <- paste0(paper_dir, "Data/For Graphs/")
sensitivity_plots_dir <- paste0(paper_dir, "Figures/Sensitivity Plots/")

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
library(ggh4x) # create plots with different axis levels
library(splines) # ns() for splines
library(effects)
library(MASS) # get joint probability distribution
library(ggtext)
library(gtable)
library(ragg)

# Save current date
date <- gsub("-", "_", Sys.Date())

## Load data
load(paste0(paper_dir, "Data/spiro_pollution_with_weights.rda"))

weight_design <- svydesign(ids = ~1, data = dt, weight = ~combined_weight)
weight_design <- subset(weight_design, nonmiss == 1)

dt <- weight_design

################################################################################
## Create density mask to define where we will make predictions over the joint pollutant surface
################################################################################

# Identify 95th percentile cutoffs for trimming prediction displays
pm95 <- svyquantile(~pm25_10yr, dt, quantiles = .95, na.rm = T)[[1]][1]
no95 <- svyquantile(~no2_10yr, dt, quantiles = .95, na.rm = T)[[1]][1]

# The density mask blanks predictions outside the observed joint pollutant distribution
# Get joint probability density
den <- kde2d(dt$variables$pm25_10yr, dt$variables$no2_10yr)
# Convert density grid to a data frame
density1 <- as.data.frame(den)
contour(den, main = "Kernel Density Estimate")

# Create data frame of 625 x-y grid combinations
density <- as.data.frame(rep(density1$x, each = 25))
names(density)[names(density) == "rep(density1$x, each = 25)"] <- "x"
density$y <- rep(density1$y, 25)
# Turn the 25x25 list of z values into 1 column
density[, 3:4] <- stack(density1[3:27])
# Drop the indices column
density <- density[-4]
# Create true/false indicator for whether an observation has too low density to keep
density$dens <- density$values > (mean(den[["z"]]) / 20)

# Align the PM2.5 density-grid endpoints with the prediction-grid endpoints
# Without this adjustment, endpoint predictions do not match any density cell
density$x <- ifelse(as.character(density$x) == "11.8541666785876", 11.85, density$x)
density$x <- ifelse(as.character(density$x) == "130.354167016347", 130.4, density$x)

################################################################################
## Run models
################################################################################

# Create models used to make predictions
mod1 <- svyglm(fev1_ml ~ ns(no2_10yr, df = 3) *
  ns(pm25_10yr, df = 3) +
  educat + rural + pucca + gender + caste + agecat + agey + agey2 +
  heightm + heightm2 + hh1state + cperc3 + bmicat_indian +
  smkstat, design = dt)

mod2 <- svyglm(fvc_ml ~ ns(no2_10yr, df = 3) *
  ns(pm25_10yr, df = 3) +
  educat + rural + pucca + gender + caste + agecat + agey + agey2 +
  heightm + heightm2 + hh1state + cperc3 + bmicat_indian +
  smkstat, design = dt)

mod3 <- svyglm(fev1fvc ~ ns(no2_10yr, df = 3) *
  ns(pm25_10yr, df = 3) +
  educat + rural + pucca + gender + caste + agecat + agey + agey2 +
  heightm + heightm2 + hh1state + cperc3 + bmicat_indian +
  smkstat, design = dt)

# Generate prediction grids over the joint pollutant surface for each spirometry outcome
predictions1 <- Effect(c("no2_10yr", "pm25_10yr"), mod1, xlevels = 200)
pred_dt1 <- data.table(
  pm25_10yr = predictions1[["x"]][["pm25_10yr"]],
  no2_10yr = predictions1[["x"]][["no2_10yr"]],
  fit <- predictions1$fit
)

preds1 <- pred_dt1
preds1$dens <- NA

predictions2 <- Effect(c("no2_10yr", "pm25_10yr"), mod2, xlevels = 200)
pred_dt2 <- data.table(
  pm25_10yr = predictions2[["x"]][["pm25_10yr"]],
  no2_10yr = predictions2[["x"]][["no2_10yr"]],
  fit <- predictions2$fit
)

preds2 <- pred_dt2
preds2$dens <- NA

predictions3 <- Effect(c("no2_10yr", "pm25_10yr"), mod3, xlevels = 200)
pred_dt3 <- data.table(
  pm25_10yr = predictions3[["x"]][["pm25_10yr"]],
  no2_10yr = predictions3[["x"]][["no2_10yr"]],
  fit <- predictions3$fit
)

preds3 <- pred_dt3
preds3$dens <- NA

# Match each prediction-grid row to its corresponding density-grid cell
assign_values <- function(row) {
  matched_index <- which(
    density[, 1] <= row[1] & row[1] < (density[, 1] + 4.9375) & # 4.9375 is the spacing between estimated PM2.5 grid values
      density[, 2] <= row[2] & row[2] < (density[, 2] + 1.245833) # 1.245833 is the spacing between estimated NO2 grid values
  )
  # Assign the value from the matched row
  if (length(matched_index) > 0) {
    return(density[matched_index[1], 4]) # Use the first match
  } else {
    return(NA) # Return NA if no match found
  }
}

preds1$dens <- apply(preds1, 1, assign_values)
preds2$dens <- apply(preds2, 1, assign_values)
preds3$dens <- apply(preds3, 1, assign_values)

new_pred1 <- preds1
new_pred2 <- preds2
new_pred3 <- preds3

# Blank unsupported pollutant combinations before plotting the surfaces
new_pred1$V1 <- ifelse(new_pred1$dens == F, NA, new_pred1$V1)
new_pred2$V1 <- ifelse(new_pred2$dens == F, NA, new_pred2$V1)
new_pred3$V1 <- ifelse(new_pred3$dens == F, NA, new_pred3$V1)

# Save and reload prediction grids so the plotting section can be rerun independently
save(new_pred1, file = paste0(for_graphs_dir, "new_pred1.Rdata"))
save(new_pred2, file = paste0(for_graphs_dir, "new_pred2.Rdata"))
save(new_pred3, file = paste0(for_graphs_dir, "new_pred3.Rdata"))

## Reload data if running plotting section independently
load(paste0(for_graphs_dir, "new_pred1.Rdata"))
load(paste0(for_graphs_dir, "new_pred2.Rdata"))
load(paste0(for_graphs_dir, "new_pred3.Rdata"))


################################################################################
## Plotting
################################################################################

# Trim predictions above the 95th percentile for display
new_pred1_1 <- new_pred1[new_pred1$pm25_10yr < pm95 & new_pred1$no2_10yr < no95, ]
new_pred2_1 <- new_pred2[new_pred2$pm25_10yr < pm95 & new_pred2$no2_10yr < no95, ]
new_pred3_1 <- new_pred3[new_pred3$pm25_10yr < pm95 & new_pred3$no2_10yr < no95, ]

# Define custom breaks for the color scale
color_values <- c(55, 60, 65, 70, 75, 80, 85) # Data range
color_positions <- c(0, 0.25, 0.4, 0.5, 0.58, 0.8, 1) # Uneven distribution
# FVC color values
color_values1 <- c(2000, 2400, 2800, 3200, 3600) # Data range
color_positions1 <- c(0, 0.1, 0.2, 0.3, 0.5, 0.75, 1) # Uneven distribution

# Use prediction quantiles to spread the color scale across the observed range
qs1 <- quantile(new_pred1_1$V1, probs = c(0, 0.8, 0.9, 0.95, 1), na.rm = TRUE)
color_values2 <- qs1
color_positions2 <- scales::rescale(qs1)

p1_1 <- ggplot(
  new_pred1_1,
  aes(x = pm25_10yr, y = no2_10yr)
) +
  geom_tile(aes(fill = V1), width = 1.01, height = 1.01) +
  scale_fill_gradientn(
    colors = c("#0eff00", "#1fc600", "#089000", "#063b00"),
    values = scales::rescale(qs1),
    breaks = c(1770, 1900, 2000),
    labels = c(1700, 1900, "2000 +"),
    na.value = "white"
  ) +
  labs(fill = expression(FEV[1]), x = expression(PM[2.5]), y = expression(NO[2])) +
  theme_bw() +
  theme(
    axis.line = element_line(color = "black"),
    legend.position = "left",
    plot.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )


qs2 <- quantile(new_pred2_1$V1, probs = c(0, 0.8, 0.9, 0.95, 1), na.rm = TRUE)

color_values2 <- qs2
color_positions2 <- scales::rescale(qs2)


p1_2 <- ggplot(
  new_pred2_1,
  aes(x = pm25_10yr, y = no2_10yr)
) +
  geom_tile(aes(fill = V1), width = 1.01, height = 1.01) +
  scale_fill_gradientn(
    colors = c("#ff007f", "#ff75b2", "#ffb0e7", "#e99aff", "#cf8eff"),
    values = scales::rescale(qs2),
    breaks = c(2260, 2500, 3000),
    labels = c(2250, 2500, "2700 +"),
    na.value = "white"
  ) +
  labs(fill = expression(FVC), x = expression(PM[2.5]), y = expression(NO[2])) +
  theme_bw() +
  theme(
    axis.line = element_line(color = "black"),
    legend.position = "left",
    plot.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

qs3 <- quantile(new_pred3_1$V1, probs = c(0, 0.05, 0.1, 0.2, 1), na.rm = TRUE)

color_values2 <- qs3
color_positions2 <- scales::rescale(qs3)

p1_3 <- ggplot(
  new_pred3_1,
  aes(x = pm25_10yr, y = no2_10yr)
) +
  geom_tile(aes(fill = V1), width = 1.01, height = 1.01) +
  scale_fill_gradientn(
    colors = c("red", "#FF5349", "orange", "#6699CC", "#0476D0", "#000080"),
    values = scales::rescale(qs3),
    breaks = c(72, 77, 82),
    labels = c("<74", 77, 82),
    na.value = "white"
  ) +
  labs(fill = expression("FEV"[1] * "/FVC"), x = expression(PM[2.5]), y = expression(NO[2])) +
  theme_bw() +
  theme(
    axis.line = element_line(color = "black"),
    legend.position = "left",
    plot.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

################################################################################
## Plots for slices by NO2
################################################################################

summary(dt$variables$no2_10yr)
# 1st Q 3.100
# 2nd Q 5.000
# 3rd Q 7.100
# Identify the prediction-grid values closest to the NO2 quartiles
new_pred1[which.min(abs(new_pred1$no2_10yr - 3.100)), ]
new_pred1[which.min(abs(new_pred1$no2_10yr - 5.000)), ]
new_pred1[which.min(abs(new_pred1$no2_10yr - 7.100)), ]
# 1st Q 3.16
# 2nd Q 4.96
# 3rd Q 7.06

# Subset to three NO2 values
new_pred1.1 <- new_pred1[new_pred1$no2_10yr %in% c(3.16, 4.96, 7.06), ]
new_pred2.1 <- new_pred2[new_pred2$no2_10yr %in% c(3.16, 4.96, 7.06), ]
new_pred3.1 <- new_pred3[new_pred3$no2_10yr %in% c(3.16, 4.96, 7.06), ]

new_pred1.1$NO2 <- as.factor(ifelse(new_pred1.1$no2_10yr == 3.16, "Q1",
  ifelse(new_pred1.1$no2_10yr == 4.96, "Q2",
    ifelse(new_pred1.1$no2_10yr == 7.06, "Q3", NA)
  )
))

new_pred2.1$NO2 <- as.factor(ifelse(new_pred2.1$no2_10yr == 3.16, "Q1",
  ifelse(new_pred2.1$no2_10yr == 4.96, "Q2",
    ifelse(new_pred2.1$no2_10yr == 7.06, "Q3", NA)
  )
))

new_pred3.1$NO2 <- as.factor(ifelse(new_pred3.1$no2_10yr == 3.16, "Q1",
  ifelse(new_pred3.1$no2_10yr == 4.96, "Q2",
    ifelse(new_pred3.1$no2_10yr == 7.06, "Q3", NA)
  )
))


quartiles <- quantile(dt$variables$no2_10yr, probs = c(0.25, 0.5, 0.75), na.rm = T)

# Estimate PM2.5 response curves at the NO2 quartiles
eff3 <- Effect(c("pm25_10yr", "no2_10yr"), mod3,
  xlevels = list(
    pm25_10yr = 200,
    no2_10yr = quartiles
  )
)
eff3_df <- as.data.frame(eff3)


eff1 <- Effect(c("pm25_10yr", "no2_10yr"), mod1,
  xlevels = list(
    pm25_10yr = 200,
    no2_10yr = quartiles
  )
)
eff1_df <- as.data.frame(eff1)

eff2 <- Effect(c("pm25_10yr", "no2_10yr"), mod2,
  xlevels = list(
    pm25_10yr = 200,
    no2_10yr = quartiles
  )
)

eff2_df <- as.data.frame(eff2)

# Trim predictions above the 95th percentile for display
eff3_df <- eff3_df[eff3_df$pm25_10yr < pm95, ]
eff1_df <- eff1_df[eff1_df$pm25_10yr < pm95, ]
eff2_df <- eff2_df[eff2_df$pm25_10yr < pm95, ]


eff3_df$no2_10yr <- paste(eff3_df$no2_10yr, "ppb", sep = "")
eff1_df$no2_10yr <- paste(eff1_df$no2_10yr, "ppb", sep = "")
eff2_df$no2_10yr <- paste(eff2_df$no2_10yr, "ppb", sep = "")

p2_3 <- ggplot(
  eff3_df,
  aes(x = pm25_10yr, color = factor(no2_10yr), fill = factor(no2_10yr), y = fit)
) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(
    values = c("red", "green", "blue"),
    labels = c(
      expression("3.1ppb"),
      expression("5ppb"),
      expression("7.1ppb")
    ), guide = guide_legend(nrow = 2)
  ) +
  labs(color = expression("Tertiles of NO"[2]), x = expression(PM[2.5]), y = expression("FEV"[1] * "/FVC")) +
  scale_y_continuous(limits = c(74, 82), oob = scales::oob_keep) +
  guides(fill = "none") +
  theme_bw() +
  theme(legend.position = "bottom")

p2_1 <- ggplot(
  eff1_df,
  aes(x = pm25_10yr, color = factor(no2_10yr), fill = factor(no2_10yr), y = fit)
) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(
    values = c("red", "green", "blue"),
    labels = c(
      expression("3.1ppb"),
      expression("5ppb"),
      expression("7.1ppb")
    ), guide = guide_legend(nrow = 2)
  ) +
  labs(color = expression("Tertiles of NO"[2]), x = expression(PM[2.5]), y = expression("FEV"[1])) +
  scale_y_continuous(limits = c(1700, 2100), oob = scales::oob_keep) +
  guides(fill = "none") +
  theme_bw() +
  theme(legend.position = "bottom")


p2_2 <- ggplot(
  eff2_df,
  aes(x = pm25_10yr, color = factor(no2_10yr), fill = factor(no2_10yr), y = fit)
) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(
    values = c("red", "green", "blue"),
    labels = c(
      expression("3.1ppb"),
      expression("5ppb"),
      expression("7.1ppb")
    ), guide = guide_legend(nrow = 2)
  ) +
  labs(color = expression("Tertiles of NO"[2]), x = expression(PM[2.5]), y = expression("FVC")) +
  scale_y_continuous(limits = c(2100, 2700), oob = scales::oob_keep) +
  guides(fill = "none") +
  theme_bw() +
  theme(legend.position = "bottom")


################################################################################
## Plots for slices by PM2.5
################################################################################

summary(dt$variables$pm25_10yr)
# 1st Q 31.29
# 2nd Q 41.45
# 3rd Q 60.23
# Identify the prediction-grid values closest to the PM2.5 quartiles
new_pred1[which.min(abs(new_pred1$pm25_10yr - 31.29)), ]
new_pred1[which.min(abs(new_pred1$pm25_10yr - 41.45)), ]
new_pred1[which.min(abs(new_pred1$pm25_10yr - 60.23)), ]
# 1st Q 31.5
# 2nd Q 41.63
# 3rd Q 60.09

# Subset to three PM2.5 values
new_pred1.2 <- new_pred1[new_pred1$pm25_10yr %in% c(31.5, 41.63, 60.09), ]
new_pred2.2 <- new_pred2[new_pred2$pm25_10yr %in% c(31.5, 41.63, 60.09), ]
new_pred3.2 <- new_pred3[new_pred3$pm25_10yr %in% c(31.5, 41.63, 60.09), ]

new_pred1.2$PM25 <- as.factor(ifelse(new_pred1.2$pm25_10yr == 31.5, "Q1",
  ifelse(new_pred1.2$pm25_10yr == 41.63, "Q2",
    ifelse(new_pred1.2$pm25_10yr == 60.09, "Q3", NA)
  )
))

new_pred2.2$PM25 <- as.factor(ifelse(new_pred2.2$pm25_10yr == 31.5, "Q1",
  ifelse(new_pred2.2$pm25_10yr == 41.63, "Q2",
    ifelse(new_pred2.2$pm25_10yr == 60.09, "Q3", NA)
  )
))

new_pred3.2$PM25 <- as.factor(ifelse(new_pred3.2$pm25_10yr == 31.5, "Q1",
  ifelse(new_pred3.2$pm25_10yr == 41.63, "Q2",
    ifelse(new_pred3.2$pm25_10yr == 60.09, "Q3", NA)
  )
))


quartiles <- round(quantile(dt$variables$pm25_10yr, probs = c(0.25, 0.5, 0.75), na.rm = T), 2)

# Estimate NO2 response curves at the PM2.5 quartiles
eff3_1 <- Effect(c("pm25_10yr", "no2_10yr"), mod3,
  xlevels = list(
    pm25_10yr = quartiles,
    no2_10yr = 200
  )
)
eff3_1_df <- as.data.frame(eff3_1)


eff1_1 <- Effect(c("pm25_10yr", "no2_10yr"), mod1,
  xlevels = list(
    pm25_10yr = quartiles,
    no2_10yr = 200
  )
)
eff1_1_df <- as.data.frame(eff1_1)

eff2_1 <- Effect(c("pm25_10yr", "no2_10yr"), mod2,
  xlevels = list(
    pm25_10yr = quartiles,
    no2_10yr = 200
  )
)

eff2_1_df <- as.data.frame(eff2_1)


# Trim predictions above the 95th percentile for display
eff3_1_df <- eff3_1_df[eff3_1_df$no2_10yr < no95, ]
eff1_1_df <- eff1_1_df[eff1_1_df$no2_10yr < no95, ]
eff2_1_df <- eff2_1_df[eff2_1_df$no2_10yr < no95, ]

eff3_1_df$pm25_10yr <- paste(round(eff3_1_df$pm25_10yr, 2), "µg/m^3", sep = "")
eff1_1_df$pm25_10yr <- paste(round(eff1_1_df$pm25_10yr, 2), "µg/m^3", sep = "")
eff2_1_df$pm25_10yr <- paste(round(eff2_1_df$pm25_10yr, 2), "µg/m^3", sep = "")

p3_4 <- ggplot(
  eff3_1_df,
  aes(x = no2_10yr, color = factor(pm25_10yr), fill = factor(pm25_10yr), y = fit)
) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(
    values = c("red", "green", "blue"),
    labels = c(
      expression("31.3" ~ mu * "g/m"^3 * ""),
      expression("41.5" ~ mu * "g/m"^3 * ""),
      expression("60.2" ~ mu * "g/m"^3 * "")
    ), guide = guide_legend(nrow = 2)
  ) +
  labs(color = expression("Tertiles of PM"[2.5]), x = expression(NO[2]), y = expression("FEV"[1] * "/FVC")) +
  scale_y_continuous(limits = c(74, 82), oob = scales::oob_keep) +
  guides(fill = "none") +
  theme_bw() +
  theme(legend.position = "bottom")

p1_4 <- ggplot(
  eff1_1_df,
  aes(x = no2_10yr, color = factor(pm25_10yr), fill = factor(pm25_10yr), y = fit)
) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(
    values = c("red", "green", "blue"),
    labels = c(
      expression("31.3" ~ mu * "g/m"^3 * ""),
      expression("41.5" ~ mu * "g/m"^3 * ""),
      expression("60.2" ~ mu * "g/m"^3 * "")
    ), guide = guide_legend(nrow = 2)
  ) +
  guides(
    fill = "none", # No fill legend
    color = guide_legend(nrow = 2) # Explicitly show color legend
  ) +
  labs(color = expression("Tertiles of PM"[2.5]), x = expression(NO[2]), y = expression("FEV"[1])) +
  scale_y_continuous(limits = c(1700, 2100), oob = scales::oob_keep) +
  guides(fill = "none") +
  theme_bw() +
  theme(legend.position = "bottom")


p2_4 <- ggplot(
  eff2_1_df,
  aes(x = no2_10yr, color = factor(pm25_10yr), fill = factor(pm25_10yr), y = fit)
) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(
    values = c("red", "green", "blue"),
    labels = c(
      expression("31.3" ~ mu * "g/m"^3 * ""),
      expression("41.5" ~ mu * "g/m"^3 * ""),
      expression("60.2" ~ mu * "g/m"^3 * "")
    ), guide = guide_legend(nrow = 2)
  ) +
  labs(color = expression("Tertiles of PM"[2.5]), x = expression(NO[2]), y = expression("FVC")) +
  scale_y_continuous(limits = c(2100, 2700), oob = scales::oob_keep) +
  guides(fill = "none") +
  theme_bw() +
  theme(legend.position = "bottom")


## Patchwork plotting
# Define shared scales so repeated legends have consistent colors and labels
no2_scale <- scale_color_manual(
  values = c("red", "green", "blue"),
  labels = c(
    expression("31.3" ~ mu * "g/m"^3 * ""),
    expression("41.5" ~ mu * "g/m"^3 * ""),
    expression("60.2" ~ mu * "g/m"^3 * "")
  )
)

pm_scale <- scale_color_manual(
  values = c("red", "green", "blue"),
  labels = c(
    expression("3.1ppb"),
    expression("5ppb"),
    expression("7.1ppb")
  )
)

p_clean <- suppressWarnings(ggplotGrob(p1_4))
p1 <- p1_1 + labs(tag = "A.")
p2 <- p1_2 + labs(tag = "")
p3 <- p1_3 + labs(tag = "")

p4 <- p2_1 + pm_scale + theme(legend.position = "none") + labs(tag = "B.")
p5 <- p2_2 + pm_scale + theme(legend.position = "none") + labs(tag = "")
p6 <- p2_3 + pm_scale + theme(legend.position = "none") + labs(tag = "")

p7 <- p1_4 + theme(legend.position = "none") + labs(tag = "C.")
p8 <- p2_4 + theme(legend.position = "none") + labs(tag = "")
p9 <- p3_4 + theme(legend.position = "none") + labs(tag = "")


# Extract legends separately so each plot column can use a compact shared legend
legend1 <- get_legend(p1_1)
g <- ggplotGrob(p2_1)
legend2 <- gtable_filter(g, "guide-box", trim = TRUE)
g <- ggplotGrob(p1_4)
legend3 <- gtable_filter(g, "guide-box", trim = TRUE)
legend2_wrapped <- wrap_elements(legend2)
legend3_wrapped <- wrap_elements(legend3)
legend_row2 <- legend2_wrapped + plot_spacer()
legend_row3 <- legend3_wrapped + plot_spacer()


# Set panel and legend heights for final layout
plot_height <- unit(2.79, "cm") # flexible space
legend_height <- unit(.6, "cm") # fixed space


# Arrange the heatmap and marginal-effect panels into three vertical columns
col1 <- (p1 / p2 / p3 / plot_spacer()) + plot_layout(ncol = 1, heights = unit.c(plot_height, plot_height, plot_height, legend_height))
col2 <- (p4 / p5 / p6) / legend_row2 + plot_layout(ncol = 1, heights = unit.c(plot_height, plot_height, plot_height, legend_height))
col3 <- (p7 / p8 / p9) / legend_row3 + plot_layout(ncol = 1, heights = unit.c(plot_height, plot_height, plot_height, legend_height))

final_plot <- col1 | col2 | col3
final_plot

ggsave(paste0(sensitivity_plots_dir, "Marginal_effects_Combined_Plots_April10.png"),
  final_plot,
  device = ragg::agg_png, width = 11, height = 6.5, dpi = 300
)

pdf(file = paste0(sensitivity_plots_dir, "Marginal_effects_Combined_Plots_95_April_3.pdf"), width = 11, height = 6.8)
final_plot
dev.off()
