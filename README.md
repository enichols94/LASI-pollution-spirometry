# LASI Pollution-Spirometry Analysis Code

This folder contains the R scripts used to prepare data, run the main analyses, generate sensitivity analyses, and create figures/tables for the LASI Pollution-Spirometry paper. Each script defines generic file paths at the top; update those `PATH/TO/...` placeholders before running the code.

## Run Order

1. `010_data_prep.R`
2. `011_1table 1.R`
3. `020_Main_Analysis.R`
4. `021_Main_Analysis_pctpred.R`
5. `030_spline_regression.R`
6. `031_spline_regression_df5.R`
7. `040_linear_regression_effect_modifiers.R`
8. `050_Spatial_Sensitivity.R`
9. `060_other_pollutant_sensitivity.R`
10. `070_pollution_map_of_India.R`

Most scripts after `010_data_prep.R` load the prepared analysis dataset saved as `Data/spiro_pollution_with_weights.rda`.

## Script Descriptions

### `010_data_prep.R`

Prepares the analytic dataset. This script loads Harmonized LASI data, LASI household data, environmental exposome data, and spirometry data; constructs PM2.5 and NO2 exposure averages; merges all input sources; creates analysis variables and survey-weighted IQR-scaled pollutant variables; adds climate zone classifications; and saves `Data/spiro_pollution_with_weights.rda` for downstream scripts.

### `011_1table 1.R`

Creates the descriptive Table 1 output. This script loads the prepared analysis dataset, applies survey weights, creates median-split PM2.5 and NO2 groups, summarizes participant characteristics and spirometry outcomes, and exports the table.

### `020_Main_Analysis.R`

Runs the main survey-weighted regression analyses using observed spirometry outcomes. This script estimates associations between IQR-scaled 10-year PM2.5 and NO2 exposure and FEV1, FVC, FEV1/FVC, and airflow obstruction, then exports the four-panel main-analysis coefficient figure.

### `021_Main_Analysis_pctpred.R`

Runs the main analysis using GLI Global percent-predicted and lower-limit-of-normal spirometry outcomes. This script creates percent-predicted FEV1, FVC, FEV1/FVC, and airflow obstruction outcomes, fits survey-weighted models analogous to the main analysis, and exports a figure.

### `030_spline_regression.R`

Fits spline-based exposure-response models using 3 degrees of freedom. This script models nonlinear associations for PM2.5 and NO2 across the main spirometry outcomes, combines spline curves with exposure histograms, and exports the figure.

### `031_spline_regression_df5.R`

Repeats the spline exposure-response analysis using 5 degrees of freedom as a sensitivity analysis. This script uses the same overall structure as `030_spline_regression.R` and exports the figure.

### `040_linear_regression_effect_modifiers.R`

Evaluates effect modification in the main linear regression framework. This script estimates interaction p-values and stratum-specific pollutant coefficients by rurality, gender, housing material, age category, and smoking status, then exports the effect modification figure and table.

### `050_Spatial_Sensitivity.R`

Runs spatial adjustment sensitivity analyses. This script compares the main state-adjusted models with alternate spatial control specifications using climate zone, 10 spatial spline terms, and 15 spatial spline terms, then exports the figure.

### `060_other_pollutant_sensitivity.R`

Runs two-pollutant sensitivity analyses and visualizes the joint PM2.5-NO2 response surface. This script fits models with spline interactions between PM2.5 and NO2, creates density-masked prediction grids, saves intermediate prediction objects in `Data/For Graphs/`, and exports combined marginal-effect figures.

### `070_pollution_map_of_India.R`

Creates pollutant maps for India. This script loads India state shapefiles and PM2.5/NO2 raster data, prepares state label positions, creates 2016 PM2.5 and NO2 map panels, and exports the figure.

## Notes

- The scripts use survey weights where appropriate through the `survey` package.
- File paths are intentionally generic for dissemination. Replace `lasi_dir`, `paper_dir`, and any derived directories with local paths before running.
- Output directories should exist before running scripts that save figures, tables, or intermediate prediction files.
