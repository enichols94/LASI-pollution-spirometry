# LASI Pollution-Spirometry Analysis Code

R code for the reviewer-updated LASI pollution–spirometry analyses. 

This repository distributes code only. Restricted LASI, spirometry, pollution, and geographic inputs, derived participant datasets, and generated outputs must be supplied or generated locally.

## Configuration and packages

Run scripts from the repository root, each in a fresh R session. Scripts clear the workspace at startup. Set the two generic roots in `config.R`:

```r
data_dir <- "PATH/TO/INPUT_DATA"
output_dir <- "PATH/TO/OUTPUT"
```

All input and output filenames are defined in the `input_files` and `output_files` lists in `config.R`. Scripts reference those named entries; no script embeds a local directory layout. By default, input files are directly under `data_dir`; edit individual entries in `config.R` if your authorized inputs are stored elsewhere. `file.path()` joins paths, so trailing slashes are optional. Required derived-output directories are created under `output_dir`. Unedited placeholders deliberately stop execution.

Selected scripts use `data.table`, `haven`, `lubridate`, `readr`, `DescTools`, `survey`, `parameters`, `ggplot2`, `patchwork`, `ggh4x`, `gtsummary`, `writexl`, `mice`, `mitools`, `rspiro`, `splines`, `cowplot`, `effects`, `grid`, `sf`, `terra`, and `ggrepel`. 

## Run order

The numbering follows the supplied reviewer scripts.

| Script | Purpose / principal output |
| --- | --- |
| `010_data_prep.R` | Merge inputs; derive exposures, covariates, household IDs, and complete-case flag. Save `Data/spiro_pollution_with_weights_no_1month_before_pm25.rda`. |
| `011_data_prep_add_pm25_1_month.R` | Add calendar-month-before-interview PM2.5; save `Data/spiro_pollution_with_weights.rda`. |
| `020_Table1.R` | Descriptive table by median PM2.5, NO2, and ozone; export `Tables/weighted_descriptive_stats.xlsx`. |
| `030_Main_Analysis.R` | Fully adjusted single-pollutant models for FEV1, FVC, FEV1/FVC, and airflow obstruction; `Figures/Basic Plots/Main_Analysis_original.pdf`. |
| `031_Main_Analysis_pm25_1m.R` | Compare long-term PM2.5 models with/without previous-month PM2.5 adjustment on a common sample. |
| `032_Main_Analysis_MICE.R` | Imputation sensitivity, diagnostic plots, and comparison with complete-case results. |
| `033_Main_Analysis_Univariate.R` | Compare unadjusted and fully adjusted models on the complete-case sample. |
| `034_Main_Analysis_Spatial_Sensitivity.R` | Compare state, climate zone, 10-term spatial, and 15-term spatial adjustment. |
| `035_Main_Analysis_pctpred.R` | GLI Global percent-predicted and lower-limit-of-normal outcome sensitivity. |
| `036_Main_Analysis_Exclude_Movers.R` | Compare primary models with the reviewer-specified exclusion of moving codes 0–9. |
| `040_spline_regression.R` | Three-df exposure-response curves and exposure histograms; `Figures/Spline Plots/spline_exposure_response_df3.pdf`. |
| `041_spline_regression_df5.R` | Five-df spline sensitivity; `Figures/Spline Plots/spline_exposure_response_df5.pdf`. |
| `050_effect_modification.R` | Stratified associations and exposure-by-modifier Wald tests; figure and `Tables/effect_modification_pvalues.csv`. |
| `070_pollution_map_of_India.R` | 2016 PM2.5, NO2, and ozone maps; `Figures/fullpanel_map_ozone.png`. |

Run both preparation scripts before downstream analyses. After preparation, analysis scripts are independent. Mapping uses geographic inputs directly and does not load the prepared participant dataset. The intermediate and final preparation filenames differ intentionally; downstream analyses load the final filename.

## Input requirements

- Harmonized LASI input: `input_files$harmonized_lasi`. 
- Raw LASI household and individual background inputs: household cooking fuel and individual `dm016` moving information, configured as `input_files$lasi_household` and `input_files$lasi_background`.
- Supplied exposure summaries: `input_files$exposure_summaries`. Preparation uses `pm25_monthly_{1,5,10}yr`, `no2_1000m_{1,5,10}yr`, and `ozone_{1,5,10}yr`. 
- Spatial basis input: `input_files$spatial_basis`, from which preparation selects `spatialbasis` columns.
- Spirometry input: `input_files$spirometry`, including spirometry outcomes and `combined_weight`.
- Monthly PM2.5 input: `input_files$monthly_pm25`, with unique character `ID` and `PM2.5_YYYYMM` columns. January interviews select December of the previous year. Missing monthly linkage is retained as missing lagged PM2.5, so it does not remove participants from other analyses. Both models in the lag-adjustment comparison use the same participants with observed lagged PM2.5.
- Map inputs: `input_files$india_states` and companion shapefile components, plus `input_files$map_pm25`, `input_files$map_no2`, and `input_files$map_ozone`. The maps use `terra`, crop/mask all three pollutants to the state geometry, and resample NO2 to the PM2.5 grid using bilinear interpolation.
