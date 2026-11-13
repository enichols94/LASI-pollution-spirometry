# All input and output paths are configured here.
# Run analysis scripts from the repository root; do not put local paths in them.
# Replace these placeholders with authorized local directories.
data_dir <- "PATH/TO/INPUT_DATA"
output_dir <- "PATH/TO/OUTPUT"

# These are example filenames, not a required private directory structure.
# Put the inputs in data_dir, or edit individual entries to their local locations.
# Keep all components of the India state shapefile together.
input_files <- list(
  harmonized_lasi = file.path(data_dir, "H_LASI.dta"),
  lasi_household = file.path(data_dir, "lasi_w1b_hh.dta"),
  lasi_background = file.path(data_dir, "lasi_w1b_ind_bm.dta"),
  exposure_summaries = file.path(data_dir, "LASI_poll_SSU.dta"),
  spatial_basis = file.path(data_dir, "lasi_exposome_combine.csv"),
  spirometry = file.path(data_dir, "processed_data_withweights.rds"),
  monthly_pm25 = file.path(data_dir, "Fully_Processed_PM2.5_India.csv"),
  india_states = file.path(data_dir, "Admin2_new.shp"),
  map_pm25 = file.path(data_dir, "India_PM25_2016.tif"),
  map_no2 = file.path(data_dir, "India_NO2_2016.tif"),
  map_ozone = file.path(data_dir, "India_Ozone_2016.tif")
)

# Shared artifacts are defined once so preparation and analysis use the same files.
output_files <- list(
  prepared_without_monthly_pm25 = file.path(output_dir, "Data", "spiro_pollution_with_weights_no_1month_before_pm25.rda"),
  prepared_data = file.path(output_dir, "Data", "spiro_pollution_with_weights.rda"),
  table1 = file.path(output_dir, "Tables", "weighted_descriptive_stats.xlsx"),
  main_analysis = file.path(output_dir, "Figures", "Basic Plots", "Main_Analysis_original.pdf"),
  monthly_pm25_sensitivity = file.path(output_dir, "Figures", "Sensitivity Plots", "Main_Analysis_1monthpm2.5.pdf"),
  imputations = file.path(output_dir, "Data", "mice_imp.rds"),
  imputation_diagnostics = file.path(output_dir, "Figures", "Sensitivity Plots", "mice_trace_plots.pdf"),
  imputation_sensitivity = file.path(output_dir, "Figures", "Sensitivity Plots", "Main_Analysis_MICE.pdf"),
  univariate_comparison = file.path(output_dir, "Figures", "Sensitivity Plots", "Main_Analysis_Univariate.pdf"),
  spatial_sensitivity = file.path(output_dir, "Figures", "Sensitivity Plots", "Main_Analysis_Spatial.pdf"),
  percent_predicted_sensitivity = file.path(output_dir, "Figures", "Sensitivity Plots", "Main_Analysis_Pctpred.pdf"),
  mover_sensitivity = file.path(output_dir, "Figures", "Sensitivity Plots", "Main_Analysis_Excluding_Movers.pdf"),
  spline_df3 = file.path(output_dir, "Figures", "Spline Plots", "spline_exposure_response_df3.pdf"),
  spline_df5 = file.path(output_dir, "Figures", "Spline Plots", "spline_exposure_response_df5.pdf"),
  effect_modification = file.path(output_dir, "Figures", "Basic Plots", "effect_modification.pdf"),
  effect_modification_pvalues = file.path(output_dir, "Tables", "effect_modification_pvalues.csv"),
  pollutant_map = file.path(output_dir, "Figures", "fullpanel_map_ozone.png")
)

# Create derived-output directories only; never create or modify input locations.
for (directory in unique(dirname(unlist(output_files, use.names = FALSE)))) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
