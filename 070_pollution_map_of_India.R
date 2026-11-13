###############################################################################
# Name: Hunter Green
# Purpose: Create maps for Emma
# Version: 4.3.1
###############################################################################

# Options
rm(list = ls())
cat("\014")

# Shared generic paths and output directories.
source("config.R")

# Load libraries
library(ggplot2)
library(ggrepel)
library(sf)
library(patchwork)
library(data.table)
library(terra)

# Load survey data (prevalence/proportion by state)


###############################################################################
# Prepare for mapping
###############################################################################
# Load shapefile (India states)
shp_india_state <- st_read(input_files$india_states)
shp_india_state$name_1 <- shp_india_state$ST_NM
shp_india_state_t <- terra::vect(shp_india_state)

# Load PM2.5 and NO2 rasters (2016 average), convert to data frame
raster_pm25 <- terra::rast(input_files$map_pm25)
raster_pm25 <- mask(raster_pm25, shp_india_state_t)
raster_pm25 <- crop(raster_pm25, shp_india_state_t)
df_pm25 <- as.data.table(as.data.frame(raster_pm25, xy = TRUE, na.rm = TRUE))

raster_no2 <- terra::rast(input_files$map_no2)
raster_no2 <- crop(raster_no2, shp_india_state_t)
raster_no2 <- mask(raster_no2, shp_india_state_t)
raster_no2_plot <- resample(
  raster_no2,
  raster_pm25,
  method = "bilinear"
)
df_no2 <- as.data.table(as.data.frame(raster_no2_plot, xy = TRUE, na.rm = TRUE))

raster_o3 <- terra::rast(input_files$map_ozone)
raster_o3 <- terra::crop(raster_o3, shp_india_state_t)
raster_o3 <- terra::mask(raster_o3, shp_india_state_t)
df_o3 <- as.data.table(as.data.frame(raster_o3, xy = TRUE, na.rm = TRUE))


###############################################################################

# Extract centroids from shapefile, combine with shapefile, remove geometry, order by state name
df_centroids <- as.data.table(st_coordinates(st_centroid(shp_india_state)))
df_centroids <- cbind(df_centroids, shp_india_state)
df_centroids[, geometry := NULL]
df_centroids <- df_centroids[order(name_1),]

# Rename centroids
setnames(df_centroids, c("X", "Y"), c("centr_long", "centr_lat"))

# Identify state label
df_centroids$name_1 <- c("Andaman & Nicobar","Andhra\nPradesh","Arunachal Pradesh","Assam","Bihar",
                        "Chandigarh","Chhattisgarh","Dadra and Nagar Haveli","Daman and Diu","Delhi",
                        "Goa","Gujarat","Haryana","Himachal Pradesh","Jammu and\nKashmir",
                        "Jharkhand","Karnataka","Kerala","Lakshadweep","Madhya Pradesh",
                        "Maharashtra","Manipur","Meghalaya","Mizoram","Nagaland",
                        "Odisha","Puducherry","Punjab","Rajasthan","Sikkim",
                        "Tamil\nNadu","Telangana","Tripura","Uttar Pradesh","Uttarakhand",
                        "West\nBengal")

# Identify abbreviation label
df_centroids$abbv <- c("AN","AP","AR","AS","BR",
                       "CH","CG","DH","DD","DL",
                       "GA","GJ","HR","HP","JK",
                       "JH","KA","KL","LD","MP",
                       "MH","MN","ML","MZ","NL",
                       "OR","PY","PB","RJ","SK",
                       "TN","TL","TR","UP","UK",
                       "WB")

# Move centroids (state label map)
# For labels that do not fit inside the state, state names are place outside of the boundary of India.
# A line is then drawn from the state name to the central point (centroid) in each state. This code
#   moves the centroid, or moves where the line connects to the state
# A positive value for "long" moves the centroid right (East), a negative value moves the centroid left (West)
# A positive value for "lat" moves the centroid up (North), a negative value moves the centroid down (South)
df_centroids$centr_state_nudge_long <- c(-0.2,0,0,0,0,
                                         0,-0.5,0,-1.2,0,
                                         0.1,0,-0.3,-0.7,0,
                                         0,0,0.3,-0.2,0,
                                         0,0.35,-0.05,0.2,0.3,
                                         0,-0.2,0,0,0,
                                         0,0,-0.2,0,0.7,
                                         0)

df_centroids$centr_state_nudge_lat <- c(1,0,0.7,0,0,
                                        0,-2.2,0,0.18,0,
                                        0,0,0.2,0.3,0,
                                        0,0,-1,0.1,0,
                                        0,0,0,0,0,
                                        0,0,0,0,0,
                                        0,0,-0.2,0,0.1,
                                        0)

# Move centroids (abbreviation label map)
df_centroids$centr_abbv_nudge_long <- c(-0.2,0,0,0,0,
                                        0,0,0,-1.2,0,
                                        0.1,0,0,0,0,
                                        0,0,0,-0.2,0,
                                        0,0.35,-0.05,0.2,0.3,
                                        0,-0.2,0,0,0,
                                        0,0,-0.2,0,0,
                                        0)

df_centroids$centr_abbv_nudge_lat <- c(1,0,0,0,0,
                                       0,0,0,0.18,0,
                                       0,0,0,0,0,
                                       0,0,0,0.1,0,
                                       0,0,0,0,0,
                                       0,0,0,0,0,
                                       0,0,-0.2,0,0,
                                       0)

# Move state labels
# A positive value for "long" moves the label right (East), a negative value moves the label left (West)
# A positive value for "lat" moves the label up (North), a negative value moves the label down (South)
df_centroids$state_nudge_long <- c(3.5,-1.2,0,0.1,0.3,
                                   5.3,4,-3.5,-2.8,6.5,
                                   -2,0.5,-5.5,-5.5,0.3,
                                   -0.25,0.4,-1.8,-3.5,0,
                                   -0.6,2.5,-1,2.5,2.5,
                                   0.2,3,0,0,0,
                                   0,0.2,-0.4,0.7,3,
                                   -0.2)

df_centroids$state_nudge_lat <- c(0,-0.7,1.3,0.1,0,
                                  1.5,-2.3,-2,-0.3,0.3,
                                  0,0.3,0,0,-0.2,
                                  0.4,-1.4,0,0,-0.5,
                                  0,0,-0.9,0,0,
                                  0,0,-0.2,0,1.3,
                                  0,0,-1.1,-0.3,0.5,
                                  -0.7)

# Indentify state label that doesn't fit inside state
df_centroids$state_outside <- c(1,0,1,0,0,
                                1,1,1,1,1,
                                1,0,1,1,0,
                                0,0,1,1,0,
                                0,1,1,1,1,
                                0,1,0,0,1,
                                0,0,1,0,1,
                                0)

# Indentify state label that needs colored box
df_centroids$state_colorbox <- c(1,0,0,0,0,
                                 1,0,1,1,1,
                                 0,0,0,0,0,
                                 0,0,0,1,0,
                                 0,0,0,0,0,
                                 0,1,0,0,0,
                                 0,0,0,0,0,
                                 0)

# Move abbreviation label
df_centroids$abbv_nudge_long <- c(-1.8,-1,0.4,0.25,0.2,
                                  4.3,0,-2,-3,5.5,
                                  -2,0.4,0.01,0.1,0.3,
                                  -0.4,-0.5,-1.5,-2,0,
                                  -0.7,2,-1,2,2,
                                  0.3,1.7,0,0,1.5,
                                  0,0,-1.3,0.3,0,
                                  -0.2)

df_centroids$abbv_nudge_lat <- c(0,-0.7,0.4,0,0,
                                 1,0.4,-0.8,0,0.3,
                                 0,0.4,0,0.1,-0.1,
                                 0,0,0,0,-0.5,
                                 0,0,-1,0,0,
                                 0.2,0,0,0,0,
                                 0,0,-0.8,0,0,
                                 -0.7)

# Indentify abbreviation label that doesn't fit inside state
df_centroids$abbv_outside <- c(1,0,0,0,0,
                               1,0,1,1,1,
                               1,0,0,0,0,
                               0,0,1,1,0,
                               0,1,1,1,1,
                               0,1,0,0,1,
                               0,0,1,0,0,
                               0)

# Indentify abbreviation label that needs colored box
df_centroids$abbv_colorbox <- c(1,0,0,0,0,
                                1,0,1,1,1,
                                0,0,0,0,0,
                                0,0,0,1,0,
                                0,0,0,0,0,
                                0,1,0,0,0,
                                0,0,0,0,0,
                                0)


# Merge centroid and prevalence/proportion data


# Merge shapefile and prevalence/proportion data

df_shp <- shp_india_state

## fix names to match
df_centroids[name_1 == "Daman and Diu", name_1 := "Daman\nand Diu"][name_1 == "Dadra and Nagar Haveli", name_1 := "Dadra and\nNagar Haveli"]
df_centroids[name_1 == "Delhi", name_1 := "NCT of Delhi"][name_1 == "Andaman & Nicobar", name_1 := "Andaman and\nNicobar Islands"]

# Relabel sf attributes while preserving geometry.
state_labels <- data.table(
  old = c("Daman and Diu", "Dadra and Nagar Haveli", "Delhi", "Andaman & Nicobar"),
  new = c("Daman\nand Diu", "Dadra and\nNagar Haveli", "NCT of Delhi", "Andaman and\nNicobar Islands")
)
state_match <- match(df_shp$name_1, state_labels$old)
has_label <- !is.na(state_match)
df_shp$name_1[has_label] <- state_labels$new[state_match[has_label]]


###############################################################################
# Define mapping function for survey data (state name)
###############################################################################
india_map_name <- function(map_variable, scale_label) {

  value_max <- max(eval(parse(text = paste0("df_shp$", map_variable))), na.rm = TRUE)
  value_min <- min(eval(parse(text = paste0("df_shp$", map_variable))), na.rm = TRUE)

  ggplot(df_shp) +
    geom_sf(aes(fill = get(map_variable)),
            color = "black",
            size = 0.35) +
    geom_text(data = subset(df_centroids, state_outside == 0),
              aes(x = centr_long,
                  y = centr_lat,
                  label = name_1),
              size = 2.5,
              fontface = "bold",
              lineheight = 0.7,
              nudge_x = subset(df_centroids, state_outside == 0)$state_nudge_long,
              nudge_y = subset(df_centroids, state_outside == 0)$state_nudge_lat) +
    geom_text_repel(data = subset(df_centroids, state_outside == 1 & state_colorbox == 0),
                    aes(x = centr_long + centr_state_nudge_long,
                        y = centr_lat + centr_state_nudge_lat,
                        label = name_1),
                    size = 2.5,
                    fontface = "bold",
                    nudge_x = subset(df_centroids, state_outside == 1 & state_colorbox == 0)$state_nudge_long,
                    nudge_y = subset(df_centroids, state_outside == 1 & state_colorbox == 0)$state_nudge_lat,
                    segment.size = 0.3,
                    box.padding = 0,
                    max.overlaps = Inf,
                    min.segment.length = 0) +
    geom_label_repel(data = subset(df_centroids, state_outside == 1 & state_colorbox == 1),
                     aes(x = centr_long + centr_state_nudge_long,
                         y = centr_lat + centr_state_nudge_lat,
                         label = name_1,
                         fill = get(map_variable)),
                     size = 2.5,
                     fontface = "bold",
                     nudge_x = subset(df_centroids, state_outside == 1 & state_colorbox == 1)$state_nudge_long,
                     nudge_y = subset(df_centroids, state_outside == 1 & state_colorbox == 1)$state_nudge_lat,
                     segment.size = 0.3,
                     box.padding = 0,
                     max.overlaps = Inf,
                     min.segment.length = 0) +
    scale_fill_distiller(palette = "RdYlGn",
                         direction = -1,
                         limits = c(value_min, value_max),
                         breaks = c(value_min, value_max),
                         labels = c(paste0(sprintf("%.1f", value_min)), paste0(sprintf("%.1f", value_max))),
                         guide = guide_colorbar(barheight = 0.5,
                                                ticks = FALSE,
                                                title.position = "top"),
                         na.value = "grey70") +
    labs(fill = scale_label) +
    theme_void() +
    theme(legend.position = "inside",
          legend.position.inside = c(0.6,0.08),
          legend.direction = "horizontal",
          legend.title = element_text(size = 9, face = "bold"),
          legend.text = element_text(size = 7, face = "bold"))
}


###############################################################################
# Map PM2.5 for 2016
###############################################################################
value_max <- 150
value_min <- min(df_pm25$India_PM25_2016)


pm25_plot <- ggplot(df_shp) +
  geom_tile(data = df_pm25[!is.na(India_PM25_2016)],
            aes(x = x, y = y, fill = India_PM25_2016)) +
  geom_sf(color = "black",
          fill = "transparent",
          size = 0.35) +
  geom_text(data = subset(df_centroids, state_outside == 0),
            aes(x = centr_long,
                y = centr_lat,
                label = name_1),
            size = 2.5,
            fontface = "bold",
            lineheight = 0.7,
            nudge_x = subset(df_centroids, state_outside == 0)$state_nudge_long,
            nudge_y = subset(df_centroids, state_outside == 0)$state_nudge_lat) +
  geom_text_repel(data = subset(df_centroids, state_outside == 1),
                  aes(x = centr_long + centr_state_nudge_long,
                      y = centr_lat + centr_state_nudge_lat,
                      label = name_1),
                  size = 2.5,
                  fontface = "bold",
                  nudge_x = subset(df_centroids, state_outside == 1)$state_nudge_long,
                  nudge_y = subset(df_centroids, state_outside == 1)$state_nudge_lat,
                  segment.size = 0.3,
                  box.padding = 0,
                  max.overlaps = Inf,
                  min.segment.length = 0) +
  scale_fill_distiller(palette = "RdYlGn",
                       direction = -1,
                       limits = c(value_min, value_max),
                       breaks = c(value_min, value_max),
                       labels = c(paste0(round(value_min, 1)), paste0(">", value_max)),
                       guide = guide_colorbar(barheight = 0.5,
                                              ticks = FALSE,
                                              title.position = "top"),
                       na.value = "grey70") +
  labs(fill = expression(PM[2.5]~"(\u00b5g/m\u00b3)")) +
  theme_void() +
  theme(legend.position = c(0.6,0.08),
        legend.direction = "horizontal",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 7, face = "bold"))

###############################################################################
# Map NO2 for 2016
###############################################################################
value_max <- 12
value_min <- min(df_no2$India_NO2_2016)


no2_plot <- ggplot(df_shp) +
  geom_tile(data = df_no2[!is.na(India_NO2_2016)],
            aes(x = x, y = y, fill = India_NO2_2016)) +
  geom_sf(color = "black",
          fill = "transparent",
          size = 0.35) +
  geom_text(data = subset(df_centroids, state_outside == 0),
            aes(x = centr_long,
                y = centr_lat,
                label = name_1),
            size = 2.5,
            fontface = "bold",
            lineheight = 0.7,
            nudge_x = subset(df_centroids, state_outside == 0)$state_nudge_long,
            nudge_y = subset(df_centroids, state_outside == 0)$state_nudge_lat) +
  geom_text_repel(data = subset(df_centroids, state_outside == 1),
                  aes(x = centr_long + centr_state_nudge_long,
                      y = centr_lat + centr_state_nudge_lat,
                      label = name_1),
                  size = 2.5,
                  fontface = "bold",
                  nudge_x = subset(df_centroids, state_outside == 1)$state_nudge_long,
                  nudge_y = subset(df_centroids, state_outside == 1)$state_nudge_lat,
                  segment.size = 0.3,
                  box.padding = 0,
                  max.overlaps = Inf,
                  min.segment.length = 0) +
  scale_fill_distiller(palette = "RdYlGn",
                       direction = -1,
                       limits = c(value_min, value_max),
                       breaks = c(value_min, value_max),
                       labels = c(paste0(round(value_min, 1)), paste0(">", value_max)),
                       guide = guide_colorbar(barheight = 0.5,
                                              ticks = FALSE,
                                              title.position = "top"),
                       na.value = "red") +
  labs(fill = expression(NO[2]~"(ppb)")) +
  theme_void() +
  theme(legend.position = c(0.6,0.08),
        legend.direction = "horizontal",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 7, face = "bold"))


###############################################################################
# Map O3 for 2016
###############################################################################
value_max <- round(max(df_o3$India_Ozone_2016),1)
value_min <- round(min(df_o3$India_Ozone_2016),1)


o3_plot <- ggplot(df_shp) +
  geom_tile(data = df_o3[!is.na(India_Ozone_2016)],
            aes(x = x, y = y, fill = India_Ozone_2016)) +
  geom_sf(color = "black",
          fill = "transparent",
          size = 0.35) +
  geom_text(data = subset(df_centroids, state_outside == 0),
            aes(x = centr_long,
                y = centr_lat,
                label = name_1),
            size = 2.5,
            fontface = "bold",
            lineheight = 0.7,
            nudge_x = subset(df_centroids, state_outside == 0)$state_nudge_long,
            nudge_y = subset(df_centroids, state_outside == 0)$state_nudge_lat) +
  geom_text_repel(data = subset(df_centroids, state_outside == 1),
                  aes(x = centr_long + centr_state_nudge_long,
                      y = centr_lat + centr_state_nudge_lat,
                      label = name_1),
                  size = 2.5,
                  fontface = "bold",
                  nudge_x = subset(df_centroids, state_outside == 1)$state_nudge_long,
                  nudge_y = subset(df_centroids, state_outside == 1)$state_nudge_lat,
                  segment.size = 0.3,
                  box.padding = 0,
                  max.overlaps = Inf,
                  min.segment.length = 0) +
  scale_fill_distiller(palette = "RdYlGn",
                       direction = -1,
                       limits = c(value_min, value_max),
                       breaks = c(value_min, value_max),
                       labels = c(paste0(round(value_min, 1)), paste0(">", value_max)),
                       guide = guide_colorbar(barheight = 0.5,
                                              ticks = FALSE,
                                              title.position = "top"),
                       na.value = "red") +
  labs(fill = expression(O[3]~"(ppb)")) +
  theme_void() +
  theme(legend.position = c(0.6,0.08),
        legend.direction = "horizontal",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 7, face = "bold"))


# THREE PANEL PLOT --------------------------------------------------------

top_row <- pm25_plot + no2_plot

bottom_row <- plot_spacer() + o3_plot + plot_spacer() +
  plot_layout(widths = c(0.5, 1, 0.5))

full_plot <- (top_row / bottom_row) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = "."
  ) &
  theme(
    plot.tag = element_text(size = 18)
  )

ggsave(output_files$pollutant_map, plot = full_plot, height = 12, width = 12)
