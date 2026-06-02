###############################################################################
# Purpose: Create pollution maps
# R version: 4.3.1
###############################################################################

# Options
rm(list = ls())
cat("\014")

# File paths
lasi_dir <- "PATH/TO/H_LASI/"
paper_dir <- "PATH/TO/LASI Pollution Spirometry Paper/"
shapefile_dir <- paste0(paper_dir, "Data/India Graphs Required Files/")
pmdir <- paste0(lasi_dir, "Raw/Pollution/Environmental_Data/Data/Raw/From Data Provider/PM2.5/Annual/")
nodir <- paste0(lasi_dir, "Raw/Pollution/Environmental_Data/Data/Raw/From Data Provider/NO2/")
plot_dir <- paste0(paper_dir, "Figures/")

# Load libraries
library(dplyr)
library(ggplot2)
library(ggrepel)
library(raster)
library(sf)
library(patchwork)
library(data.table)

###############################################################################
# Prepare for mapping
###############################################################################
# Load shapefile (India states)
shp_india_state <- st_read(paste0(shapefile_dir, "shapefile/Admin2_new.shp"))
shp_india_state$name_1 <- shp_india_state$ST_NM

# Load PM2.5 and NO2 rasters (2012-2016 average), convert to data frame
raster_pm25 <- raster(paste0(shapefile_dir, "raster_pm25_2016.tif"))
raster_pm25 <- mask(raster_pm25, shp_india_state)
raster_pm25 <- crop(raster_pm25, shp_india_state)
df_pm25 <- as.data.frame(raster_pm25, xy = TRUE, na.rm = TRUE)

raster_no2 <- raster(paste0(shapefile_dir, "raster_no2_2016.tif"))
df_no2 <- as.data.frame(raster_no2, xy = TRUE, na.rm = TRUE)

# Extract centroids from shapefile, combine with shapefile, remove geometry, order by state name
df_centroids <- as.data.table(st_coordinates(st_centroid(shp_india_state)))
df_centroids <- cbind(df_centroids, shp_india_state)
df_centroids[, geometry := NULL]
df_centroids <- df_centroids[order(name_1), ]

# Rename centroids
df_centroids <- df_centroids %>%
    rename("centr_long" = "X") %>%
    rename("centr_lat" = "Y")

# Identify state label
df_centroids$name_1 <- c(
    "Andaman & Nicobar", "Andhra\nPradesh", "Arunachal Pradesh", "Assam", "Bihar",
    "Chandigarh", "Chhattisgarh", "Dadra and Nagar Haveli", "Daman and Diu", "Delhi",
    "Goa", "Gujarat", "Haryana", "Himachal Pradesh", "Jammu and\nKashmir",
    "Jharkhand", "Karnataka", "Kerala", "Lakshadweep", "Madhya Pradesh",
    "Maharashtra", "Manipur", "Meghalaya", "Mizoram", "Nagaland",
    "Odisha", "Puducherry", "Punjab", "Rajasthan", "Sikkim",
    "Tamil\nNadu", "Telangana", "Tripura", "Uttar Pradesh", "Uttarakhand",
    "West\nBengal"
)

# Identify abbreviation label
df_centroids$abbv <- c(
    "AN", "AP", "AR", "AS", "BR",
    "CH", "CG", "DH", "DD", "DL",
    "GA", "GJ", "HR", "HP", "JK",
    "JH", "KA", "KL", "LD", "MP",
    "MH", "MN", "ML", "MZ", "NL",
    "OR", "PY", "PB", "RJ", "SK",
    "TN", "TL", "TR", "UP", "UK",
    "WB"
)

# Move centroids (state label map)
# For labels that do not fit inside the state, state names are placed outside of the boundary of India.
# A line is then drawn from the state name to the central point (centroid) in each state. This code
#   moves the centroid, or moves where the line connects to the state
# A positive value for "long" moves the centroid right (East), a negative value moves the centroid left (West)
# A positive value for "lat" moves the centroid up (North), a negative value moves the centroid down (South)
df_centroids$centr_state_nudge_long <- c(
    -0.2, 0, 0, 0, 0,
    0, -0.5, 0, -1.2, 0,
    0.1, 0, -0.3, -0.7, 0,
    0, 0, 0.3, -0.2, 0,
    0, 0.35, -0.05, 0.2, 0.3,
    0, -0.2, 0, 0, 0,
    0, 0, -0.2, 0, 0.7,
    0
)

df_centroids$centr_state_nudge_lat <- c(
    1, 0, 0.7, 0, 0,
    0, -2.2, 0, 0.18, 0,
    0, 0, 0.2, 0.3, 0,
    0, 0, -1, 0.1, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, -0.2, 0, 0.1,
    0
)

# Move centroids (abbreviation label map)
df_centroids$centr_abbv_nudge_long <- c(
    -0.2, 0, 0, 0, 0,
    0, 0, 0, -1.2, 0,
    0.1, 0, 0, 0, 0,
    0, 0, 0, -0.2, 0,
    0, 0.35, -0.05, 0.2, 0.3,
    0, -0.2, 0, 0, 0,
    0, 0, -0.2, 0, 0,
    0
)

df_centroids$centr_abbv_nudge_lat <- c(
    1, 0, 0, 0, 0,
    0, 0, 0, 0.18, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0.1, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, -0.2, 0, 0,
    0
)

# Move state labels
# A positive value for "long" moves the label right (East), a negative value moves the label left (West)
# A positive value for "lat" moves the label up (North), a negative value moves the label down (South)
df_centroids$state_nudge_long <- c(
    3.5, -1.2, 0, 0.1, 0.3,
    5.3, 4, -3.5, -2.8, 6.5,
    -2, 0.5, -5.5, -5.5, 0.3,
    -0.25, 0.4, -1.8, -3.5, 0,
    -0.6, 2.5, -1, 2.5, 2.5,
    0.2, 3, 0, 0, 0,
    0, 0.2, -0.4, 0.7, 3,
    -0.2
)

df_centroids$state_nudge_lat <- c(
    0, -0.7, 1.3, 0.1, 0,
    1.5, -2.3, -2, -0.3, 0.3,
    0, 0.3, 0, 0, -0.2,
    0.4, -1.4, 0, 0, -0.5,
    0, 0, -0.9, 0, 0,
    0, 0, -0.2, 0, 1.3,
    0, 0, -1.1, -0.3, 0.5,
    -0.7
)

# Identify state labels that do not fit inside state
df_centroids$state_outside <- c(
    1, 0, 1, 0, 0,
    1, 1, 1, 1, 1,
    1, 0, 1, 1, 0,
    0, 0, 1, 1, 0,
    0, 1, 1, 1, 1,
    0, 1, 0, 0, 1,
    0, 0, 1, 0, 1,
    0
)

# Identify state labels that need colored boxes
df_centroids$state_colorbox <- c(
    1, 0, 0, 0, 0,
    1, 0, 1, 1, 1,
    0, 0, 0, 0, 0,
    0, 0, 0, 1, 0,
    0, 0, 0, 0, 0,
    0, 1, 0, 0, 0,
    0, 0, 0, 0, 0,
    0
)

# Move abbreviation labels
df_centroids$abbv_nudge_long <- c(
    -1.8, -1, 0.4, 0.25, 0.2,
    4.3, 0, -2, -3, 5.5,
    -2, 0.4, 0.01, 0.1, 0.3,
    -0.4, -0.5, -1.5, -2, 0,
    -0.7, 2, -1, 2, 2,
    0.3, 1.7, 0, 0, 1.5,
    0, 0, -1.3, 0.3, 0,
    -0.2
)

df_centroids$abbv_nudge_lat <- c(
    0, -0.7, 0.4, 0, 0,
    1, 0.4, -0.8, 0, 0.3,
    0, 0.4, 0, 0.1, -0.1,
    0, 0, 0, 0, -0.5,
    0, 0, -1, 0, 0,
    0.2, 0, 0, 0, 0,
    0, 0, -0.8, 0, 0,
    -0.7
)

# Identify abbreviation labels that do not fit inside state
df_centroids$abbv_outside <- c(
    1, 0, 0, 0, 0,
    1, 0, 1, 1, 1,
    1, 0, 0, 0, 0,
    0, 0, 1, 1, 0,
    0, 1, 1, 1, 1,
    0, 1, 0, 0, 1,
    0, 0, 1, 0, 0,
    0
)

# Identify abbreviation labels that need colored boxes
df_centroids$abbv_colorbox <- c(
    1, 0, 0, 0, 0,
    1, 0, 1, 1, 1,
    0, 0, 0, 0, 0,
    0, 0, 0, 1, 0,
    0, 0, 0, 0, 0,
    0, 1, 0, 0, 0,
    0, 0, 0, 0, 0,
    0
)

# Use a copy of the map geometry and add line breaks to improve label placement
df_shp <- shp_india_state

## Fix names to match label text
df_centroids[name_1 == "Daman and Diu", name_1 := "Daman\nand Diu"][name_1 == "Dadra and Nagar Haveli", name_1 := "Dadra and\nNagar Haveli"]
df_centroids[name_1 == "Delhi", name_1 := "NCT of Delhi"][name_1 == "Andaman & Nicobar", name_1 := "Andaman and\nNicobar Islands"]

df_shp <- df_shp %>%
    mutate(name_1 = case_when(
        name_1 == "Daman and Diu" ~ "Daman\nand Diu",
        name_1 == "Dadra and Nagar Haveli" ~ "Dadra and\nNagar Haveli",
        name_1 == "Delhi" ~ "NCT of Delhi",
        name_1 == "Andaman & Nicobar" ~ "Andaman and \nNicobar Islands",
        !name_1 %in% c("Daman and Diu", "Dadra and Nagar Haveli", "Delhi", "Andaman & Nicobar") ~ name_1
    ))

###############################################################################
# Define mapping function for state-level data (state name)
###############################################################################
india_map_name <- function(map_variable, scale_label) {
    # Calculate map-specific limits so the legend spans the variable being plotted
    value_max <- max(eval(parse(text = paste0("df_shp$", map_variable))), na.rm = TRUE)
    value_min <- min(eval(parse(text = paste0("df_shp$", map_variable))), na.rm = TRUE)

    ggplot(df_shp) +
        geom_sf(aes(fill = get(map_variable)),
            color = "black",
            size = 0.35
        ) +
        geom_text(
            data = subset(df_centroids, state_outside == 0),
            aes(
                x = centr_long,
                y = centr_lat,
                label = name_1
            ),
            size = 2.5,
            fontface = "bold",
            lineheight = 0.7,
            nudge_x = subset(df_centroids, state_outside == 0)$state_nudge_long,
            nudge_y = subset(df_centroids, state_outside == 0)$state_nudge_lat
        ) +
        geom_text_repel(
            data = subset(df_centroids, state_outside == 1 & state_colorbox == 0),
            aes(
                x = centr_long + centr_state_nudge_long,
                y = centr_lat + centr_state_nudge_lat,
                label = name_1
            ),
            size = 2.5,
            fontface = "bold",
            nudge_x = subset(df_centroids, state_outside == 1 & state_colorbox == 0)$state_nudge_long,
            nudge_y = subset(df_centroids, state_outside == 1 & state_colorbox == 0)$state_nudge_lat,
            segment.size = 0.3,
            box.padding = 0,
            max.overlaps = Inf,
            min.segment.length = 0
        ) +
        geom_label_repel(
            data = subset(df_centroids, state_outside == 1 & state_colorbox == 1),
            aes(
                x = centr_long + centr_state_nudge_long,
                y = centr_lat + centr_state_nudge_lat,
                label = name_1,
                fill = get(map_variable)
            ),
            size = 2.5,
            fontface = "bold",
            nudge_x = subset(df_centroids, state_outside == 1 & state_colorbox == 1)$state_nudge_long,
            nudge_y = subset(df_centroids, state_outside == 1 & state_colorbox == 1)$state_nudge_lat,
            segment.size = 0.3,
            box.padding = 0,
            max.overlaps = Inf,
            min.segment.length = 0
        ) +
        scale_fill_distiller(
            palette = "RdYlGn",
            direction = -1,
            limits = c(value_min, value_max),
            breaks = c(value_min, value_max),
            labels = c(paste0(sprintf("%.1f", value_min)), paste0(sprintf("%.1f", value_max))),
            guide = guide_colorbar(
                barheight = 0.5,
                ticks = FALSE,
                title.position = "top"
            ),
            na.value = "grey70"
        ) +
        labs(fill = scale_label) +
        theme_void() +
        theme(
            legend.position = "inside",
            legend.position.inside = c(0.6, 0.08),
            legend.direction = "horizontal",
            legend.title = element_text(size = 9, face = "bold"),
            legend.text = element_text(size = 7, face = "bold")
        )
}


###############################################################################
# Map PM2.5 for 2016
###############################################################################
value_max <- 150
value_min <- min(df_pm25$PM25_DIMAQ_2016)


pm25_plot <- ggplot(df_shp) +
    geom_tile(
        data = df_pm25 %>% filter(!is.na(PM25_DIMAQ_2016)),
        aes(x = x, y = y, fill = PM25_DIMAQ_2016)
    ) +
    geom_sf(
        color = "black",
        fill = "transparent",
        size = 0.35
    ) +
    geom_text(
        data = subset(df_centroids, state_outside == 0),
        aes(
            x = centr_long,
            y = centr_lat,
            label = name_1
        ),
        size = 2.5,
        fontface = "bold",
        lineheight = 0.7,
        nudge_x = subset(df_centroids, state_outside == 0)$state_nudge_long,
        nudge_y = subset(df_centroids, state_outside == 0)$state_nudge_lat
    ) +
    geom_text_repel(
        data = subset(df_centroids, state_outside == 1),
        aes(
            x = centr_long + centr_state_nudge_long,
            y = centr_lat + centr_state_nudge_lat,
            label = name_1
        ),
        size = 2.5,
        fontface = "bold",
        nudge_x = subset(df_centroids, state_outside == 1)$state_nudge_long,
        nudge_y = subset(df_centroids, state_outside == 1)$state_nudge_lat,
        segment.size = 0.3,
        box.padding = 0,
        max.overlaps = Inf,
        min.segment.length = 0
    ) +
    scale_fill_distiller(
        palette = "RdYlGn",
        direction = -1,
        limits = c(value_min, value_max),
        breaks = c(value_min, value_max),
        labels = c(paste0(round(value_min, 1)), paste0(">", value_max)),
        guide = guide_colorbar(
            barheight = 0.5,
            ticks = FALSE,
            title.position = "top"
        ),
        na.value = "grey70"
    ) +
    labs(fill = "PM2.5 (\u00b5g/m\u00b3)") +
    theme_void() +
    theme(
        legend.position = c(0.6, 0.08),
        legend.direction = "horizontal",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 7, face = "bold")
    )

###############################################################################
# Map NO2 for 2016
###############################################################################
value_max <- 12
value_min <- min(df_no2$India_NO2_2016)


no2_plot <- ggplot(df_shp) +
    geom_tile(
        data = df_no2 %>% filter(!is.na(India_NO2_2016)),
        aes(x = x, y = y, fill = India_NO2_2016)
    ) +
    geom_sf(
        color = "black",
        fill = "transparent",
        size = 0.35
    ) +
    geom_text(
        data = subset(df_centroids, state_outside == 0),
        aes(
            x = centr_long,
            y = centr_lat,
            label = name_1
        ),
        size = 2.5,
        fontface = "bold",
        lineheight = 0.7,
        nudge_x = subset(df_centroids, state_outside == 0)$state_nudge_long,
        nudge_y = subset(df_centroids, state_outside == 0)$state_nudge_lat
    ) +
    geom_text_repel(
        data = subset(df_centroids, state_outside == 1),
        aes(
            x = centr_long + centr_state_nudge_long,
            y = centr_lat + centr_state_nudge_lat,
            label = name_1
        ),
        size = 2.5,
        fontface = "bold",
        nudge_x = subset(df_centroids, state_outside == 1)$state_nudge_long,
        nudge_y = subset(df_centroids, state_outside == 1)$state_nudge_lat,
        segment.size = 0.3,
        box.padding = 0,
        max.overlaps = Inf,
        min.segment.length = 0
    ) +
    scale_fill_distiller(
        palette = "RdYlGn",
        direction = -1,
        limits = c(value_min, value_max),
        breaks = c(value_min, value_max),
        labels = c(paste0(round(value_min, 1)), paste0(">", value_max)),
        guide = guide_colorbar(
            barheight = 0.5,
            ticks = FALSE,
            title.position = "top"
        ),
        na.value = "red"
    ) +
    labs(fill = "NO2 (ppb)") +
    theme_void() +
    theme(
        legend.position = c(0.6, 0.08),
        legend.direction = "horizontal",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 7, face = "bold")
    )


# COMBINED PANEL PLOT -----------------------------------------------------

# Combine the pollutant raster maps and save the final panel
full_plot <- pm25_plot + no2_plot + plot_annotation(tag_levels = "A", tag_suffix = ".") +
    theme(plot.tag = element_text(size = 18))

ggsave(paste0(plot_dir, "fullpanel_map.png"), plot = full_plot, height = 6, width = 12)
