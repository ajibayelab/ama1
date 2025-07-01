## Plot the map image using the map_ng package
pacman::p_boot()
pacman::p_load("naijR", "ggplot2", "dplyr", "sf", "ggspatial", "ggpattern")

lagos_lga_sf<- st_sf(
  name = c("Ajeromi-Ifelodun", "Ikorodu", "Ibeju-Lekki"),
  geometry = st_sfc(
    st_polygon(list(matrix(c(3.2, 6.4, 3.3, 6.4, 3.3, 6.5, 3.2, 6.5, 3.2, 6.4), ncol=2, byrow=TRUE))),
    st_polygon(list(matrix(c(3.4, 6.5, 3.6, 6.5, 3.6, 6.6, 3.4, 6.6, 3.4, 6.5), ncol=2, byrow=TRUE))),
    st_polygon(list(matrix(c(3.7, 6.4, 3.9, 6.4, 3.9, 6.5, 3.7, 6.5, 3.7, 6.4), ncol=2, byrow=TRUE)))
  ),
  crs = 4326
)

# define target lgas for the map
target_lgas <- c("Ibeju-Lekki", "Ikorodu", "Ajeromi-Ifelodun")

# Create a data frame for coloring/patterns
lga_fill_data <- data.frame(
  LGA_Name = lagos_lga_sf$name,
  fill_category = "Other" # Default for all other LGAs
) %>%
  mutate(
    fill_category = case_when(
      LGA_Name == "Ajeromi-Ifelodun" ~ "Area 1",
      LGA_Name == "Ikorodu" ~ "Area 2", # This covers Ijede as well
      LGA_Name == "Ibeju-Lekki" ~ "Area 3",
      TRUE ~ "Other"
    )
  )

# Merge this data with the spatial data
lagos_lga_sf <- lagos_lga_sf %>%
  left_join(lga_fill_data, by = c("name" = "LGA_Name"))

# Calculate centroids for placing LGA text labels (for highlighted ones)
lga_centroids <- lagos_lga_sf %>%
  filter(name %in% target_lgas) %>%
  st_centroid() %>%
  st_coordinates() %>%
  as.data.frame() %>%
  bind_cols(lagos_lga_sf %>% filter(name %in% target_lgas) %>% select(name))

# For Ijede specifically, as it's a town within Ikorodu, its label
# might need manual placement or a custom point.
ijede_centroid <- lga_centroids %>% filter(name == "Ikorodu") %>%
  mutate(
    X = X + 0.05, # Adjust manually based on visual inspection
    Y = Y + 0.05, # Adjust manually
    name = "Ijede" # Change label for Ijede (representing Ijede Hospital location)
  )


# --- Hospital Coordinates (same as before) ---
hospitals <- data.frame(
  name = c("Ijede General Hospital", "Ajeromi General Hospital", "St. Kizito Hospital Lekki"),
  long = c(3.48, 3.29, 3.84), # Approximate longitudes
  lat = c(6.59, 6.42, 6.45)   # Approximate latitudes
)

# (Assuming lagos_lga_sf and hospitals data frames are correctly created from previous steps)

# Define colors and patterns
custom_colors <- c("Area 1" = "transparent", "Area 2" = "transparent", "Area 3" = "orange", "Other" = "transparent")
custom_patterns <- c("Area 1" = "crosshatch", "Area 2" = "crosshatch", "Area 3" = "stripe", "Other" = "none") # "none" for no pattern

ggplot(lagos_lga_sf) +
  # 1. Plot all LGAs with a light border and base fill
  geom_sf_pattern(aes(fill = fill_category, pattern = fill_category),
                  pattern_fill = "black", # Color of the pattern lines/dots
                  pattern_density = 0.01, # Adjust density if needed
                  pattern_spacing = 0.02, # Adjust spacing
                  color = "lightgrey",   # Border color for all LGAs
                  linewidth = 0.3) +
  scale_fill_manual(values = custom_colors) +
  scale_pattern_manual(values = custom_patterns) +

  # 2. Add Hospital points
  geom_point(data = hospitals, aes(x = long, y = lat), color = "forestgreen", size = 2, shape = 16) +

  # 3. Add Hospital text labels (adjust positions manually if needed)
  geom_text(data = hospitals %>% filter(name == "Ajeromi General Hospital"),
            aes(x = long, y = lat, label = "Ajeromi General Hospital"),
            hjust = 0, vjust = 1.5, size = 2.5, fontface = "bold") +
  geom_text(data = hospitals %>% filter(name == "Ijede General Hospital"),
            aes(x = long, y = lat, label = "Ijede General Hospital"),
            hjust = 0, vjust = 1.5, size = 2.5, fontface = "bold") +
  geom_text(data = hospitals %>% filter(name == "St. Kizito Hospital Lekki"),
            aes(x = long, y = lat, label = "St. Kizito Hospital Lekki"),
            hjust = 0, vjust = 1.5, size = 2.5, fontface = "bold") +

  # 4. Add LGA text labels for the specific highlighted areas (Ibeju-Lekki is the only one in the original map)
  geom_text(data = lga_centroids %>% filter(name == "Ibeju-Lekki"),
            aes(x = X, y = Y, label = "Ibeju-Lekki"),
            hjust = 0.5, vjust = 0.5, size = 3, fontface = "bold", color = "black") +

  # 5. Add scale bar and north arrow
  annotation_scale(location = "bl", style = "ticks",
                   pad_x = unit(0.5, "cm"), pad_y = unit(0.5, "cm")) +
  annotation_north_arrow(location = "tr", which_north = "true",
                         pad_x = unit(0.2, "cm"), pad_y = unit(0.2, "cm"),
                         height = unit(1, "cm"), width = unit(1, "cm"),
                         style = north_arrow_fancy_orienteering) +

  # 6. Customize map appearance
  labs(
    title = "",
    x = "Longitude",
    y = "Latitude"
  ) +
  coord_sf(crs = 4326) +
  theme_minimal() +
  theme(
    panel.grid.major = element_line(color = "gray", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 7),
    axis.title = element_blank(),
    legend.position = "none",
    plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
  ) +
  # Set specific axis breaks and labels as seen in the original map
  scale_x_continuous(breaks = seq(2.5, 4.1, by = 0.1),
                     labels = paste0(seq(2.5, 4.1, by = 0.1), "\u00B0E"),
                     expand = c(0,0)) +
  scale_y_continuous(breaks = seq(6.2, 6.7, by = 0.1),
                     labels = paste0(seq(6.2, 6.7, by = 0.1), "\u00B0N"),
                     expand = c(0,0))

# define the LGAs we are interested in
# my_lga_data <- data.frame(
#   lga_name = c("Ibeju-Lekki", "Ikorodu", "Ajeromi-Ifelodun"), 
#   status = c("Developing", "Established", "Dense"),
#   value=c(1,2,3)
# )
# map_ng(region=lgas("Lagos"), title="Lagos State", show.text=T)
