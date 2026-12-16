#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Road selection (problem simplification)
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

setwd("C:/Users/ROSSET/Documents/Docs/Polimi/Stats/Project")
setwd("~/Documents/Politecnico di Milano/NS/Non-Parametric-Project-SOCAT-and-GOBM")
library(data.table)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(tidyr)
library(dplyr)
library(glue)

socat <- read.csv("datasets/socat_clean.csv", header=TRUE)
gobm <- read.csv("datasets/gobm_clean.csv", header=TRUE)
lon <- read.csv("datasets/lon_grid.csv", header=TRUE)
lat <- read.csv("datasets/lat_grid.csv", header=TRUE)

all_pixels <- expand.grid(
  lon = lon[[1]],
  lat = lat[[1]]
)

# %%%%%%%%%%%%%% Continents and islands
missing_pixels <- anti_join(
  all_pixels,
  distinct(socat, lon, lat),
  by = c("lon", "lat")
)
# anti_join() removes the intersection
# in this case all_pixels \ socat 
# anti_join() returns all_pixels without a match in socat  

# %%%%%%%%%%%%%% Count the number of measure per pixel
counts <- socat %>%
  group_by(lon, lat) %>%
  summarise(n_times = n(), .groups = "drop")

# Only keep data with sufficient number of measurements
n_obs_floor <- 40
floored_counts <- counts %>%
  filter(n_times > n_obs_floor)

floored_socat <- socat %>%
  filter(
    paste(lon, lat) %in% paste(floored_counts$lon,
                               floored_counts$lat)
  )

# Map of the measurements floored
ggplot(floored_counts, aes(x = lon, y = lat, fill = n_times)) +
  geom_tile() +
  geom_tile(
    data = missing_pixels,
    aes(x = lon, y = lat),
    fill = "grey80"
  ) +
  scale_fill_viridis_c(
    name = "Number of\ntime observations"
  ) +
  coord_fixed() +
  labs(
    x = "Longitude",
    y = "Latitude",
    title = glue("Spatial distribution of fCO2 observations (only pixels with >{n_obs_floor} observations)")
  ) +
  theme_bw()

#@@@@@@@@@@@@@@@@@@@@@@@
# GET PATHS
#@@@@@@@@@@@@@@@@@@@@@@@

#@@@@@@@@@ Exploration of different paths on the data
create_pixel_path <- function(data, nodes_list) {
  
  # Convert list of paths into one dataframe
  path_df <- bind_rows(
    lapply(seq_along(nodes_list), function(i) {
      
      df <- as.data.frame(nodes_list[[i]])
      colnames(df) <- c("lon", "lat")
      
      df %>%
        mutate(
          path_id = paste0("Path ", i),
          node = seq_len(n())
        )
    })
  )
  
  # Plot
  p <- ggplot() +
    
    # All available pixels
    geom_point(
      data = data,
      aes(x = lon, y = lat),
      color = "grey75",
      size = 2
    ) +
    
    # Connected paths
    geom_path(
      data = path_df,
      aes(
        x = lon,
        y = lat,
        color = path_id,
        group = path_id
      ),
      linewidth = 1
    ) +
    
    # Path nodes
    geom_point(
      data = path_df,
      aes(
        x = lon,
        y = lat,
        color = path_id
      ),
      size = 3
    ) +
    
    # Node labels
    geom_text(
      data = path_df,
      aes(
        x = lon,
        y = lat,
        label = node,
        color = path_id
      ),
      nudge_y = 0.3,
      size = 3,
      show.legend = FALSE
    ) +
    geom_tile(
      data = missing_pixels,
      aes(x = lon, y = lat),
      fill = "grey"
    ) +
    
    coord_equal() +
    theme_minimal() +
    
    labs(
      title = "Geographical pixel paths",
      subtitle = "Grey = available pixels | Coloured lines = paths",
      x = "Longitude",
      y = "Latitude",
      color = "Transect"
    )
  
  print(p)
  
  invisible(list(
    nodes = path_df,
    plot = p
  ))
}

#@@@@@@@@@ Selection of data points
select_path_pixels <- function(data, nodes_list, width = 0.5) {
  
  point_segment_distance <- function(px, py, x1, y1, x2, y2) {
    
    dx <- x2 - x1
    dy <- y2 - y1
    
    t <- ((px - x1) * dx + (py - y1) * dy) /
      (dx^2 + dy^2)
    
    t <- max(0, min(1, t))
    
    closest_x <- x1 + t * dx
    closest_y <- y1 + t * dy
    
    distance <- sqrt((px - closest_x)^2 + (py - closest_y)^2)
    
    list(
      distance = distance,
      x = closest_x,
      y = closest_y,
      t = t
    )
  }
  
  results <- lapply(seq_along(nodes_list), function(k) {
    
    nodes <- as.matrix(nodes_list[[k]])
    
    # Length of each segment
    segment_lengths <- sqrt(
      diff(nodes[, 1])^2 + diff(nodes[, 2])^2
    )
    
    # Cumulative distance at the beginning of each segment
    cumulative_lengths <- c(0, cumsum(segment_lengths))
    
    # Calculate distance and position for each pixel
    pixel_results <- lapply(seq_len(nrow(data)), function(i) {
      
      projections <- lapply(seq_len(nrow(nodes) - 1), function(j) {
        
        point_segment_distance(
          data$lon[i], data$lat[i],
          nodes[j, 1], nodes[j, 2],
          nodes[j + 1, 1], nodes[j + 1, 2]
        )
        
      })
      
      distances <- vapply(projections, function(x) x$distance, numeric(1))
      
      # Closest segment
      j <- which.min(distances)
      
      # Position along the path
      position <- cumulative_lengths[j] +
        projections[[j]]$t * segment_lengths[j]
      
      list(
        distance = distances[j],
        position = position
      )
    })
    
    distances <- vapply(pixel_results, function(x) x$distance, numeric(1))
    positions <- vapply(pixel_results, function(x) x$position, numeric(1))
    
    # Select pixels within width
    keep <- distances <= width
    
    if (!any(keep)) {
      warning(paste("No pixels found for Path", k))
      return(NULL)
    }
    
    selected <- data[keep, ]
    
    selected$distance_to_path <- distances[keep]
    # Sort pixels according to path direction
    selected <- selected[order(positions[keep]), ]
    
    # Assign space_1D along the path
    selected$space_1D <- seq_len(nrow(selected))
    selected$path_id <- paste0("Path ", k)
    
    # Sort according to path direction
    selected <- selected[order(selected$space_1D), ]
    
    selected
  })
  
  dplyr::bind_rows(results)
}

# @@@@@@@ Define paths (by hand)
nordic_path <- matrix(
  c(
    10, 57,
    0,58.5,
    -15, 59.5,
    -25, 59.5,
    -35, 58.5,
    -42, 59,
    -47, 60,
    -50, 62,
    -53, 65,
    -55, 69
  ),
  ncol = 2,
  byrow = TRUE
)

mid_atlantic_path <- matrix(
  c(
    0, 50.5,
    -13, 49,
    -25, 47.5,
    -37, 43.5,
    -50, 37.5,
    -61, 30,
    -75, 18
  ),
  ncol = 2,
  byrow = TRUE
)

south_atlantic_path <- matrix(
  c(
    -8, 47.5,
    -25, 38.5,
    -37, 31.5,
    -62, 14.5
  ),
  ncol = 2,
  byrow = TRUE
)

american_path <- matrix(
  c(
    -51, 47.5,
    -70, 42.5,
    -75, 35,
    -80, 32,
    -80, 26,
    -87, 19.5
  ),
  ncol = 2,
  byrow = TRUE
)

nodes_list <- list(
  nordic_path,
  mid_atlantic_path,
  south_atlantic_path,
  american_path
)

# Visualize the paths
my_path <- create_pixel_path(
  data = floored_counts,
  nodes_list = nodes_list
)

# Compute the sections in the floored data
transects <- select_path_pixels(
  data = floored_counts,
  nodes_list = nodes_list,
  width = 0.52
)

# Verify the accuracy of selection
plot_path_pixels <- function(data, nodes_list, selected_pixels) {
  
  # Convert paths into one dataframe
  paths_df <- dplyr::bind_rows(
    lapply(seq_along(nodes_list), function(i) {
      
      df <- as.data.frame(nodes_list[[i]])
      colnames(df) <- c("lon", "lat")
      
      df$path_id <- paste0("Path ", i)
      
      df
    })
  )
  
  # Plot
  ggplot() +
    
    # All available pixels
    geom_point(
      data = data,
      aes(x = lon, y = lat),
      color = "grey90",
      size = 1.5
    ) +
    
    # All paths
    geom_path(
      data = paths_df,
      aes(x = lon, y = lat, color = path_id, group = path_id),
      linewidth = 1
    ) +
    
    # Selected pixels
    geom_point(
      data = selected_pixels,
      aes(x = lon, y = lat, color = path_id),
      size = 2
    ) +
    
    geom_point(
      data = paths_df,
      aes(x = lon, y = lat, color = "Nodes", group = path_id),
      size = 3
      ) +
    
    geom_tile(
      data = missing_pixels,
      aes(x = lon, y = lat),
      fill = "grey"
    ) +
    
    coord_equal() +
    theme_minimal() +
    
    labs(
      title = "Selected pixels along geographical transects",
      subtitle = "Light Grey = all pixels nb. obs>40 | Coloured = paths and selected pixels | Grey = continents + no observation",
      x = "Longitude",
      y = "Latitude",
      color = "Transect"
    )
}

plot_path_pixels(
  data = floored_counts,
  nodes_list = nodes_list,
  selected_pixels = transects
)

# Create the paths data
transects_socat <- floored_socat %>%
  inner_join(
    transects %>%
      dplyr::select(lon, lat, path_id, space_1D),
    by = c("lon", "lat")
  )

# Create the paths data counts (for visualization)
transects_socat_counts <- floored_counts %>%
  inner_join(
    transects %>%
      dplyr::select(lon, lat, path_id, space_1D),
    by = c("lon", "lat")
  )

# Final visualization
ggplot(transects_socat_counts, aes(x = lon, y = lat, fill = n_times)) +
  geom_tile() +
  geom_tile(
    data = missing_pixels,
    aes(x = lon, y = lat),
    fill = "grey80"
  ) +
  scale_fill_viridis_c(
    name = "Number of\ntime observations"
  ) +
  coord_fixed() +
  labs(
    x = "Longitude",
    y = "Latitude",
    title = "Selected paths"
  ) +
  theme_bw()


#############ZOOMED

plot_zoom_path <- function(id) {
  
  selected <- transects %>%
    filter(path_id == id)
  
  if (nrow(selected) == 0) {
    stop("No pixels found for this path.")
  }
  
  # Select the closest pixel to each 10% position
  path_labels <- selected %>%
    arrange(space_1D) %>%
    mutate(
      label = round((space_1D - min(space_1D)) /
                      (max(space_1D) - min(space_1D)), 1)
    ) %>%
    slice(
      match(
        sapply(
          seq(min(space_1D), max(space_1D), length.out = 11),
          \(x) which.min(abs(space_1D - x))
        ),
        seq_along(space_1D)
      )
    )
  
  ggplot() +
    
    # Continents / missing pixels
    geom_tile(
      data = missing_pixels,
      aes(x = lon, y = lat),
      fill = "grey80"
    ) +
    
    # Pixels used for the selected path
    geom_tile(
      data = selected,
      aes(x = lon, y = lat),
      fill = "lightblue"
    ) +
    
    # Red dots at each proportion milestone
    geom_point(
      data = path_labels,
      aes(x = lon, y = lat),
      color = "red",
      size = 2
    ) +
    
    # Proportion labels slightly above each dot
    geom_text(
      data = path_labels,
      aes(x = lon, y = lat, label = label),
      color = "red",
      size = 3,
      vjust = -0.8
    ) +
    
    coord_equal(
      xlim = range(selected$lon) + c(-3, 3),
      ylim = range(selected$lat) + c(-3, 3),
      expand = FALSE
    ) +
    
    labs(
      title = id,
      x = "Longitude",
      y = "Latitude"
    ) +
    
    theme_bw() +
    theme(
      panel.grid = element_blank()
    )
}

plot_zoom_path(id = "Path 4")


# Write it in a csv
#write.csv(transects_socat, "datasets/socat_roads.csv", row.names = FALSE)

#### apply the paths to GOBM: 
# apply also the time mask
# Ensure dates have the same format
socat$date <- as.Date(socat$date)
gobm$date <- as.Date(gobm$date)

# Extract unique SOCAT dates
socat_dates <- socat %>%
  distinct(date)

gobm_masked <- gobm %>%
  semi_join(
    socat_dates,
    by = "date"
  )

transects_gobm <- gobm_masked %>%
  inner_join(
    transects %>%
      dplyr::select(lon, lat, path_id, space_1D),
    by = c("lon", "lat")
  )

transects_gobm_counts <- transects_gobm %>%
  group_by(lon, lat, path_id, space_1D) %>%
  summarise(
    n_times = n(),
    .groups = "drop"
  )
cat("Original GOBM observations:", nrow(gobm), "\n")

cat("After temporal mask:", nrow(gobm_masked), "\n")

cat("After spatial mask:", nrow(transects_gobm), "\n")

cat("Unique dates in SOCAT:", n_distinct(socat$date), "\n")

cat("Unique dates in masked GOBM:", n_distinct(gobm_masked$date), "\n")

#write.csv(transects_gobm, "datasets/gobm_roads.csv", row.names = FALSE)

