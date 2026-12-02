#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Road selection (problem simplification)
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

setwd("C:/Users/ROSSET/Documents/Docs/Polimi/Stats/Project")

library(data.table)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(tidyr)
library(dplyr)
library(glue)

socat_paths <- read.csv("datasets/socat_roads.csv", header=TRUE)
lon <- read.csv("datasets/lon_grid.csv", header=TRUE)
lat <- read.csv("datasets/lat_grid.csv", header=TRUE)

all_pixels <- expand.grid(
  lon = lon[[1]],
  lat = lat[[1]]
)

socat_paths <- socat_paths %>%
  filter(fco2 <= 1000 | is.na(fco2))

length(unique(socat_paths$date))
length(unique((socat_paths%>%
                 filter(path_id == path_id))$rank))

names(socat_paths)

path_id = "Path 1"
y_var <- "temp"

socat_paths %>%
  filter(path_id == path_id) %>%
  ggplot(aes(x = rank, y = .data[[y_var]], group = date, color = date)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_color_grey(start = 0, end = 0.95) +
  labs(
    title = glue("Spatial distribution of {y_var} along {path_id}"),
    x = "Position along transect (pixel rank)",
    y = y_var
  ) +
  theme_minimal() +
  theme(legend.position = "none")

socat_paths %>%
  filter(.data$path_id == .env$path_id) %>%
  ggplot(aes(
    x = date,
    y = .data[[y_var]],
    group = rank,
    color = factor(rank)
  )) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_color_grey(start = 0, end = 0.95) +
  labs(
    title = glue("Temporal evolution of {y_var} along {path_id}"),
    x = "Date",
    y = y_var
  ) +
  theme_minimal() +
  theme(legend.position = "none")


socat_paths %>%
  filter(path_id == path_id) %>%
  count(date) %>%
  ggplot(aes(x = date, y = n)) +
  geom_col(fill = "grey50") +
  labs(
    title = "Number of observations per date – Path 3",
    x = "Date",
    y = "Number of rows"
  ) +
  theme_minimal()
