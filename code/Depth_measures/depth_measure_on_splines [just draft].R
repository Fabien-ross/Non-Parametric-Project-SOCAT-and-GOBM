


library(data.table)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(tidyr)
library(dplyr)
library(glue)
library(lubridate)

socat <- read.csv("datasets/socat_clean.csv", header=TRUE)
socat_paths <- read.csv("datasets/socat_roads.csv", header=TRUE)
lon <- read.csv("datasets/lon_grid.csv", header=TRUE)
lat <- read.csv("datasets/lat_grid.csv", header=TRUE)

all_pixels <- expand.grid(
  lon = lon[[1]],
  lat = lat[[1]]
)
missing_pixels <- anti_join(
  all_pixels,
  distinct(socat, lon, lat),
  by = c("lon", "lat")
)

# remove probable errors of measure
socat_paths <- socat_paths %>%
  filter(fco2 <= 1000 | is.na(fco2)) %>%
  filter(as.Date(date) >= as.Date("2004-12-31"))



#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@ DEPTH MEASURES @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
library(roahd)

time_val <- seq(0,4717, by=10)
splines_chosen <- SP_pen_2$fd
splines_value <- eval.fd(time_val, splines_chosen, Lfd=0)
ranks <- as.integer(dimnames(splines_value)[[2]])

band_depth <- BD(Data = t(splines_value))
modified_band_depth <- MBD(Data = t(splines_value))

depth_summary <- data.frame(
  rank_id = ranks,
  BD = band_depth,
  MBD = modified_band_depth
)

c(
  distinct_BD = length(unique(band_depth)),
  distinct_MBD = length(unique(modified_band_depth))
)

head(depth_summary[order(-depth_summary$MBD), ], 6)

# Median curve

splines_fData <- fData(
  grid = time_val,
  values = t(splines_value)
)

# Calculate median curve using MBD
median_curve <- median_fData(
  fData = splines_fData,
  type = "MBD"
)

matplot(
  time_val,
  splines_value,
  type = "l",
  lty = 1,
  xlab = "Time",
  ylab = "CO2 flux"
)
lines(time_val, as.numeric(median_curve$values), col = "black", lwd = 3)


############################# MEI / MHI (Modified Epi/Hypograph Index)
# The time spent by the curves of the sample above/below a given curve.

MEI <- MEI(splines_value)
MHI <- MHI(splines_value)


fb_splines <- fbplot(
  splines_value,
  main = "Functional boxplot"
)

list(
  magnitude_candidates = fb_magnitude$ID_out,
  shape_candidates = fb_shape$ID_out
)

outliergram_splines <- outliergram(
  splines_fData,
  main = list("Splines", "Splines outliergram")
)