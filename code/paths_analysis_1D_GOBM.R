#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@ PATH ANALYSIS @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
setwd("C:/Users/ROSSET/Documents/Docs/Polimi/Stats/Project")
setwd("~/Documents/Politecnico di Milano/NS/Non-Parametric-Project-SOCAT-and-GOBM")

library(data.table)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(tidyr)
library(dplyr)
library(glue)
library(lubridate)

socat <- read.csv("datasets/socat_clean.csv", header=TRUE)
gobm_paths <- read.csv("datasets/socat_roads.csv", header=TRUE)
gobm_paths <- read.csv("datasets/gobm_roads.csv", header=TRUE)
names(gobm_paths)[names(gobm_paths) == "sfco2"] <- "fco2" # renam col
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
gobm_paths <- gobm_paths %>%
  filter(fco2 <= 1000 | is.na(fco2)) %>%
  filter(as.Date(date) >= as.Date("2004-12-31"))

#@@@@@@@@@@@@@@@@@ PATH, VAR SELECTION | VISUALIZATION OF THE DATA
path_id = "Path 1"
y_var <- "fco2"

#@@@ HISTOGRAM OF MEASURES
gobm_paths %>%
  filter(path_id == path_id) %>%
  count(date) %>%
  ggplot(aes(x = date, y = n)) +
  geom_col(fill = "grey50") +
  labs(
    title = glue("Number of observations per date along {path_id}"),
    x = "Date",
    y = "Number of rows"
  ) +
  theme_minimal()

#@@@ PATH SHAPES on every date
gobm_paths %>%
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

#@@@ TIME SERIES FOR EVERY PIXEL OF THE PATH

# Convert dates and identify the years
plot_data <- gobm_paths %>%
  filter(.data$path_id == .env$path_id) %>%
  mutate(date = as.Date(date))

years <- seq(
  lubridate::year(min(plot_data$date, na.rm = TRUE)),
  lubridate::year(max(plot_data$date, na.rm = TRUE))
)

seasons <- data.frame(
  xmin = as.Date(c(
    paste0(years, "-04-01"), #april to...
    paste0(years, "-10-01")  #october
  ), format = "%Y-%m-%d"),
  xmax = as.Date(c(
    paste0(years, "-10-01"),    #october to...
    paste0(years + 1, "-04-01") #april
  ), format = "%Y-%m-%d"),
  season = rep(c("Summer", "Winter"), each = length(years))
)

ggplot(plot_data, aes(
  x = date,
  y = .data[[y_var]],
  group = rank,
  color = factor(rank)
)) +
  geom_rect(
    data = seasons,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = 150,
      ymax = 500,
      fill = season
    ),
    inherit.aes = FALSE,
    alpha = 0.2
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_fill_manual(
    values = c(
      "Summer" = "lightyellow",
      "Winter" = "lightblue"
    )
  ) +
  scale_color_grey(start = 0, end = 0.95) +
  scale_x_date(
    date_breaks = "12 months",
    date_labels = "%b %Y"
  ) +
  labs(
    title = glue("GOBM time series for {y_var} along {path_id}"),
    x = "Date",
    y = y_var
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@ DATA CONSTRUCTION & SELECTION @@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
create_fco2_space_time_df <- function(path_id, k) {
  
  df <- gobm_paths %>%
    filter(as.Date(date) >= as.Date("2006-12-31")) %>%
    filter(as.Date(date) <= as.Date("2019-12-31")) %>%
    dplyr::filter(.data$path_id == .env$path_id) %>%
    dplyr::mutate(
      date = as.Date(date),
      pixel = rank
    ) %>%
    dplyr::select(date, pixel, fco2) %>%
    tidyr::pivot_wider(
      names_from = pixel,
      values_from = fco2,
      names_sort = TRUE
    ) %>%
    dplyr::arrange(date) %>%
    as.data.frame()
  
  # Keep date and pixels with more than k non-NA values
  keep <- colSums(!is.na(df[, -1, drop = FALSE])) > k
  
  df <- df[, c(TRUE, keep), drop = FALSE]
  
  return(df)
}

# Example
min_nb_obs <- 70
fco2_space_time_df <- create_fco2_space_time_df(path_id, min_nb_obs)

# Define time span as a continuum
time <- as.numeric(
  as.Date(fco2_space_time_df$date) - min(as.Date(fco2_space_time_df$date))
)

par(mfrow=c(1,1))
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@ GAM ANALYSIS (RAW DATA) @@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
library(mgcv)

GOBM_seasonal_df <- gobm_paths %>%
  filter(as.Date(date) >= as.Date("2006-12-31")) %>%
  filter(as.Date(date) <= as.Date("2019-12-31")) %>%
  dplyr::filter(.data$path_id == path_id) %>%
  dplyr::mutate(date = as.Date(date)) %>%
  dplyr::select(date, rank, fco2) %>%
  filter(rank %in% names(fco2_space_time_df))

GOBM_seasonal_df$time <- as.numeric(GOBM_seasonal_df$date - min(GOBM_seasonal_df$date)) # time index
GOBM_seasonal_df$dayofyear <- yday(GOBM_seasonal_df$date) # 1 to 366
sort(unique(GOBM_seasonal_df$rank)) # ranks that have enough measures

############################# GAM with no interactions
GOBM_gam_seasonal_raw <- gam(
  fco2 ~
    s(rank, bs = "cr", k = 4) +      # spatial dependency
    s(time, bs = "cr", k = 10) +     # time trend
    s(dayofyear, bs = "cc", k = 10), # seasonality ("cc" means "cyclic cubic splines")
  data = GOBM_seasonal_df,
  method = "REML",
  knots = list(dayofyear = c(0.5, 366.5))
)
summary(GOBM_gam_seasonal_raw)
plot(GOBM_gam_seasonal_raw, pages = 1, shade = TRUE)

############################# GAM with interactions
GOBM_gam_seasonal_raw_full <- gam(
  fco2 ~
    s(rank, bs = "cr", k = 4) +        # spatial dependency
    s(time, bs = "cr", k = 10) +       # time trend
    s(dayofyear, bs = "cc", k = 10) +  # seasonality
    ti(dayofyear, rank,                # interaction space/seasonality
       bs = c("cc", "cr"),
       k = c(10, 10)) +
    ti(time, dayofyear,                # interaction time/seasonality     
       bs = c("cr", "cc"),
       k = c(10, 10)),
  data = GOBM_seasonal_df,
  method = "REML",
  knots = list(dayofyear = c(0.5, 366.5))
)
summary(GOBM_gam_seasonal_raw_full)
plot(GOBM_gam_seasonal_raw_full, pages = 1, shade = TRUE)

par(mfrow=c(1,1))
############################# APPLICATION & PREDICTION ON DATA

# Predictions from GAM
GOBM_seasonal_df$predicted <- predict(
  GOBM_gam_seasonal_raw_full,
  newdata = GOBM_seasonal_df,
  type = "response"
)

# Calculate spatial mean for each measurement date
mean_trend <- GOBM_seasonal_df %>%
  group_by(time) %>%
  summarise(
    mean_fco2 = mean(fco2, na.rm = TRUE),
    mean_predicted = mean(predicted, na.rm = TRUE),
    .groups = "drop"
  )

### PLOT
ggplot() +
  geom_line(
    data = GOBM_seasonal_df,
    aes(x = time, y = fco2, group = rank),
    colour = "grey70",
    alpha = 0.3
  ) +
  geom_line(
    data = mean_trend,
    aes(x = time, y = mean_fco2, colour = "Spatial mean"),
    linewidth = 0.8
  ) +
  geom_line(
    data = mean_trend,
    aes(x = time, y = mean_predicted, colour = "GAM prediction"),
    linewidth = 1.2
  ) +
  scale_colour_manual(
    values = c("Spatial mean" = "black", "GAM prediction" = "red")
  ) +
  labs(
    x = "Time",
    y = expression(CO[2]~flux),
    title = "CO2 flux along the path",
    subtitle = "Grey: individual pixels",
    colour = NULL
  ) +
  ylim(200, 500) +
  theme_classic() +
  theme(
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = "white", colour = "grey80")
  )

############################# SEASONALITY & TREND EXTRACTION

# Extract the value of each term of the GAM model
term_mat <- predict(GOBM_gam_seasonal_raw_full, type = "terms")

# Calculate components
GOBM_seasonal_df$trend_only <-                         # Trend only
  coef(GOBM_gam_seasonal_raw_full)[["(Intercept)"]] +
  term_mat[, "s(time)"]

GOBM_seasonal_df$seasonality_only <-                   # Seasonality only
  coef(GOBM_gam_seasonal_raw_full)[["(Intercept)"]] +
  term_mat[, "s(dayofyear)"]

GOBM_seasonal_df$trend_and_seasonality <-              # Both trend and seasonality
  coef(GOBM_gam_seasonal_raw_full)[["(Intercept)"]] +
  term_mat[, "s(time)"] +
  term_mat[, "s(dayofyear)"]

### PLOT
plot_df <- GOBM_seasonal_df %>%
  dplyr::select(time, trend_only, seasonality_only,
                trend_and_seasonality) %>%
  pivot_longer(
    cols = -time,
    names_to = "component",
    values_to = "fco2"
  )
ggplot(plot_df, aes(x = time, y = fco2, colour = component)) +
  geom_line(aes(linewidth = component)) +
  scale_linewidth_manual(
    values = c(
      "trend_only" = 0.8,
      "seasonality_only" = 0.8,
      "trend_and_seasonality" = 1.2
    ),
    guide = "none"
  ) +
  scale_colour_manual(
    values = c(
      "trend_only" = "#2878B5",
      "seasonality_only" = "#E69F00",
      "trend_and_seasonality" = "#239B56"
    ),
    labels = c(
      "trend_only" = "Long-term trend",
      "seasonality_only" = "Seasonality",
      "trend_and_seasonality" = "Trend + seasonality"
    )
  ) +
  labs(
    x = "Time",
    y = expression(CO[2]~flux),
    colour = NULL,
    title = expression("GAM decomposition of " ~ CO[2] ~ " flux"),
    subtitle = "Estimated temporal and seasonal components"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

par(mfrow=c(1,1))
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@ SPLINE TRANSFORMATION @@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

library(imputeTS)
library(fda)
############################# FCO2 INTERPOLATION of NA values

# DATA
y <- as.matrix(fco2_space_time_df[, -1])
y_complete <- apply(y, 2, function(x) {
  na_interpolation(x, option = "spline")
})

# View interpolation for one curve
i <- 2

plot(time, y[, i],
     type = "p",
     pch = 16,
     col = "blue",
     ylim = range(y_complete, na.rm = TRUE),
     main = paste("Curve", i),
     xlab = "Time",
     ylab = "Observed values")

lines(time, y_complete[, i],
      col = "red", lwd = 2)

legend("topright",
       legend = c("Observed", "Interpolated curve"),
       col = c("blue", "red"),
       pch = c(16, NA),
       lty = c(NA, 1))

par(mfrow=c(1,1))
############################# BASIS

basis.1 <- create.fourier.basis(
  rangeval = range(time),
  nbasis = 15
)

basis.2 <- create.fourier.basis(
  rangeval = range(time),
  nbasis = as.integer(min_nb_obs/2)
)

basis.3 <- create.fourier.basis(
  rangeval = range(time),
  nbasis = min_nb_obs-1
)

par(mfrow=c(1,1))
############################# UNPENALIZED SPLINES

time_span <- 0:4717

SP_1 <- Data2fd(y = y_complete,argvals = time, basisobj = basis.1)
SP_2 <- Data2fd(y = y_complete,argvals = time, basisobj = basis.2)
SP_3 <- Data2fd(y = y_complete,argvals = time, basisobj = basis.3)

fco2_splines_1 <- eval.fd(time_span, SP_1)
fco2_splines_2 <- eval.fd(time_span, SP_2)
fco2_splines_3 <- eval.fd(time_span, SP_3)

to_plot <- fco2_splines_3
matplot(
  time_span,
  to_plot,
  type = "l",
  lty = 1,
  xlab = "Time",
  ylab = "CO2 flux",
  ylim=c(200, 500)
)

par(mfrow=c(1,1))
############################# PENALIZED SPLINES
lambda <- 1e5 # strong smoothing
fdPar_obj_1 <- fdPar(fdobj = basis.1, Lfdobj = 2, lambda = lambda)
fdPar_obj_2 <- fdPar(fdobj = basis.2, Lfdobj = 2, lambda = lambda)
fdPar_obj_3 <- fdPar(fdobj = basis.3, Lfdobj = 2, lambda = lambda)

SP_pen_1 <- smooth.basis(time, y_complete, fdPar_obj_1)
SP_pen_2 <- smooth.basis(time, y_complete, fdPar_obj_2)
SP_pen_3 <- smooth.basis(time, y_complete, fdPar_obj_3)

fco2_splines_pen_1 <- eval.fd(time_span, SP_pen_1$fd, Lfd=0)
fco2_splines_pen_2 <- eval.fd(time_span, SP_pen_2$fd, Lfd=0)
fco2_splines_pen_3 <- eval.fd(time_span, SP_pen_3$fd, Lfd=0)

to_plot_pen <- fco2_splines_pen_3
matplot(
  time_span,
  to_plot_pen,
  type = "l",
  lty = 1,
  xlab = "Time",
  ylab = "CO2 flux"
)

par(mfrow=c(1,1))
############################# VISUAL COMPARISON TO DATA
library(fields)

par(mfrow=c(2,3))
plot.fd(SP_pen_1$fd, ylim=c(200, 500))
lines(mean.fd(SP_pen_1$fd),lwd=3)

plot.fd(SP_pen_2$fd, ylim=c(200, 500))
lines(mean.fd(SP_pen_2$fd),lwd=2)

plot.fd(SP_pen_3$fd, ylim=c(200, 500))
lines(mean.fd(SP_pen_3$fd),lwd=2)

# covariance across curves at time points
image.plot(time,time,(cor(t(eval.fd(time, SP_pen_1$fd)))[1:length(time),])) 
image.plot(time,time,(cor(t(eval.fd(time, SP_pen_2$fd)))[1:length(time),]))
image.plot(time,time,(cor(t(eval.fd(time, SP_pen_3$fd)))[1:length(time),]))
theme_classic()

par(mfrow=c(1,1))
############################# FPCA
fd_chosen <- SP_pen_2$fd

fpca_splines <- pca.fd(fd_chosen,nharm=10,centerfns=TRUE)
plot(cumsum(fpca_splines$values)[1:35]/sum(fpca_splines$values),xlab='j',ylab='CPV',ylim=c(0.8,1))

par(mfrow=c(2,2))
plot(fpca_splines$harmonics[1,],col=2,ylab='FPC1',ylim=c(-0.1,0.08))
abline(h = 0, lty = 2)
plot(fpca_splines$harmonics[2,],col=2,ylab='FPC2',ylim=c(-0.1,0.08))
plot(fpca_splines$harmonics[3,],col=2,ylab='FPC3',ylim=c(-0.1,0.08))
plot(fpca_splines$harmonics[4,],col=2,ylab='FPC4',ylim=c(-0.1,0.08))

par(mfrow=c(2,1))
media <- mean.fd(fd_chosen)
plot(media,lwd=2,ylim=c(250,420),ylab='fco2',main='PC1')
lines(media+fpca_splines$harmonics[1,]*sqrt(fpca_splines$values[1]), col=2)
lines(media-fpca_splines$harmonics[1,]*sqrt(fpca_splines$values[1]), col=3)

plot(media,lwd=2,ylim=c(250,420),ylab='fco2',main='PC2')
lines(media+fpca_splines$harmonics[2,]*sqrt(fpca_splines$values[2]), col=2)
lines(media-fpca_splines$harmonics[2,]*sqrt(fpca_splines$values[2]), col=3)


par(mfrow=c(1,1))
############################# CENTERING (removes trend and seasonality)

SP_centered <- fd(
  coef = sweep(fd_chosen$coefs, 1, fpca_splines$meanfd$coefs[, 1], "-"),
  basis = fd_chosen$basis
)
centered_values <- eval.fd(time_span, SP_centered)

par(mfrow=c(1,2))
matplot(
  time_span,
  to_plot_pen,
  type = "l",
  lty = 1,
  xlab = "Time",
  ylab = "CO2 flux (centered)"
)
matplot(
  time_span,
  centered_values,
  type = "l",
  lty = 1,
  xlab = "Time",
  ylab = "CO2 flux"
)

par(mfrow=c(1,1))
############################# WARPING
library(fdacluster)

time_val <- seq(0,4717, by=10)
splines_chosen <- SP_pen_2$fd
splines_value <- eval.fd(time_val, splines_chosen, Lfd=0)

time_span_matrix <- matrix(time_val,
                           ncol = dim(splines_value)[2],
                           nrow = length(time_val))

warping_classes <- c("none", "shift", "dilation", "affine")
warp_chosen <- 4
n_clusters <- 4
withr::with_seed(4, {
  fda_warping <- fdakmeans(
    x = t(time_span_matrix),
    y = t(splines_value),
    n_clusters = n_clusters,
    warping_class = warping_classes[warp_chosen],
    metric = "pearson", # similarity computed as the cosine between the original curves
    centroid_type = "mean",
  )
})

plot(fda_warping)

############################# CLUSTER VISUALIZATION
ranks <- as.integer(dimnames(splines_value)[[2]])
clusters <- fda_warping$memberships
results_df <- data.frame(
  rank = ranks,
  cluster = clusters
)

cluster_map_df <- results_df %>%
  dplyr::select(rank, cluster) %>%
  left_join(
    gobm_paths %>% filter(path_id == .env$path_id) %>% dplyr::select(rank, lon, lat),
    by = "rank"
  ) %>%
  dplyr::select(rank, lon, lat, cluster) %>%
  distinct() %>%
  arrange(rank)

ggplot(cluster_map_df, aes(x = lon, y = lat, fill = factor(cluster))) +
  geom_tile() +
  geom_tile(
    data = missing_pixels,
    aes(x = lon, y = lat),
    fill = "orange"
  ) +
  scale_fill_viridis_d(
    name = "Cluster",
    option = "D"
  ) +
  coord_fixed() +
  labs(
    x = "Longitude",
    y = "Latitude",
    title = "Spatial distribution of clusters"
  ) +
  theme_bw()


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










