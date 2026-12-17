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
  filter(fco2 <= 1000 | is.na(fco2))

############################# PATH, VAR SELECTION | VISUALIZATION OF THE DATA
PATH_ID = "Path 1"  #SELECT THE PATH TO ANALYZE
MIN_NB_OBS <- 0    #SELECT THE PIXELS TO KEEP ON THIS PATH

#@@@ HISTOGRAM OF MEASURES

socat_paths %>%
  filter(path_id == PATH_ID) %>%
  filter(as.Date(date) >= as.Date("2008-05-30")) %>%
  filter(as.Date(date) <= as.Date("2020-03-31")) %>%
  mutate(date = as.Date(date)) %>%
  count(date) %>%
  ggplot(aes(x = date, y = n)) +
  geom_col(fill = "grey50") +
  scale_x_date(
    date_breaks = "6 month",
    date_labels = "%b %Y"
  ) +
  labs(
    title = glue("Number of observations per date along {PATH_ID}"),
    x = NULL,
    y = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )+
  geom_vline(
    xintercept = as.Date("2006-12-31"),
    color = "red",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = as.Date("2019-12-31"),
    color = "red",
    linetype = "dashed",
    linewidth = 0.8
  )

#@@@ PATH SHAPES on every date
y_var <- "fco2" #possible to choose temperature

socat_paths %>%
  filter(path_id == PATH_ID) %>%
  ggplot(aes(x = space_1D, y = .data[[y_var]], group = date, color = date)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_color_grey(start = 0, end = 0.95) +
  labs(
    title = glue("Spatial distribution of {y_var} along {PATH_ID}"),
    x = "Position along the path (pixel space_1D)",
    y = y_var
  ) +
  theme_minimal() +
  theme(legend.position = "none")

############################# TIME SERIES FOR EVERY PIXEL OF THE PATH

# Convert dates and identify the years
plot_data <- socat_paths %>%
  filter(as.Date(date) >= as.Date("2008-05-30")) %>%
  filter(as.Date(date) <= as.Date("2020-03-31")) %>%
  filter(.data$path_id == .env$PATH_ID) %>%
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
  group = space_1D,
  color = factor(space_1D)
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
    title = glue("SOCAT time series for {y_var} along {PATH_ID}"),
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
  
  df <- socat_paths %>%
    filter(as.Date(date) >= as.Date("2006-12-31")) %>%
    filter(as.Date(date) <= as.Date("2019-12-31")) %>%
    dplyr::filter(.data$path_id == .env$path_id) %>%
    dplyr::mutate(
      date = as.Date(date),
      pixel = space_1D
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

fco2_space_time_df <- create_fco2_space_time_df(PATH_ID, MIN_NB_OBS)

# Define time span as a continuum
time <- as.numeric(
  as.Date(fco2_space_time_df$date) - min(as.Date(fco2_space_time_df$date))
)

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
  nbasis = as.integer(MIN_NB_OBS/2)
)

basis.3 <- create.fourier.basis(
  rangeval = range(time),
  nbasis = MIN_NB_OBS-1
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
  ylab = "fCO2",
  title = "Bspline fitting"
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
space_1Ds <- as.integer(dimnames(splines_value)[[2]])
clusters <- fda_warping$memberships
results_df <- data.frame(
  space_1D = space_1Ds,
  cluster = clusters
)

cluster_map_df <- results_df %>%
  dplyr::select(space_1D, cluster) %>%
  left_join(
    socat_paths %>% filter(path_id == .env$PATH_ID) %>% dplyr::select(space_1D, lon, lat),
    by = "space_1D"
  ) %>%
  dplyr::select(space_1D, lon, lat, cluster) %>%
  distinct() %>%
  arrange(space_1D)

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













