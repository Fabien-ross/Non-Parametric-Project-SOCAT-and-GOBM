#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@ TIME-SERIES SPLINE TRANSFORMATION @@@@@@@@@@@@@@@@@@@@@@@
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
library(imputeTS)
library(fda)
library(plotly)

socat_paths <- read.csv("datasets/socat_roads.csv", header=TRUE)
matrix_path_1 <- read.csv("data_computed/SPACE_Path_1_minobs=50_interpol=linear_basis=39bsplines_lambda=5.18e-07_lambda_fpca=11.5.csv", header=TRUE)
matrix_path_2 <- read.csv("data_computed/SPACE_Path_2_minobs=50_interpol=linear_basis=15bsplines_lambda=2.68e-06_lambda_fpca=9.1.csv", header=TRUE)
matrix_path_3 <- read.csv("data_computed/SPACE_Path_3_minobs=50_interpol=linear_basis=15bsplines_lambda=3.73e-06_lambda_fpca=2.22.csv", header=TRUE)
matrix_path_4 <- read.csv("data_computed/SPACE_Path_4_minobs=30_interpol=linear_basis=14bsplines_lambda=1.93e-05_lambda_fpca=95.4.csv", header=TRUE)
matrix_paths <- list(
  "Path 1" = matrix_path_1,
  "Path 2" = matrix_path_2,
  "Path 3" = matrix_path_3,
  "Path 4" = matrix_path_4
)

# remove probable errors of measure
socat_paths <- socat_paths %>% filter(fco2 <= 1000 | is.na(fco2)) %>% filter(as.Date(date) >= as.Date("2004-12-31"))

create_fco2_space_time_df <- function(path_id) {
  
  df <- socat_paths %>%
    filter(as.Date(date) >= as.Date("2006-12-31")) %>%
    filter(as.Date(date) <= as.Date("2019-12-31")) %>%
    filter(.data$path_id == .env$path_id) %>%
    mutate(
      date = as.Date(date),
      pixel = space_1D
    ) %>%
    dplyr::select(date, pixel, fco2) %>%
    pivot_wider(
      names_from = pixel,
      values_from = fco2,
      names_sort = TRUE
    ) %>%
    arrange(date) %>%
    as.data.frame()
  
  return(df)
}

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@ PRE-PROCESSING @@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

PATH_ID = "Path 1"  #SELECT THE PATH TO ANALYZE

fco2_space_time_df <- create_fco2_space_time_df(PATH_ID)
observed_data <- as.matrix(fco2_space_time_df[, -1])
data <- t(matrix_paths[[PATH_ID]])

time_norm <- seq(0,1,length.out = dim(data)[1])
space_norm <- seq(0,1,length.out = dim(data)[2])


#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@ COMPARISONS (ts) @@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

matplot(
  x=time_norm,
  data,
  type = "l",
  col = "steelblue",
  lty = 1,
  lwd = 1.5,
  xlab = "Time (months)",
  ylab = "fCO2",
  main = "Time series of fco2",
  ylim = c(150, 450)
)

matpoints(
  x=time_norm,
  observed_data,
  type = "p",
  col = "indianred",
  pch = 16,
  cex = 0.6
)

legend(
  "bottomright",
  legend = c("Space fitted curves", "Observed data"),
  col = c("steelblue", "indianred"),
  lty = c(1, NA),
  pch = c(NA, 16),
  lwd = 1.5
)

############################# FCO2 INTERPOLATION of NA values (before fitting splines)

time_grid <- seq(0, 1, length.out = 200)
basis <- create.bspline.basis(
  rangeval = c(0, 1),
  nbasis = 80,
  norder = 4
)

lambda <- 1e-6
fdPar_obj <- fdPar(fdobj = basis, Lfdobj = 2, lambda = lambda)
SP_pen <- smooth.basis(time_norm, data, fdPar_obj)
fco2_splines_pen <- eval.fd(time_grid, SP_pen$fd, Lfd=0)


matplot(
  time_grid,
  fco2_splines_pen,
  type = "l",
  col = "steelblue",
  lty = 1,
  lwd = 1.5,
  xlab = "Time",
  ylab = "fCO2",
  xaxt = "n",
  ylim = c(150, 450)
)

matpoints(
  time_norm,
  observed_data,
  type = "p",
  col = "indianred",
  pch = 16,
  cex = 0.6
)

legend(
  "bottomright",
  legend = c("Time spline fitted curves", "Observed data"),
  col = c("steelblue", "indianred"),
  lty = c(1, NA),
  pch = c(NA, 16),
  lwd = 1.5
)

grid()


########################################


obs_grid <- expand.grid(
  x = time_norm,
  y = space_norm
)
obs_grid$z <- as.vector(observed_data)
obs_grid <- obs_grid[!is.na(obs_grid$z), ]# Remove missing observations

# 3D surface + observed points
p <- plot_ly() %>%
  add_surface(
    x = space_norm,
    y = time_norm,
    z = data,
    colorscale = "Blues",
    name = "Spline reconstruction",
    showscale = TRUE
  ) %>%
  add_markers(
    data = obs_grid,
    x = ~y,
    y = ~x,
    z = ~z,
    marker = list(
      color = "indianred",
      size = 3,
      opacity = 0.8
    ),
    name = "Observed fCO2"
  ) %>%
  layout(
    title = "FPCA reconstruction and observed fCO2",
    scene = list(
      xaxis = list(title = "Normalized space"),
      yaxis = list(title = "Normalized time"),
      zaxis = list(title = "fCO2")
    )
  )

htmlwidgets::saveWidget(p, "surface_plot.html")
browseURL("surface_plot.html")
