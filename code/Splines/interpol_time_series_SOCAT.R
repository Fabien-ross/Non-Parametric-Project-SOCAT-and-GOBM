#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@ INTERPOLATION & SPLINE TRANSFORMATION @@@@@@@@@@@@@@@@@@@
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

############################# PATH, VAR SELECTION | VISUALIZATION OF THE DATA
PATH_ID = "Path 1"  #SELECT THE PATH TO ANALYZE
MIN_NB_OBS <- 70    #SELECT THE PIXELS TO KEEP ON THIS PATH

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@ DATA CONSTRUCTION & SELECTION @@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
create_fco2_space_time_df <- function(path_id) {
  
  df <- socat_paths %>%
    filter(as.Date(date) >= as.Date("2006-12-31")) %>%
    filter(as.Date(date) <= as.Date("2019-12-31")) %>%
    filter(.data$path_id == .env$path_id) %>%
    mutate(
      date = as.Date(date),
      pixel = rank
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

fco2_space_time_df <- create_fco2_space_time_df(PATH_ID)

# Time variable
time <- as.numeric(
  as.Date(fco2_space_time_df$date) -
    min(as.Date(fco2_space_time_df$date))
)

min_date <- min(as.Date(fco2_space_time_df$date))
max_date <- max(as.Date(fco2_space_time_df$date))

time_norm <- (time - min(time)) / (max(time) - min(time)) # Normalize time to [0,1] for numerical stability
y <- as.matrix(fco2_space_time_df[, -1]) # Original observations
n_obs <- colSums(!is.na(y)) # Number of observations per pixel

# Identify good and sparse pixels
good_ids <- which(n_obs >= MIN_NB_OBS)
sparse_ids <- which(n_obs < MIN_NB_OBS)

cat("Total pixels:", ncol(y), "\n")
cat("Good pixels:", length(good_ids), "\n")
cat("Sparse pixels:", length(sparse_ids), "\n")

image(is.na(y[, good_ids]),
      col = c("blue", "white"),
      axes = FALSE,
      main = "NA locations",
      xlab = "Column",
      ylab = "Row")
axis(1, at = seq(0, 1, by = 0.05),
     labels = seq(0, 1, by = 0.05))
box()

par(mfrow=c(1,1))
############################# FCO2 INTERPOLATION of NA values (before fitting splines)

# DATA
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

time_grid <- seq(0, 1, length.out = 200)

basis <- create.fourier.basis(
  rangeval = c(0,1),
  nbasis = 30
)

lambda <- 1e-6
fdPar_obj <- fdPar(fdobj = basis, Lfdobj = 2, lambda = lambda)
SP_pen <- smooth.basis(time_norm, y_complete[,good_ids], fdPar_obj)
fco2_splines_pen <- eval.fd(time_grid, SP_pen$fd, Lfd=0)

date_grid <- seq(
  from = min_date,
  to = max_date,
  length.out = length(time_grid)
)

matplot(
  date_grid,
  fco2_splines_pen,
  type = "l",
  lty = 1,
  xlab = "Time",
  ylab = "fCO2",
  xaxt = "n"
)
axis.Date(1, at = pretty(date_grid, n = 15), format = "%b %Y")
grid()


par(mfrow=c(1,1))
############################# FPCA

MAX_K <- 10

fpca_splines <- pca.fd(
  fdobj = SP_pen$fd,
  nharm = MAX_K,
  centerfns = TRUE
)

plot(cumsum(fpca_splines$values)[1:35]/sum(fpca_splines$values),xlab='j',ylab='CPV',ylim=c(0.8,1))


variance_explained <- fpca_splines$values /
  sum(fpca_splines$values)

cumulative_variance <- cumsum(variance_explained)
K <- which(cumulative_variance >= 0.95)[1]

par(mfrow=c(2,2))
plot(fpca_splines$harmonics[1,],col=2,ylab='FPC1')
abline(h = 0, lty = 2)
plot(fpca_splines$harmonics[2,],col=2,ylab='FPC2')
plot(fpca_splines$harmonics[3,],col=2,ylab='FPC3')
plot(fpca_splines$harmonics[4,],col=2,ylab='FPC4')

par(mfrow=c(2,1))
media <- mean.fd(SP_pen$fd)
plot(media, lwd=2, ylim=c(250,420),ylab='fco2',main='PC1')
lines(media+fpca_splines$harmonics[1,]*sqrt(fpca_splines$values[1]), col=2)
lines(media-fpca_splines$harmonics[1,]*sqrt(fpca_splines$values[1]), col=3)

plot(media,lwd=2,ylim=c(250,420),ylab='fco2',main='PC2')
lines(media+fpca_splines$harmonics[2,]*sqrt(fpca_splines$values[2]), col=2)
lines(media-fpca_splines$harmonics[2,]*sqrt(fpca_splines$values[2]), col=3)

par(mfrow=c(2,1))
media <- mean.fd(SP_pen$fd)
plot(media, lwd=2, ylim=c(250,420),ylab='fco2',main='PC3')
lines(media+fpca_splines$harmonics[3,]*sqrt(fpca_splines$values[1]), col=2)
lines(media-fpca_splines$harmonics[3,]*sqrt(fpca_splines$values[1]), col=3)

plot(media,lwd=2,ylim=c(250,420),ylab='fco2',main='PC4')
lines(media+fpca_splines$harmonics[4,]*sqrt(fpca_splines$values[2]), col=2)
lines(media-fpca_splines$harmonics[4,]*sqrt(fpca_splines$values[2]), col=3)


par(mfrow=c(1,1))
######################

# components to remove
remove <- c() # for path 1, component 2 describes a numerical error
keep <- setdiff(1:K, remove)
K_final <- length(keep)
# Retained eigenvalues
rho <- fpca_splines$values[keep]

# FPCA regularization parameter
lambda_fpca <- 1

mean_function <- eval.fd(
  time_grid,
  fpca_splines$meanfd
)

eigenfunctions <- eval.fd(
  time_grid,
  fpca_splines$harmonics
)

# Extract retained eigenfunctions
Phi_grid <- eigenfunctions[, keep, drop = FALSE]

# Function to estimate FPCA scores
estimate_fpca_scores <- function(id) {
  
  observed <- !is.na(y[, id]) # Original observations
  t_obs <- time_norm[observed]
  y_obs <- y[observed, id]
  
  if (length(y_obs) == 0) { # If no observations, return mean curve
    return(rep(0, K_final))
  }
  
  mu_obs <- as.vector( # Mean function evaluated at observed times
    eval.fd(t_obs, fpca_splines$meanfd)
  )
  
  # Eigenfunctions evaluated at observed times
  Phi_obs <- eval.fd(
    t_obs, fpca_splines$harmonics
  )[, keep, drop = FALSE]
  
  y_centered <- y_obs - mu_obs # Center observations
  
  # Regularized least squares
  A <- crossprod(Phi_obs) / length(y_obs) +
    lambda_fpca * diag(1 / rho, K_final)
  
  b <- crossprod(Phi_obs, y_centered) /
    length(y_obs)
  
  scores <- solve(A, b)
  
  as.vector(scores)
}


# Matrix containing all reconstructed curves
reconstructed_curves <- matrix(
  NA,
  nrow = length(time_grid),
  ncol = ncol(y_complete)
)

# Matrix containing FPCA scores
all_scores <- matrix(
  NA,
  nrow = ncol(y_complete),
  ncol = K_final
)

# Reconstruct good curves using only the kept components
good_scores <- fpca_splines$scores[, keep, drop = FALSE]

reconstructed_curves[, good_ids] <-
  sweep(
    Phi_grid %*% t(good_scores),
    1, mean_function, "+"
  )

# Store scores of the good pixels
all_scores[good_ids, ] <- good_scores

# Reconstruct the sparse pixels
for (id in sparse_ids) {
  
  # Estimate scores
  scores <- estimate_fpca_scores(id)
  
  all_scores[id, ] <- scores
  
  # Reconstruct the complete curve
  reconstructed_curves[, id] <-
    as.vector(
      mean_function +
        Phi_grid %*% scores
    )
}

# Check dimensions
dim(reconstructed_curves)
dim(all_scores)


matplot(
  time_grid,
  reconstructed_curves[, sparse_ids],
  type = "l",
  lty = 1,
  col = "indianred",
  lwd = 1.5,
  xlab = "Normalized time",
  ylab = "fCO2",
  main = "FPCA reconstruction - all pixels",
  ylim=c(150,500)
)

matplot(
  time_grid,
  reconstructed_curves[, good_ids],
  type = "l",
  lty = 1,
  col = "steelblue",
  lwd = 1.5,
  add = TRUE
)

legend(
  "bottomright",
  legend = c("Good curves (original spline fits)",
             "Sparse curves (FPCA reconstruction)"),
  col = c("steelblue", "indianred"),
  lty = 1,
  lwd = 2,
  bty = "n"
)

