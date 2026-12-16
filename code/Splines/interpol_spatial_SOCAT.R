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

# remove probable errors of measure
socat_paths <- socat_paths %>%
  filter(fco2 <= 1000 | is.na(fco2))

############################# PATH, VAR SELECTION | VISUALIZATION OF THE DATA
PATH_INT = 4 #SELECT THE PATH TO ANALYZE
PATH_ID = glue("Path {PATH_INT}")  
MIN_NB_OBS <- 30    #SELECT THE PIXELS TO KEEP ON THIS PATH

plots_to_save <- list()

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
      pixel = as.numeric(space_1D)
    ) %>%
    dplyr::select(date, pixel, fco2) %>%
    pivot_wider(
      names_from = date,
      values_from = fco2,
      names_sort = TRUE
    ) %>%
    arrange(pixel) %>%
    as.data.frame()
  
  return(df)
}

fco2_space_time_df <- create_fco2_space_time_df(PATH_ID)

space_1D <- as.numeric(fco2_space_time_df$pixel)

space_1D_norm <- (space_1D - min(space_1D)) / (max(space_1D) - min(space_1D)) # Normalize time to [0,1] for numerical stability
y <- as.matrix(fco2_space_time_df[, -1]) # Original observations
n_obs <- colSums(!is.na(y)) # Number of observations per time

# Identify good and sparse pixels
good_ids <- which(n_obs >= MIN_NB_OBS)
sparse_ids <- which(n_obs < MIN_NB_OBS)

cat("Total instants:", ncol(y), "\n")
cat("Good instants:", length(good_ids), "\n")
cat("Sparse instants:", length(sparse_ids), "\n")

NA_loc_img <- function() {
  par(mfrow=c(1,1))
  image(
    is.na(y[, good_ids]),
    col = c("blue", "white"),
    axes = FALSE,
    main = "NA locations",
    xlab = "Space_1D (normalized)",
    ylab = glue("Instants ({length(good_ids)})")
  )
  axis(1, at = seq(0, 1, by = 0.05), labels = seq(0, 1, by = 0.05))
  box()
}

NA_loc_img_name <- "NA_locations_path"
plots_to_save[[NA_loc_img_name]] <- NA_loc_img
############################# FCO2 INTERPOLATION of NA values (before fitting splines)

# DATA
y_restricted <- apply(y[, good_ids], 2, function(x) {
  na_interpolation(x, option = "linear")
})
NA_interpol_img <- function() {
  par(mfrow=c(1,1))
  observed <- y[, good_ids][, 2]
  interpolated_idx <- is.na(observed) & !is.na(y_restricted[, 2])
  plot(
    space_1D,
    observed,
    type = "p",
    pch = 16,
    col = "blue",
    ylim = c(150,500),
    main = "Linear interpolation of NA values",
    xlab = "space_1D",
    ylab = "Observed values"
  )
  points(
    space_1D[interpolated_idx],
    y_restricted[interpolated_idx, 2],
    col = "red",
    pch = 16
  )
  legend(
    "topright",
    legend = c("Observed", "Interpolated"),
    col = c("blue", "red"),
    pch = 16
  )
}

NA_interpol_img_name <- "NA_interpol_path"
plots_to_save[[NA_interpol_img_name]] <- NA_interpol_img

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@ GCV SPLINE FITTING @@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

nbasis_values <- seq(6, 15, by = 1)
lambda_values <- 10^seq(-9, -2, length.out = 50)

results <- expand.grid(
  nbasis = nbasis_values,
  lambda = lambda_values
)

results$mean_GCV <- NA
for (i in seq_len(nrow(results))) {
  
  basis <- create.bspline.basis(
    rangeval = c(0, 1),
    nbasis = results$nbasis[i],
    norder = 4
  )
  
  fdPar_obj <- fdPar(
    fdobj = basis,
    Lfdobj = 2,
    lambda = results$lambda[i]
  )
  
  fit <- smooth.basis(
    space_1D_norm,
    y_restricted,
    fdPar_obj
  )
  
  results$mean_GCV[i] <- mean(fit$gcv)
}

GCV_spline_fitting_img <- function() {
  filled.contour(
    x = log10(lambda_values),
    y = nbasis_values,
    z = t(matrix(results$mean_GCV,
               nrow = length(nbasis_values),
               ncol = length(lambda_values))),
    xlab = "log10(lambda)",
    ylab = "Number of basis functions",
    main = "Mean GCV"
  )
}

GCV_spline_fitting_img_name <- "GCV_spline_fitting_path"
plots_to_save[[GCV_spline_fitting_img_name]] <- GCV_spline_fitting_img

############## Selection of the best lambda, basis and computation
best <- results[which.min(results$mean_GCV), ]
best

basis <- create.bspline.basis(
  rangeval = c(0, 1),
  nbasis = best$nbasis,
  norder = 4
)

lambda <- best$lambda
fdPar_obj <- fdPar(fdobj = basis, Lfdobj = 2, lambda = lambda)
SP_pen <- smooth.basis(space_1D_norm, y_restricted, fdPar_obj)
fco2_splines_pen <- eval.fd(space_1D_norm, SP_pen$fd, Lfd=0)

Spline_fitting_img <- function() {
  par(mfrow=c(1,1))
  matplot(
    space_1D_norm,
    fco2_splines_pen,
    type = "l",
    lty = 1,
    xlab = "Space 1D (normalized)",
    ylab = "fCO2"
  )
}

Spline_fitting_img_name <- "Spline_fitting_path"
plots_to_save[[Spline_fitting_img_name]] <- Spline_fitting_img

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@ FPCA @@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

fpca_splines <- pca.fd(
  fdobj = SP_pen$fd,
  nharm = 8,
  centerfns = TRUE
)

plot(cumsum(fpca_splines$values)/sum(fpca_splines$values),xlab='j',ylab='CPV',ylim=c(0.4,1))

variance_explained <- fpca_splines$values /
  sum(fpca_splines$values)

cumulative_variance <- cumsum(variance_explained)

Cum_sum_fpca_img <- function() {
  par(mfrow=c(2,2))
  plot(fpca_splines$harmonics[1,],col=2,ylab='FPC1')
  plot(fpca_splines$harmonics[2,],col=2,ylab='FPC2')
  plot(fpca_splines$harmonics[3,],col=2,ylab='FPC3')
  plot(fpca_splines$harmonics[4,],col=2,ylab='FPC4')
}

Cum_sum_fpca_img_name <- "Cum_sum_fpca_path"
plots_to_save[[Cum_sum_fpca_img_name]] <- Cum_sum_fpca_img

Components_fpca_img <- function(c1, c2) {
  par(
    mfrow = c(2, 1),
    mar = c(2, 4, 2, 3),  # margins: bottom, left, top, right
    oma = c(0, 0, 0, 0),
    mgp = c(2, 0.6, 0),
    xaxs = "i",
    yaxs = "i"
  )
  media <- mean.fd(SP_pen$fd)
  plot(media, lwd=2,ylab='fco2',xlab="", ylim=c(250,450), main=glue('PC{c1}'))
  lines(media+fpca_splines$harmonics[c1,]*sqrt(fpca_splines$values[c1]), col=2)
  lines(media-fpca_splines$harmonics[c1,]*sqrt(fpca_splines$values[c1]), col=3)
  
  plot(media,lwd=2,ylab='fco2',xlab="", ylim=c(250,450), main=glue('PC{c2}'))
  lines(media+fpca_splines$harmonics[c2,]*sqrt(fpca_splines$values[c2]), col=2)
  lines(media-fpca_splines$harmonics[c2,]*sqrt(fpca_splines$values[c2]), col=3)
  
}

Components_fpca_img_name <- "Components_fpca_path"
plots_to_save[[Components_fpca_img_name]] <- Components_fpca_img(1,2)

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@ FPCA RECONSTRUCTION & VALIDATION @@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

K <- which(cumulative_variance >= 0.95)[1]
keep <- 1:K

# Mean spline function and eigen functions
mean_func <- as.vector(eval.fd(space_1D_norm, fpca_splines$meanfd))
Eigen_functions <- eval.fd(
  space_1D_norm,
  fpca_splines$harmonics
)[, keep, drop = FALSE]

#eigen values
rho <- fpca_splines$values[keep] 

# Function to estimate FPCA scores (penalized OLS)
estimate_scores <- function(id, idx, lambda) {
  
  Eigen_functions_obs <- Eigen_functions[idx, , drop = FALSE]
  y_centered <- y[idx, id] - mean_func[idx]
  
  A <- crossprod(Eigen_functions_obs) / length(idx) + # shrinkage proportional to 1/rho
    lambda * diag(1 / rho, K)
  b <- crossprod(Eigen_functions_obs, y_centered) / length(idx)
  
  as.vector(solve(A, b))
}

########## Lambda cross validation
set.seed(123)

lambda_grid <- 10^seq(-2, 3, length.out = 50)
n_repeats <- 20 

gcv_errors <- matrix(
  NA,
  nrow = length(lambda_grid),
  ncol = n_repeats
)

for (r in seq_len(n_repeats)) {
  
  for (l in seq_along(lambda_grid)) {
    
    lambda <- lambda_grid[l]
    squared_errors <- numeric()
    
    for (id in sparse_ids) { # for each sparse series
      
      idx <- which(!is.na(y[, id]))
      
      n_val <- max(1, floor(0.20 * length(idx))) # split train/val (20%)
      val_idx <- sample(idx, n_val)
      fit_idx <- setdiff(idx, val_idx)
      
      scores <- estimate_scores(id, fit_idx, lambda)
      
      predictions <- as.vector(
        mean_func[val_idx] +
          Eigen_functions[val_idx, , drop = FALSE] %*% scores
      )
      
      squared_errors <- c(
        squared_errors,
        (y[val_idx, id] - predictions)^2
      )
    }
    
    gcv_errors[l, r] <- mean(squared_errors[!is.na(squared_errors)])
  }
}

# Select optimal lambda
mean_errors <- rowMeans(gcv_errors)
best_lambda <- lambda_grid[which.min(mean_errors)]
best_lambda

# Plot lambda selection
FPCA_lambda_selection_img <- function() {
  par(mfrow=c(1,1))
  
  plot(
    lambda_grid,
    mean_errors,
    log = "x",
    type = "b",
    xlab = expression(lambda),
    ylab = "Mean validation MSE",
    main = "Selection of FPCA regularization parameter"
  )

  abline(v = best_lambda, lty = 2, col = "red")
}

FPCA_lambda_selection_img_name <- "FPCA_lambda_selection_path"
plots_to_save[[FPCA_lambda_selection_img_name]] <- FPCA_lambda_selection_img

######## Evaluation of fitting quality | Focus on well observed curves
######## and ignore first interpolation

mean_function <- as.vector(
  eval.fd(space_1D_norm, fpca_splines$meanfd)
)

fitted_good_curves <- matrix(
  NA,
  nrow = length(space_1D_norm),
  ncol = ncol(y_restricted)
)
held_out_reconstructed <- matrix(
  NA,
  nrow = length(space_1D_norm),
  ncol = ncol(y_restricted)
)
good_scores <- fpca_splines$scores[, keep, drop = FALSE]
fitted_good_curves <- sweep(
  Eigen_functions %*% t(good_scores),
  1, mean_function, "+"
)

errors <- vector("list", length(y_restricted[1, ]))

held_out_proportion <- 0.3
for (i in seq_along(good_ids)) {
  
  id <- good_ids[i]
  
  set.seed(id)
  
  idx <- which(!is.na(y[, id]))
  
  n_out <- max(1, floor(held_out_proportion * length(idx))) 
  held_out_idx <- sample(idx, n_out)
  fit_idx <- setdiff(idx, held_out_idx)
  
  scores <- estimate_scores(id, fit_idx, best_lambda)

  predictions <- as.vector(
    mean_func[held_out_idx] +
      Eigen_functions[held_out_idx, , drop = FALSE] %*% scores
  )
  
  errors[[i]] <- y[held_out_idx, id] - predictions
  
  held_out_reconstructed[, i] <- as.vector(
    mean_function + Eigen_functions %*% scores
  )
}

# Overall and curve-specific RMSE
ho_RMSE <- sqrt(mean(unlist(errors)^2))

RMSE_per_curve <- sapply(
  errors,
  function(e) sqrt(mean(e^2))
)

ho_RMSE
summary(RMSE_per_curve)

Evaluation_fitting_img <- function() {
  par(mfrow=c(1,1))
  matplot(
    space_1D_norm,
    fitted_good_curves,
    type = "l",
    lty = 1,
    col = "indianred",
    lwd = 1.5,
    xlab = "Normalized space_1D",
    ylab = "fCO2",
    main = "FPCA reconstruction - each curve is an instant",
    ylim=c(150,500)
  )
  
  matplot(
    space_1D_norm,
    held_out_reconstructed,
    type = "l",
    lty = 1,
    col = "steelblue",
    lwd = 2,
    add = TRUE
  )
  
  legend(
    "bottomright",
    legend = c("Original pline fits",
               glue("{held_out_proportion*100}% held-out reconstruction")),
    col = c("steelblue", "indianred"),
    lty = 1,
    lwd = 2,
    bty = "n"
  )

}

Evaluation_fitting_img_name <- "Evaluation_fitting_path"
plots_to_save[[Evaluation_fitting_img_name]] <- Evaluation_fitting_img

########## Final reconstruction using all available observations
lambda_fpca <- best_lambda

reconstructed_curves <- matrix(
  NA,
  nrow = length(space_1D_norm),
  ncol = ncol(y)
)

all_scores <- matrix(
  NA,
  nrow = ncol(y),
  ncol = K
)

# Reconstruct good curves using original FPCA scores
good_scores <- fpca_splines$scores[, keep, drop = FALSE]
all_scores[good_ids, ] <- good_scores

reconstructed_curves[, good_ids] <- sweep(
  Eigen_functions %*% t(good_scores),
  1, mean_function, "+"
)

# Reconstruct sparse curves
for (id in sparse_ids) {
  
  observed <- which(!is.na(y[, id]))
  
  scores <- estimate_scores(id, observed, lambda_fpca)
  all_scores[id, ] <- scores
  
  reconstructed_curves[, id] <- as.vector(
    mean_function + Eigen_functions %*% scores
  )
}

Full_splines_reconstruction_img <- function() {
  par(mfrow=c(1,1))
  matplot(
    space_1D_norm,
    reconstructed_curves[, sparse_ids],
    type = "l",
    lty = 1,
    col = "indianred",
    lwd = 1.5,
    xlab = "Normalized space_1D",
    ylab = "fCO2",
    main = "FPCA reconstruction - each curve is an instant",
    ylim=c(150,500)
  )
  
  matplot(
    space_1D_norm,
    reconstructed_curves[, good_ids],
    type = "l",
    lty = 1,
    col = "steelblue",
    lwd = 2,
    add = TRUE
  )
  
  legend(
    "bottomright",
    legend = c("Original spline fits",
               "FPCA reconstruction of sparse curves"),
    col = c("steelblue", "indianred"),
    lty = 1,
    lwd = 2,
    bty = "n"
  )
}

Full_splines_reconstruction_img_name <- "Full_splines_reconstruction_path"
plots_to_save[[Full_splines_reconstruction_img_name]] <- Full_splines_reconstruction_img

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@ DEPTH MEASURE VALIDATION @@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
library(roahd)

curves_fData <- fData(
  grid = space_1D_norm,
  values = t(reconstructed_curves)
)

MEI <- MEI(reconstructed_curves)
MHI <- MHI(reconstructed_curves)

Functional_boxplot_img <- function() {
  fb_splines <- fbplot(
    curves_fData,
    main = "Functional boxplot"
  )
}

Functional_boxplot_img_name <- "Functional_boxplot_path"
plots_to_save[[Functional_boxplot_img_name]] <- Functional_boxplot_img

Outliergram_img <- function() {
  outliergram_splines <- outliergram(
    curves_fData,
    main = list("Splines", "Splines outliergram")
  )
}

Outliergram_img_name <- "Outliergram_path"
plots_to_save[[Outliergram_img_name]] <- Outliergram_img

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@ WRITE DATA & SAVE IMAGES @@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

filename_suffix <- glue(
  "Path_{PATH_INT}_minobs={MIN_NB_OBS}_",
  "interpol=linear_basis={best$nbasis}bsplines_",
  "lambda={signif(best$lambda, 3)}_",
  "lambda_fpca={signif(lambda_fpca, 3)}"
)
DATA_DIR <- "data_computed"
dir.create(
  DATA_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

filename <- glue("SPACE_{filename_suffix}.csv")
filepath <- file.path(DATA_DIR, filename)

if (!file.exists(filepath)) {
  
  write.csv(
    reconstructed_curves,
    filepath,
    row.names = FALSE
  )
  
} else {
  message("File already exists. Skipping: ", filepath)
}

IMG_DIR = glue("images/SPACE_SPLINES_analysis/{PATH_ID}")
dir.create(
  IMG_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)
for (filename in names(plots_to_save)) {
  
  filename_full <- glue("{filename}_{filename_suffix}.png")
  filepath <- file.path(IMG_DIR, filename_full)
  
  if (!file.exists(filepath)) {
    
    png(
      filename = filepath,
      width = 10,
      height = 6,
      units = "in",
      res = 300
    )
    
    tryCatch(
      plots_to_save[[filename]](),
      finally = dev.off()
    )
    
    message("Saved: ", filename)
    
  } else {
    message("Already exists, skipping: ", filename)
  }
}
