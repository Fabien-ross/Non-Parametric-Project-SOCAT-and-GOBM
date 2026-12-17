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
PATH_INT = 1 #SELECT THE PATH TO ANALYZE
PATH_ID = glue("Path {PATH_INT}")  
MIN_NB_OBS <- 20
MAX_NA_in_a_row <- 11

plots_to_save <- list()

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@ DATA CONSTRUCTION & SELECTION @@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
create_fco2_space_time_df <- function(path_id) {
  
  df <- socat_paths %>%
    #filter(as.Date(date) >= as.Date("2006-12-31")) %>%
    #filter(as.Date(date) <= as.Date("2019-12-31")) %>%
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

max_na_run <- function(x) {
  rle(is.na(x)) |>
    (\(r) ifelse(any(r$values), max(r$lengths[r$values]), 0))()
}


fco2_space_time_df <- create_fco2_space_time_df(PATH_ID)

space_1D <- as.numeric(fco2_space_time_df$pixel)

space_1D_norm <- (space_1D - min(space_1D)) / (max(space_1D) - min(space_1D)) # Normalize time to [0,1] for numerical stability
y <- as.matrix(fco2_space_time_df[, -1]) # Original observations
n_obs <- colSums(!is.na(y)) # Number of observations per time
max_NA <- apply(y, 2, max_na_run)

# Identify good and sparse instants
good_ids <- which(
  n_obs >= MIN_NB_OBS &
    max_NA <= MAX_NA_in_a_row
)
sparse_ids <- setdiff(seq_len(ncol(y)), good_ids)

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

NA_loc_img_name <- "NA_locations"
plots_to_save[[NA_loc_img_name]] <- NA_loc_img
NA_loc_img()

############################# [NOT USED] FCO2 INTERPOLATION of NA values

# DATA
y_restricted <- y[, good_ids]
y_restricted_interpol <- apply(y[, good_ids], 2, function(x) {
  na_interpolation(x, option = "linear")
})

NA_interpol_img <- function() {
  par(mfrow=c(1,1))
  observed <- y[, good_ids][, 2]
  interpolated_idx <- is.na(observed) & !is.na(y_restricted_interpol[, 2])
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
    y_restricted_interpol[interpolated_idx, 2],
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

NA_interpol_img_name <- "NA_interpol"
plots_to_save[[NA_interpol_img_name]] <- NA_interpol_img
NA_interpol_img()
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@ GCV SPLINE FITTING @@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

nbasis_values <- seq(10, 40, by = 2)
lambda_values <- 10^seq(-9, -2, length.out = 30)

results <- expand.grid(
  nbasis = nbasis_values,
  lambda = lambda_values
)

results$mean_GCV <- NA_real_

# Fit individually because of the presence of NA values
fit_restricted_na <- function(grid_norm, y_mat, nbasis, lambda) {
  basis <- create.bspline.basis(
    rangeval = c(0, 1),
    nbasis = nbasis,
    norder = 4
  )
  fdPar_obj <- fdPar(
    fdobj = basis,
    Lfdobj = 2,
    lambda = lambda
  )
  
  n_curves <- ncol(y_mat)
  coefs_mat <- matrix(0, nrow = basis$nbasis, ncol = n_curves)
  gcv_vec <- rep(NA_real_, n_curves)
  
  for (j in seq_len(n_curves)) {
    obs_idx <- which(!is.na(y_mat[, j]))
    if (length(obs_idx) < 2) next
    
    fit_j <- smooth.basis(
      argvals = grid_norm[obs_idx],
      y = y_mat[obs_idx, j],
      fdParobj = fdPar_obj
    )
    
    coefs_mat[, j] <- as.vector(fit_j$fd$coefs)
    if (!is.null(fit_j$gcv) && length(fit_j$gcv) > 0) {
      gcv_vec[j] <- mean(fit_j$gcv, na.rm = TRUE)
    }
  }
  
  fd_obj <- fd(coef = coefs_mat, basisobj = basis)
  fitted_mat <- eval.fd(grid_norm, fd_obj, Lfd = 0)
  
  list(
    fd = fd_obj,
    fitted = fitted_mat,
    mean_gcv = mean(gcv_vec, na.rm = TRUE)
  )
}

for (i in seq_len(nrow(results))) {
  res_i <- fit_restricted_na(
    grid_norm = space_1D_norm,
    y_mat = y_restricted,
    nbasis = results$nbasis[i],
    lambda = results$lambda[i]
  )
  results$mean_GCV[i] <- res_i$mean_gcv
}

GCV_spline_fitting_img <- function() {
  filled.contour(
    x = log10(lambda_values),
    y = nbasis_values,
    z = t(matrix(
      results$mean_GCV,
      nrow = length(nbasis_values),
      ncol = length(lambda_values)
    )),
    xlab = "log10(lambda)",
    ylab = "Number of basis functions",
    main = "Mean GCV"
  )
}

GCV_spline_fitting_img_name <- "GCV_spline_fitting"
plots_to_save[[GCV_spline_fitting_img_name]] <- GCV_spline_fitting_img
GCV_spline_fitting_img()

############## Selection of the best lambda, basis and computation
best <- results[which.min(results$mean_GCV), ]
best

best_fit <- fit_restricted_na(
  grid_norm = space_1D_norm,
  y_mat = y_restricted,
  nbasis = best$nbasis,
  lambda = best$lambda
)

SP_pen <- list(fd = best_fit$fd)
fco2_splines_pen <- best_fit$fitted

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

Spline_fitting_img_name <- "Spline_fitting"
plots_to_save[[Spline_fitting_img_name]] <- Spline_fitting_img
Spline_fitting_img()
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@ FPCA @@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

fpca_splines <- pca.fd(
  fdobj = SP_pen$fd,
  nharm = 8,
  centerfns = TRUE
)

Cum_sum_fpca_img <- function() {
  plot(cumsum(fpca_splines$values)/sum(fpca_splines$values),xlab='j',ylab='CPV',ylim=c(0.4,1))
}
Cum_sum_fpca_img_name <- "Cum_sum_fpca_path"
plots_to_save[[Cum_sum_fpca_img_name]] <- Cum_sum_fpca_img
Cum_sum_fpca_img()

variance_explained <- fpca_splines$values /
  sum(fpca_splines$values)

cumulative_variance <- cumsum(variance_explained)

Components_4_fpca_img <- function() {
  par(mfrow=c(2,2))
  plot(fpca_splines$harmonics[1,],col=2,ylab='FPC1')
  plot(fpca_splines$harmonics[2,],col=2,ylab='FPC2')
  plot(fpca_splines$harmonics[3,],col=2,ylab='FPC3')
  plot(fpca_splines$harmonics[4,],col=2,ylab='FPC4')
}

Components_4_fpca_img_name <- "Components_4_fpca"
plots_to_save[[Components_4_fpca_img_name]] <- Components_4_fpca_img
Components_4_fpca_img()

Components_fpca_img <- function(c1=1, c2=2) {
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
plots_to_save[[Components_fpca_img_name]] <- Components_fpca_img
Components_fpca_img()

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@ FPCA RECONSTRUCTION & VALIDATION @@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

K <- which(cumulative_variance >= 0.95)[1]
K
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

FPCA_lambda_selection_img_name <- "FPCA_lambda_selection"
plots_to_save[[FPCA_lambda_selection_img_name]] <- FPCA_lambda_selection_img
FPCA_lambda_selection_img()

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
    col = "steelblue",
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
    col = "indianred",
    lwd = 2,
    add = TRUE
  )
  
  legend(
    "bottomright",
    legend = c("Original spline fits",
               glue("{held_out_proportion*100}% held-out reconstruction")),
    col = c("steelblue", "indianred"),
    lty = 1,
    lwd = 2,
    bty = "n"
  )

}

Evaluation_fitting_img_name <- "Evaluation_fitting_path"
plots_to_save[[Evaluation_fitting_img_name]] <- Evaluation_fitting_img
Evaluation_fitting_img()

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

Full_splines_reconstruction_img_name <- "Full_splines_reconstruction"
plots_to_save[[Full_splines_reconstruction_img_name]] <- Full_splines_reconstruction_img
Full_splines_reconstruction_img()


#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@ INTERVALS @@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@



# Estimate noise variance sigma^2 from observed residuals (fallback if ho_RMSE doesn't exist yet)
estimate_noise_var <- function(scores_mat, y_mat, mean_vec, eig_mat) {
  sq_res <- numeric()
  for (j in seq_len(ncol(y_mat))) {
    if (all(is.na(scores_mat[j, ]))) next
    obs <- which(!is.na(y_mat[, j]))
    if (length(obs) == 0) next
    pred_obs <- mean_vec[obs] + as.vector(eig_mat[obs, , drop = FALSE] %*% scores_mat[j, ])
    sq_res <- c(sq_res, (y_mat[obs, j] - pred_obs)^2)
  }
  mean(sq_res, na.rm = TRUE)
}

# Returns score vector AND score covariance matrix for curve `id` at observed indices `idx`
estimate_scores_with_cov <- function(id, idx, lambda, sigma2) {
  Eigen_obs <- Eigen_functions[idx, , drop = FALSE]
  y_centered <- y[idx, id] - mean_func[idx]
  m <- length(idx)
  
  # Match your estimate_scores() objective:
  # min_c (1/m) ||y_centered - Eigen_obs %*% c||^2 + lambda * sum(c^2 / rho)
  G_obs <- crossprod(Eigen_obs) / m
  A <- G_obs + lambda * diag(1 / rho, K)
  b <- crossprod(Eigen_obs, y_centered) / m
  scores <- as.vector(solve(A, b))
  
  # Empirical-sandwich / Bayes-motivated covariance for scores:
  # When lambda = sigma^2 / (m * ...), variance scales with sigma^2 / m
  A_inv <- solve(A)
  cov_scores <- (sigma2 / m) * (A_inv %*% G_obs %*% A_inv)
  
  list(scores = scores, cov_scores = cov_scores)
}

# Compute pointwise CIs (lower and upper matrices: grid x time)
compute_curve_ci <- function(reconstructed_mat, scores_mat, y_mat, lambda,
                             alpha = 0.05, sigma2 = NULL) {
  if (is.null(sigma2)) {
    sigma2 <- estimate_noise_var(scores_mat, y_mat, mean_func, Eigen_functions)
  }
  z_crit <- qnorm(1 - alpha / 2)
  
  n_grid <- nrow(Eigen_functions)
  n_time <- ncol(y_mat)
  
  ci_lower <- matrix(NA_real_, nrow = n_grid, ncol = n_time)
  ci_upper <- matrix(NA_real_, nrow = n_grid, ncol = n_time)
  ci_se    <- matrix(NA_real_, nrow = n_grid, ncol = n_time)
  
  for (j in seq_len(n_time)) {
    obs <- which(!is.na(y_mat[, j]))
    if (length(obs) == 0) next
    
    fit_j <- estimate_scores_with_cov(j, obs, lambda, sigma2)
    # diag(Phi %*% Cov %*% t(Phi)) = rowSums((Phi %*% Cov) * Phi)
    var_curve <- rowSums((Eigen_functions %*% fit_j$cov_scores) * Eigen_functions)
    var_curve <- pmax(var_curve, 0)
    
    se_curve <- sqrt(var_curve)
    ci_se[, j]    <- se_curve
    ci_lower[, j] <- reconstructed_mat[, j] - z_crit * se_curve
    ci_upper[, j] <- reconstructed_mat[, j] + z_crit * se_curve
  }
  
  list(lower = ci_lower, upper = ci_upper, se = ci_se, sigma2 = sigma2)
}

# Example usage after `reconstructed_curves` and `all_scores` are computed:
ci_95 <- compute_curve_ci(
  reconstructed_mat = reconstructed_curves,
  scores_mat = all_scores,
  y_mat = y,
  lambda = lambda_fpca,
  alpha = 0.05,
  sigma2 = if (exists("ho_RMSE")) ho_RMSE^2 else NULL
)

# Plot a single curve (e.g., instant t_idx) with its 95% CI ribbon
plot_single_curve_ci <- function(t_idx, ci_obj = ci_95) {
  obs <- which(!is.na(y[, t_idx]))
  ylim_rng <- range(c(ci_obj$lower[, t_idx], ci_obj$upper[, t_idx], y[obs, t_idx]), na.rm = TRUE)
  
  plot(
    space_1D_norm, reconstructed_curves[, t_idx],
    type = "l", lwd = 2, col = "steelblue",
    ylim = ylim_rng,
    xlab = "Normalized space_1D", ylab = "fCO2",
    main = glue("FPCA Reconstruction & 95% CI (Instant {t_idx})")
  )
  polygon(
    c(space_1D_norm, rev(space_1D_norm)),
    c(ci_obj$upper[, t_idx], rev(ci_obj$lower[, t_idx])),
    col = adjustcolor("steelblue", alpha.f = 0.2),
    border = NA
  )
  lines(space_1D_norm, reconstructed_curves[, t_idx], lwd = 2, col = "steelblue")
  points(space_1D_norm[obs], y[obs, t_idx], pch = 16, cex = 0.8, col = "black")
}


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
Functional_boxplot_img()

Outliergram_img <- function() {
  outliergram_splines <- outliergram(
    curves_fData,
    main = list("Splines", "Splines outliergram")
  )
}

Outliergram_img_name <- "Outliergram_path"
plots_to_save[[Outliergram_img_name]] <- Outliergram_img
Outliergram_img()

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
