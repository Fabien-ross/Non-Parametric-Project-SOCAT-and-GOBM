# Function to fit individual curves, handling NA values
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

GCV_spline_fitting <- function(
    grid_norm,
    y_mat,
    nbasis_values = seq(10, 40, by = 2),
    lambda_values = 10^seq(-9, -2, length.out = 30)
) {
  
  # Create parameter grid
  results <- expand.grid(
    nbasis = nbasis_values,
    lambda = lambda_values
  )
  
  results$mean_GCV <- NA_real_
  
  # Evaluate all parameter combinations
  for (i in seq_len(nrow(results))) {
    
    res_i <- fit_restricted_na(
      grid_norm = grid_norm,
      y_mat = y_mat,
      nbasis = results$nbasis[i],
      lambda = results$lambda[i]
    )
    
    results$mean_GCV[i] <- res_i$mean_gcv
  }
  
  # Generate GCV contour plot
  GCV_plot <- function() {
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
  
  best <- results[which.min(results$mean_GCV), ]
  
  # Return results
  list(
    results = results,
    best = best,
    plot = GCV_plot
  )
}


fit_splines_target <- function(grid_norm, y_mat, res, title) {
  
  # Fit using optimal parameters
  spl_fit <- fit_restricted_na(
    grid_norm = grid_norm,
    y_mat = y_mat,
    nbasis = res$nbasis,
    lambda = res$lambda
  )
  
  # Store penalized spline results
  SP_pen <- list(fd = spl_fit$fd)
  target_splines_pen <- spl_fit$fitted
  
  # Plotting function
  Spline_fitting_img_target <- function() {
    par(mfrow = c(1, 1))
    
    matplot(
      grid_norm,
      target_splines_pen,
      type = "l",
      lty = 1,
      xlab = title,
      ylab = "target",
      ylim = c(-250,250)
    )
  }
  
  # Return results
  return(list(
    SP_pen = SP_pen,
    target_splines_pen = target_splines_pen,
    plot = Spline_fitting_img_target
  ))
}


# Function to create a matrix with rows/columns being space/time
create_space_time_df_target <- function(data, path_id_ex) {
  
  df <- data %>%
    filter(path_id == path_id_ex) %>%
    mutate(
      date = as.Date(date),
      pixel = as.numeric(space_1D)
    ) %>%
    dplyr::select(date, pixel, target) %>%
    pivot_wider(
      names_from = date,
      values_from = target,
      names_sort = TRUE
    ) %>%
    arrange(pixel) %>%
    as.data.frame()
  
  return(df)
}

# Function to see if the the maximum nb of NAs in a row inside x
max_na_run <- function(x) {
  rle(is.na(x)) |>
    (\(r) ifelse(any(r$values), max(r$lengths[r$values]), 0))()
}