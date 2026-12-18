# Function to estimate FPCA scores (penalized OLS)
estimate_scores <- function(y, id, idx, lambda) {
  
  Eigen_functions_obs <- Eigen_functions[idx, , drop = FALSE]
  y_centered <- y[idx, id] - mean_func[idx]
  
  A <- crossprod(Eigen_functions_obs) / length(idx) + # shrinkage proportional to 1/rho
    lambda * diag(1 / rho, K)
  b <- crossprod(Eigen_functions_obs, y_centered) / length(idx)
  
  as.vector(solve(A, b))
}

tune_lambda_cv <- function(
    y,
    sparse_ids,
    mean_func,
    Eigen_functions,
    lambda_grid = 10^seq(-2, 3, length.out = 50),
    n_repeats = 20,
    validation_prop = 0.20
) {
  
  gcv_errors <- matrix(
    NA_real_,
    nrow = length(lambda_grid),
    ncol = n_repeats
  )
  
  for (r in seq_len(n_repeats)) {
    
    for (l in seq_along(lambda_grid)) {
      
      lambda <- lambda_grid[l]
      squared_errors <- numeric()
      
      for (id in sparse_ids) {
        
        idx <- which(!is.na(y[, id]))
        
        if (length(idx) < 2) next
        
        n_val <- max(1, floor(validation_prop * length(idx)))
        n_val <- min(n_val, length(idx) - 1)
        
        val_idx <- sample(idx, n_val)
        fit_idx <- setdiff(idx, val_idx)
        
        scores <- estimate_scores(y, id, fit_idx, lambda)
        
        predictions <- as.vector(
          mean_func[val_idx] +
            Eigen_functions[val_idx, , drop = FALSE] %*% scores
        )
        
        squared_errors <- c(
          squared_errors,
          (y[val_idx, id] - predictions)^2
        )
      }
      
      gcv_errors[l, r] <- if (length(squared_errors) > 0) {
        mean(squared_errors, na.rm = TRUE)
      } else {
        NA_real_
      }
    }
  }
  
  # Mean validation error for each lambda
  mean_errors <- rowMeans(gcv_errors, na.rm = TRUE)
  
  # Best lambda
  best_idx <- which.min(mean_errors)
  best_lambda <- lambda_grid[best_idx]
  
  results <- data.frame(
    lambda = lambda_grid,
    mean_error = mean_errors,
    sd_error = apply(gcv_errors, 1, sd, na.rm = TRUE)
  )
  
  return(list(
    lambda_grid = lambda_grid,
    gcv_errors = gcv_errors,
    results = results,
    best_lambda = best_lambda,
    best_error = mean_errors[best_idx]
  ))
}