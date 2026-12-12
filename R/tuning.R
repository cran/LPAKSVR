#' Candidate phase vectors for LPAK tuning
#'
#' @param p Number of lags.
#'
#' @return A list of five phase vectors built from frequencies 0.5, 1, 1.5,
#'   (0.5, 1) and (0.5, 1, 1.5).
#' @examples
#' length(make_omega_candidates(12))
#' @export
make_omega_candidates <- function(p) {
  list(
    make_omega(p, c(0.5)),
    make_omega(p, c(1.0)),
    make_omega(p, c(1.5)),
    make_omega(p, c(0.5, 1.0)),
    make_omega(p, c(0.5, 1.0, 1.5))
  )
}

#' Default tuning grids
#'
#' All kernels share the same `C`, `epsilon` and `gamma` values. `epsilon` is in
#' standardised target units. LPAK additionally tunes `kappa`, `rho` and the
#' phase vector (`omega_id`).
#'
#' @param n_omega Number of phase-vector candidates for LPAK.
#'
#' @return A named list of data frames, one per kernel.
#' @examples
#' sapply(make_grids(5), nrow)
#' @export
make_grids <- function(n_omega = 5) {

  C_grid     <- c(1, 10, 100)
  eps_grid   <- c(0.05, 0.1, 0.3)
  gamma_grid <- c(0.01, 0.05, 0.1, 0.5)

  list(
    linear = expand.grid(C = C_grid, epsilon = eps_grid),

    polynomial = expand.grid(C = C_grid, epsilon = eps_grid,
                             gamma = gamma_grid, degree = c(2, 3),
                             coef0 = 1),

    rbf = expand.grid(C = C_grid, epsilon = eps_grid, gamma = gamma_grid),

    laplacian = expand.grid(C = C_grid, epsilon = eps_grid,
                            gamma = gamma_grid),

    lpak = expand.grid(C = C_grid, epsilon = eps_grid, gamma = gamma_grid,
                       kappa = c(0, 0.3), rho = c(0.25, 0.75),
                       omega_id = seq_len(n_omega))
  )
}

# Turn one row of a grid / tuning table into a kernel parameter list
config_to_pars <- function(kernel, config, omega_candidates = NULL) {

  switch(
    kernel,
    linear     = list(),
    polynomial = list(gamma  = as.numeric(config$gamma),
                      coef0  = as.numeric(config$coef0),
                      degree = as.integer(config$degree)),
    rbf        = ,
    laplacian  = list(gamma = as.numeric(config$gamma)),
    lpak       = list(kappa = as.numeric(config$kappa),
                      rho   = as.numeric(config$rho),
                      gamma = as.numeric(config$gamma),
                      omega = omega_candidates[[as.integer(config$omega_id)]]),
    stop("Unknown kernel.")
  )
}

#' Tune a kernel SVR by rolling-origin validation
#'
#' Uses expanding-window validation: the first half of the data is the initial
#' training window and the remainder is split into `n_folds` consecutive
#' validation blocks. Predictors are re-scaled within each fold. If the grid has
#' more than `max_configs` rows, a random subset of that size is evaluated, so
#' every kernel gets the same tuning budget. Note that sampling calls
#' [set.seed()] with `seed`.
#'
#' @param X Numeric matrix of (unscaled) predictors in time order.
#' @param y Numeric target vector in time order.
#' @param kernel Kernel name, see [kernel_matrix()].
#' @param grid Data frame of configurations (see [make_grids()]).
#' @param omega_candidates List of phase vectors, needed for `"lpak"`.
#' @param n_folds Number of validation blocks.
#' @param max_configs Maximum number of configurations to evaluate.
#' @param seed Seed for the configuration subsample.
#' @param n_cores Number of cores (forking; ignored on Windows).
#' @param verbose Print progress?
#'
#' @return A data frame of configurations with mean validation `RMSE`, sorted
#'   from best to worst.
#' @examples
#' \donttest{
#' set.seed(1)
#' X <- matrix(rnorm(300 * 3), 300, 3)
#' y <- X[, 1] - 0.5 * X[, 2] + rnorm(300, sd = 0.3)
#' tune_kernel_svr(X, y, "rbf", make_grids()$rbf, max_configs = 4,
#'                 n_folds = 2, verbose = FALSE)
#' }
#' @export
tune_kernel_svr <- function(X, y, kernel, grid,
                            omega_candidates = NULL,
                            n_folds = 3, max_configs = 30,
                            seed = 1, n_cores = 1, verbose = TRUE) {

  X <- as.matrix(X)
  n <- nrow(X)

  if (kernel == "lpak" && is.null(omega_candidates)) {
    stop("`omega_candidates` is required for the LPAK kernel.")
  }

  # Equal tuning effort: random subset if the grid is larger than the budget
  if (nrow(grid) > max_configs) {
    set.seed(seed)
    grid <- grid[sample(nrow(grid), max_configs), , drop = FALSE]
  }
  rownames(grid) <- NULL

  start <- floor(0.5 * n)
  block <- floor((n - start) / n_folds)
  if (block < 5) stop("Validation blocks too small; reduce n_folds.")

  eval_config <- function(i) {

    config <- grid[i, , drop = FALSE]
    pars   <- config_to_pars(kernel, config, omega_candidates)

    fold_rmse <- numeric(n_folds)

    for (f in seq_len(n_folds)) {

      tr_end <- start + (f - 1) * block
      tr <- seq_len(tr_end)
      va <- (tr_end + 1):(tr_end + block)

      sc <- scale_data(X[tr, , drop = FALSE], X[va, , drop = FALSE])

      model <- fit_kernel_svr(sc$train, y[tr], kernel, pars,
                              C = as.numeric(config$C),
                              epsilon = as.numeric(config$epsilon))

      pred <- predict(model, sc$test)
      fold_rmse[f] <- sqrt(mean((y[va] - pred)^2))
    }

    mean(fold_rmse)
  }

  safe_eval <- function(i) {
    tryCatch(
      eval_config(i),
      error = function(e) {
        message("  Config ", i, " (", kernel, ") failed: ", conditionMessage(e))
        Inf
      }
    )
  }

  idx <- seq_len(nrow(grid))

  rmse_vec <- if (n_cores > 1 && .Platform$OS.type != "windows") {
    unlist(mclapply(idx, safe_eval, mc.cores = n_cores))
  } else {
    vapply(idx, function(i) {
      if (verbose) cat(sprintf("  [%s] configuration %d / %d\r",
                               kernel, i, length(idx)))
      safe_eval(i)
    }, numeric(1))
  }
  if (verbose) cat("\n")

  result <- data.frame(Kernel = kernel, grid, RMSE = rmse_vec)
  result <- result[order(result$RMSE), , drop = FALSE]
  rownames(result) <- NULL

  if (!is.finite(result$RMSE[1])) {
    stop("All tuning configurations failed for ", kernel)
  }

  result
}

#' Combine tuning tables of different kernels
#'
#' Pads missing columns with `NA` so tables with different parameters can be
#' stacked.
#'
#' @param result_list List of data frames from [tune_kernel_svr()].
#'
#' @return One data frame.
#' @export
combine_tuning_results <- function(result_list) {

  all_columns <- unique(unlist(lapply(result_list, names)))

  result_list <- lapply(result_list, function(x) {
    for (col in setdiff(all_columns, names(x))) x[[col]] <- NA
    x[, all_columns, drop = FALSE]
  })

  combined <- do.call(rbind, result_list)
  rownames(combined) <- NULL
  combined
}
