#' Build a lagged design matrix
#'
#' Row `i` of `X` holds `y[i + p - 1], ..., y[i]` so that `Lag1` is the most
#' recent value and `Lagp` the oldest. The target is `y[i + p + h - 1]`.
#'
#' @param y Numeric vector.
#' @param p Number of lags (positive integer).
#' @param h Forecast horizon (positive integer).
#'
#' @return A list with the lag matrix `X` and the target vector `y`.
#' @examples
#' create_lags(1:10, p = 3, h = 1)
#' @export
create_lags <- function(y, p = 5, h = 1) {

  if (h < 1 || p < 1) stop("p and h must be positive integers.")

  n <- length(y) - p - h + 1
  if (n < 2) stop("Insufficient observations for lag construction.")

  X <- matrix(NA_real_, nrow = n, ncol = p)
  target <- numeric(n)

  for (i in seq_len(n)) {
    X[i, ]    <- y[(i + p - 1):i]
    target[i] <- y[i + p + h - 1]
  }

  colnames(X) <- paste0("Lag", seq_len(p))

  list(X = X, y = target)
}

#' Standardise training (and optionally test) predictors
#'
#' Centres and scales with training-set means and standard deviations only, so
#' that no test information leaks into the transformation.
#'
#' @param X_train Numeric matrix of training predictors.
#' @param X_test Optional numeric matrix of test predictors.
#'
#' @return A list with `train`, `test`, `center` and `scale`.
#' @examples
#' X <- matrix(rnorm(40), 10, 4)
#' str(scale_data(X[1:8, ], X[9:10, ]))
#' @export
scale_data <- function(X_train, X_test = NULL) {

  X_train <- as.matrix(X_train)
  center  <- colMeans(X_train)
  spread  <- apply(X_train, 2, sd)
  spread[!is.finite(spread) | spread == 0] <- 1

  X_train_scaled <- as.matrix(scale(X_train, center = center, scale = spread))

  X_test_scaled <- NULL
  if (!is.null(X_test)) {
    X_test_scaled <- as.matrix(scale(as.matrix(X_test), center = center,
                                     scale = spread))
  }

  list(train = X_train_scaled, test = X_test_scaled,
       center = center, scale = spread)
}

#' Simulate a nonlinear seasonal time series
#'
#' An AR(2) process with a bounded nonlinear term and a period-12 sinusoid,
#' useful for examples and tests.
#'
#' @param n Series length (at least 3).
#' @param noise_sd Standard deviation of the Gaussian innovations.
#' @param seed Random seed.
#'
#' @return Numeric vector of length `n`.
#' @examples
#' y <- simulate_nonlinear_series(200, seed = 1)
#' plot(y, type = "l")
#' @export
simulate_nonlinear_series <- function(n = 500, noise_sd = 0.3, seed = 123) {

  if (n < 3) stop("n must be at least 3.")

  set.seed(seed)

  y <- numeric(n)
  y[1:2] <- rnorm(2, 0, 0.5)

  for (t in 3:n) {
    nonlinear <- 0.3 * y[t - 1]^2 / (1 + y[t - 1]^2)
    periodic  <- 0.35 * sin(2 * pi * t / 12)

    y[t] <- 0.45 * y[t - 1] + 0.20 * y[t - 2] +
      nonlinear + periodic + rnorm(1, 0, noise_sd)
  }

  y
}
