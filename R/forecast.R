.performance_table <- function(lev_pred, mod_pred, actual, model_actual,
                               mase_scale) {

  tab <- as.data.frame(
    t(sapply(lev_pred, function(f) forecast_metrics(actual, f, mase_scale)))
  )
  tab$RMSE_model <- sapply(mod_pred, function(g) sqrt(mean((model_actual - g)^2)))
  tab$Model <- rownames(tab)
  rownames(tab) <- NULL

  tab[order(tab$RMSE),
      c("Model", "RMSE", "MAE", "MAPE", "MASE", "sMAPE", "Bias", "RMSE_model")]
}

.fmt_dates <- function(d) {
  if (inherits(d, "Date")) format(d, "%Y-%m") else as.character(d)
}

#' Compare kernel SVRs and benchmarks on a time series
#'
#' End-to-end pipeline: builds lags, splits chronologically, tunes each kernel
#' by rolling-origin validation with the same budget, fits the best
#' configuration, forecasts one step ahead, and reports training and test
#' metrics, benchmarks (naive, drift, AR by OLS) and Diebold-Mariano tests
#' against LPAK.
#'
#' With `transform = "logdiff"` (suited to trending positive series) the models
#' forecast the log growth `log(y[t] / y[t-1])` from its own lags and forecasts
#' are converted back to levels with `y[t-1] * exp(growth)`. With
#' `transform = "none"` the lags of `y` are used directly.
#'
#' Level-scale `RMSE` and `MAE` are not comparable between the training and
#' test periods when the series trends. Use the model-scale RMSE columns
#' (`Train_RMSE`, `Test_RMSE`) and MAPE for train-versus-test comparisons.
#'
#' @param y Numeric series in time order, without missing values.
#' @param dates Optional vector of dates (same length as `y`) used for plots
#'   and the forecast table.
#' @param p Number of lags.
#' @param train_prop Proportion of lag rows used for training.
#' @param transform `"logdiff"` or `"none"`.
#' @param kernels Kernels to compare; any of `"linear"`, `"polynomial"`,
#'   `"rbf"`, `"laplacian"`, `"lpak"`.
#' @param n_folds Rolling-origin validation folds.
#' @param max_configs Maximum configurations per kernel.
#' @param grids Optional named list of grids, see [make_grids()].
#' @param omega_candidates Optional list of phase vectors for LPAK.
#' @param n_cores Number of cores for tuning (forking; ignored on Windows).
#' @param seed Seed for the configuration subsample.
#' @param verbose Print progress messages?
#'
#' @return An object of class `lpak_comparison`, a list with
#'   \item{performance_train, performance_test}{Metrics per model.}
#'   \item{comparison}{Train, CV and test RMSE (model scale), MAPE and the
#'     test-over-train RMSE ratio; a ratio well above 1 suggests overfitting.}
#'   \item{dm}{Diebold-Mariano tests of each competitor against LPAK on test
#'     level errors (`NULL` if LPAK was not fitted).}
#'   \item{tuning, models}{Tuning tables and fitted `KernelSVR` objects.}
#'   \item{forecasts, fitted_train}{Test forecasts and training fitted values
#'     on the level scale.}
#'   \item{settings}{Settings used.}
#' @examples
#' \donttest{
#' y <- simulate_nonlinear_series(n = 220, seed = 1)
#' fit <- lpak_compare(y, p = 6, transform = "none",
#'                     kernels = c("rbf", "lpak"),
#'                     n_folds = 2, max_configs = 4, verbose = FALSE)
#' fit
#' }
#' @export
lpak_compare <- function(y, dates = NULL, p = 12L, train_prop = 0.8,
                         transform = c("logdiff", "none"),
                         kernels = c("linear", "polynomial", "rbf",
                                     "laplacian", "lpak"),
                         n_folds = 3L, max_configs = 40L,
                         grids = NULL, omega_candidates = NULL,
                         n_cores = 1L, seed = 123L, verbose = TRUE) {

  transform <- match.arg(transform)
  kernels   <- match.arg(kernels, several.ok = TRUE)

  y <- as.numeric(y)
  if (anyNA(y)) stop("`y` must not contain missing values.")
  if (transform == "logdiff" && any(y <= 0)) {
    stop("transform = 'logdiff' requires strictly positive values.")
  }
  if (!is.null(dates) && length(dates) != length(y)) {
    stop("`dates` must have the same length as `y`.")
  }
  if (train_prop <= 0 || train_prop >= 1) stop("`train_prop` must be in (0, 1).")
  if (is.null(dates)) dates <- seq_along(y)

  logdiff <- transform == "logdiff"
  off     <- if (logdiff) 1L else 0L   # shift between model index and level index

  z  <- if (logdiff) diff(log(y)) else y
  ld <- create_lags(z, p, 1L)

  X      <- ld$X
  target <- ld$y
  n      <- nrow(X)
  idx    <- seq_len(n)

  actual_level <- y[idx + p + off]
  prev_level   <- y[idx + p + off - 1L]
  row_dates    <- dates[idx + p + off]

  n_train <- floor(train_prop * n)
  if (n_train < 20 || n - n_train < 5) {
    stop("Too few observations for the requested split; need >= 20 training ",
         "rows and >= 5 test rows.")
  }
  tr <- seq_len(n_train)
  te <- (n_train + 1L):n

  X_train <- X[tr, , drop = FALSE]
  X_test  <- X[te, , drop = FALSE]
  y_train <- target[tr]
  y_test  <- target[te]

  if (is.null(omega_candidates)) omega_candidates <- make_omega_candidates(p)
  if (is.null(grids)) grids <- make_grids(length(omega_candidates))

  labels <- c(linear = "Linear", polynomial = "Polynomial", rbf = "RBF",
              laplacian = "Laplacian", lpak = "LPAK")[kernels]

  scaled <- scale_data(X_train, X_test)

  tuning <- list(); models <- list(); gpred <- list(); gpred_train <- list()

  for (k in kernels) {

    nm <- labels[[k]]
    if (verbose) message("Tuning ", nm, " SVR ...")

    tuning[[nm]] <- tune_kernel_svr(
      X_train, y_train, kernel = k, grid = grids[[k]],
      omega_candidates = omega_candidates,
      n_folds = n_folds, max_configs = max_configs,
      seed = seed, n_cores = n_cores, verbose = FALSE
    )

    best <- tuning[[nm]][1, ]

    models[[nm]] <- fit_kernel_svr(
      scaled$train, y_train, kernel = k,
      pars = config_to_pars(k, best, omega_candidates),
      C = best$C, epsilon = best$epsilon
    )

    gpred[[nm]]       <- predict(models[[nm]], scaled$test)
    gpred_train[[nm]] <- predict(models[[nm]], scaled$train)
  }

  # Benchmarks on the model scale
  base_tr <- if (logdiff) rep(0, length(tr)) else X_train[, 1]
  base_te <- if (logdiff) rep(0, length(te)) else X_test[, 1]
  shift   <- mean(y_train - base_tr)

  gpred$Naive_RW       <- base_te
  gpred$Drift          <- base_te + shift
  gpred_train$Naive_RW <- base_tr
  gpred_train$Drift    <- base_tr + shift

  ols <- lm.fit(cbind(1, X_train), y_train)
  cf  <- ols$coefficients
  cf[is.na(cf)] <- 0
  gpred$AR_OLS       <- as.vector(cbind(1, X_test) %*% cf)
  gpred_train$AR_OLS <- as.vector(cbind(1, X_train) %*% cf)

  # Back to the level scale
  back <- function(pred, prev) if (logdiff) prev * exp(pred) else pred

  lpred       <- lapply(gpred,       back, prev = prev_level[te])
  lpred_train <- lapply(gpred_train, back, prev = prev_level[tr])

  a_te <- actual_level[te]
  a_tr <- actual_level[tr]

  mase_scale <- mean(abs(a_tr - prev_level[tr]))

  performance_train <- .performance_table(lpred_train, gpred_train, a_tr,
                                          y_train, mase_scale)
  performance_test  <- .performance_table(lpred, gpred, a_te, y_test,
                                          mase_scale)

  # Train vs CV vs test (model scale / percentage error)
  cv_rmse <- vapply(tuning, function(t) t$RMSE[1], numeric(1))
  m_all   <- names(gpred)

  pick <- function(tab, col) tab[[col]][match(m_all, tab$Model)]

  comparison <- data.frame(
    Model      = m_all,
    Train_RMSE = pick(performance_train, "RMSE_model"),
    CV_RMSE    = unname(cv_rmse[m_all]),
    Test_RMSE  = pick(performance_test, "RMSE_model"),
    Train_MAPE = pick(performance_train, "MAPE"),
    Test_MAPE  = pick(performance_test, "MAPE")
  )
  comparison$Test_over_Train <- comparison$Test_RMSE / comparison$Train_RMSE
  comparison <- comparison[order(comparison$Test_RMSE), ]
  rownames(comparison) <- NULL

  # Diebold-Mariano tests against LPAK on test level errors
  dm <- NULL
  if ("LPAK" %in% names(lpred)) {
    e_lpak <- a_te - lpred$LPAK
    dm <- do.call(rbind, lapply(setdiff(names(lpred), "LPAK"), function(m) {
      r <- dm_test(a_te - lpred[[m]], e_lpak, h = 1)
      data.frame(Competitor = m, DM_stat = r[["statistic"]],
                 p_value = r[["p.value"]])
    }))
  }

  forecasts    <- data.frame(Date = row_dates[te], Actual = a_te,
                             as.data.frame(lpred))
  fitted_train <- data.frame(Date = row_dates[tr], Actual = a_tr,
                             as.data.frame(lpred_train))

  structure(
    list(performance_train = performance_train,
         performance_test  = performance_test,
         comparison        = comparison,
         dm                = dm,
         tuning            = tuning,
         models            = models,
         forecasts         = forecasts,
         fitted_train      = fitted_train,
         settings          = list(p = p, train_prop = train_prop,
                                  transform = transform, kernels = kernels,
                                  n_folds = n_folds, max_configs = max_configs,
                                  n_train = n_train, n_test = length(te))),
    class = "lpak_comparison"
  )
}

#' @export
print.lpak_comparison <- function(x, ...) {

  s <- x$settings
  cat("<lpak_comparison>  p =", s$p, "| transform =", s$transform,
      "| train rows =", s$n_train, "| test rows =", s$n_test, "\n")

  cat("\nTRAINING performance (level scale, in-sample)\n")
  print(x$performance_train, digits = 4, row.names = FALSE)

  cat("\nTEST performance (level scale, one-step-ahead)\n")
  print(x$performance_test, digits = 4, row.names = FALSE)

  cat("\nTRAIN vs CV vs TEST (model-scale RMSE; MAPE in %)\n")
  print(x$comparison, digits = 4, row.names = FALSE)

  if (!is.null(x$dm)) {
    cat("\nDIEBOLD-MARIANO vs LPAK, test set (positive = LPAK better)\n")
    print(x$dm, digits = 4, row.names = FALSE)
  }

  invisible(x)
}

#' Plot an `lpak_comparison`
#'
#' @param x An object from [lpak_compare()].
#' @param which `"test"` (test forecasts), `"train"` (training fit) or `"gap"`
#'   (training versus test RMSE).
#' @param ... Unused.
#'
#' @return `x`, invisibly.
#' @export
plot.lpak_comparison <- function(x, which = c("test", "train", "gap"), ...) {

  which <- match.arg(which)
  pal   <- c("black", "blue", "darkgreen", "orange", "purple", "red",
             "grey50", "brown")

  if (which %in% c("test", "train")) {

    df    <- if (which == "test") x$forecasts else x$fitted_train
    cols  <- setdiff(names(df), c("Date", "Drift", "AR_OLS"))
    k     <- length(cols)
    title <- if (which == "test") "Test forecasts (one-step-ahead)" else
      "Training fit (one-step-ahead fitted values)"

    matplot(seq_len(nrow(df)), as.matrix(df[, cols, drop = FALSE]), type = "l",
            lty = seq_len(k), col = rep_len(pal, k), lwd = 2, xaxt = "n",
            xlab = if (which == "test") "Test period" else "Training period",
            ylab = "Value", main = title)

    at <- unique(round(seq(1, nrow(df), length.out = 6)))
    axis(1, at = at, labels = .fmt_dates(df$Date[at]))
    legend("topleft", legend = cols, lty = seq_len(k),
           col = rep_len(pal, k), lwd = 2, cex = 0.7)

  } else {

    cmp <- x$comparison
    barplot(rbind(cmp$Train_RMSE, cmp$Test_RMSE), beside = TRUE,
            names.arg = cmp$Model, las = 2,
            col = c("grey70", "steelblue"), ylab = "RMSE (model scale)",
            main = "Training vs test RMSE")
    legend("topleft", legend = c("Train", "Test"),
           fill = c("grey70", "steelblue"))
  }

  invisible(x)
}
