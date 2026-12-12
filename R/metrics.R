#' Forecast accuracy metrics
#'
#' @param actual,predicted Numeric vectors of equal length.
#' @param mase_scale Scaling constant for MASE, usually the in-sample MAE of
#'   the naive one-step forecast. `NA` gives `NA` for MASE.
#'
#' @return Named numeric vector: `RMSE`, `MAE`, `MAPE` (percent), `MASE`,
#'   `sMAPE` (percent) and `Bias`. Bias is `mean(actual - predicted)`, so a
#'   positive value means under-forecasting.
#' @examples
#' forecast_metrics(c(1, 2, 3), c(1, 2, 4), mase_scale = 1)
#' @export
forecast_metrics <- function(actual, predicted, mase_scale = NA_real_) {

  if (length(actual) != length(predicted)) {
    stop("`actual` and `predicted` must have the same length.")
  }

  e <- actual - predicted

  nonzero <- abs(actual) > 1e-8
  mape <- if (any(nonzero)) mean(abs(e[nonzero] / actual[nonzero])) * 100 else NA_real_

  denom <- abs(actual) + abs(predicted)
  valid <- denom > 1e-8
  smape <- if (any(valid)) mean(2 * abs(e[valid]) / denom[valid]) * 100 else NA_real_

  c(RMSE  = sqrt(mean(e^2)),
    MAE   = mean(abs(e)),
    MAPE  = mape,
    MASE  = mean(abs(e)) / mase_scale,
    sMAPE = smape,
    Bias  = mean(e))
}

#' Diebold-Mariano test
#'
#' Tests equal predictive accuracy under squared-error loss with the Harvey,
#' Leybourne and Newbold small-sample correction.
#'
#' @param e_ref Forecast errors of the competitor (reference) model.
#' @param e_new Forecast errors of the proposed model.
#' @param h Forecast horizon, used for the long-run variance.
#'
#' @return Named vector with `statistic` and `p.value`. A positive statistic
#'   means the proposed model has smaller squared errors.
#' @examples
#' set.seed(1)
#' e_new <- rnorm(100)
#' dm_test(e_ref = 1.5 * e_new, e_new = e_new)
#' @export
dm_test <- function(e_ref, e_new, h = 1) {

  d <- e_ref^2 - e_new^2
  n <- length(d)
  dbar <- mean(d)

  lrv <- sum((d - dbar)^2) / n
  if (h > 1) {
    for (k in 1:(h - 1)) {
      gk  <- sum((d[(k + 1):n] - dbar) * (d[1:(n - k)] - dbar)) / n
      lrv <- lrv + 2 * gk
    }
  }

  if (!is.finite(lrv) || lrv <= 0) {
    return(c(statistic = NA_real_, p.value = NA_real_))
  }

  stat <- dbar / sqrt(lrv / n)
  stat <- stat * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)

  c(statistic = stat, p.value = 2 * pt(-abs(stat), df = n - 1))
}
