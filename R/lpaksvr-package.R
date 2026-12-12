#' lpaksvr: Lag-Weighted Phase-Augmented Kernel SVR for Time Series
#'
#' Epsilon-SVR for time-series forecasting with the proposed LPAK kernel and
#' conventional kernels, with tuning, benchmarks, metrics and
#' Diebold-Mariano tests. The main entry point is [lpak_compare()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom stats sd median pt lm.fit predict rnorm
#' @importFrom quadprog solve.QP
#' @importFrom graphics matplot legend barplot axis
#' @importFrom parallel mclapply
NULL
