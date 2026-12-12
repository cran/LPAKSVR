# solve.QP needs a strictly positive definite D. The SVR dual matrix
# [K -K; -K K] is always singular, so a ridge is required. The ridge is
# relative to the kernel scale and is increased automatically on failure.
solve_qp_robust <- function(Q, dvec, Amat, bvec, meq, scale,
                            ridges = c(1e-6, 1e-5, 1e-4, 1e-3)) {

  last_message <- "unknown error"

  for (r in ridges) {

    sol <- tryCatch(
      solve.QP(
        Dmat = Q + diag(r * scale, nrow(Q)),
        dvec = dvec, Amat = Amat, bvec = bvec, meq = meq
      ),
      error = function(e) {
        last_message <<- conditionMessage(e)
        NULL
      }
    )

    if (!is.null(sol)) {
      sol$ridge_used <- r
      return(sol)
    }
  }

  stop("solve.QP failed for all ridge values: ", last_message)
}

#' Fit an epsilon-SVR with a chosen kernel
#'
#' Solves the epsilon-SVR dual problem with [quadprog::solve.QP()]. The target
#' is standardised internally so that `epsilon` and `C` are on a unit scale;
#' [predict.KernelSVR()] back-transforms predictions.
#'
#' @param X Numeric matrix of (already scaled) predictors.
#' @param y Numeric target vector.
#' @param kernel Kernel name, see [kernel_matrix()].
#' @param pars Named list of kernel parameters.
#' @param C Positive cost parameter.
#' @param epsilon Non-negative width of the insensitive tube (standardised
#'   target units).
#'
#' @return An object of class `KernelSVR`.
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(120), 60, 2)
#' y <- 2 * X[, 1] + X[, 2] + rnorm(60, sd = 0.1)
#' fit <- fit_kernel_svr(X, y, "linear", C = 10, epsilon = 0.05)
#' fit
#' head(predict(fit, X))
#' @export
fit_kernel_svr <- function(X, y, kernel, pars = list(),
                           C = 10, epsilon = 0.05) {

  X <- as.matrix(X)
  y <- as.numeric(y)
  n <- nrow(X)

  if (length(y) != n) stop("Number of rows in X must equal length of y.")
  if (C <= 0 || epsilon < 0) stop("Invalid SVR parameters.")

  # Standardise the target so epsilon and C live on a unit scale
  y_center <- mean(y)
  y_scale  <- sd(y)
  if (!is.finite(y_scale) || y_scale == 0) y_scale <- 1
  y <- (y - y_center) / y_scale

  K <- kernel_matrix(X, X, kernel = kernel, pars = pars)
  K <- (K + t(K)) / 2

  Q <- rbind(cbind(K, -K), cbind(-K, K))
  Q <- (Q + t(Q)) / 2

  dvec <- c(y - epsilon, -y - epsilon)

  # sum(alpha - alpha*) = 0 ; alpha >= 0 ; alpha <= C
  eq   <- c(rep(1, n), rep(-1, n))
  Amat <- cbind(eq, diag(2 * n), -diag(2 * n))
  bvec <- c(0, rep(0, 2 * n), rep(-C, 2 * n))

  solution <- solve_qp_robust(Q, dvec, Amat, bvec, meq = 1,
                              scale = mean(diag(K)))

  alpha      <- solution$solution[1:n]
  alpha_star <- solution$solution[(n + 1):(2 * n)]
  beta       <- alpha - alpha_star

  # Intercept from KKT conditions on free support vectors
  f0  <- as.vector(K %*% beta)
  tol <- 1e-5 * C

  free1 <- which(alpha > tol & alpha < C - tol)
  free2 <- which(alpha_star > tol & alpha_star < C - tol)

  b_values <- c(y[free1] - epsilon - f0[free1],
                y[free2] + epsilon - f0[free2])

  intercept <- if (length(b_values) > 0) mean(b_values) else median(y - f0)

  model <- list(
    X = X, y = y, y_center = y_center, y_scale = y_scale,
    kernel = kernel, pars = pars, C = C, epsilon = epsilon,
    alpha = alpha, alpha_star = alpha_star, beta = beta,
    intercept = intercept,
    support_vectors = which(abs(beta) > tol),
    objective = solution$value,
    ridge_used = solution$ridge_used
  )

  class(model) <- "KernelSVR"
  model
}

#' Predict from a fitted kernel SVR
#'
#' @param object A `KernelSVR` object from [fit_kernel_svr()].
#' @param newdata Numeric matrix of predictors on the same scale as the
#'   training predictors.
#' @param ... Unused.
#'
#' @return Numeric vector of predictions on the original target scale.
#' @export
predict.KernelSVR <- function(object, newdata, ...) {

  newdata <- as.matrix(newdata)

  Knew <- kernel_matrix(newdata, object$X,
                        kernel = object$kernel, pars = object$pars)

  (as.vector(Knew %*% object$beta + object$intercept)) * object$y_scale +
    object$y_center
}

#' @export
print.KernelSVR <- function(x, ...) {
  cat("<KernelSVR> epsilon-SVR with", x$kernel, "kernel\n")
  cat("  observations   :", nrow(x$X), "\n")
  cat("  support vectors:", length(x$support_vectors), "\n")
  cat("  C =", x$C, "| epsilon =", x$epsilon, "(standardised target units)\n")
  invisible(x)
}
