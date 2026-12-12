squared_distance <- function(X, Z) {
  D <- outer(rowSums(X^2), rowSums(Z^2), "+") - 2 * tcrossprod(X, Z)
  pmax(D, 0)
}

#' Standard SVR kernels
#'
#' @param X,Z Numeric matrices with the same number of columns. Rows are
#'   observations.
#' @param gamma Positive kernel scale (polynomial, RBF, Laplacian).
#' @param coef0 Non-negative offset of the polynomial kernel.
#' @param degree Integer polynomial degree.
#'
#' @return A matrix with `nrow(X)` rows and `nrow(Z)` columns.
#' @name kernel_functions
#' @examples
#' X <- matrix(rnorm(20), 5, 4)
#' rbf_kernel(X, X, gamma = 0.1)
NULL

#' @rdname kernel_functions
#' @export
linear_kernel <- function(X, Z) tcrossprod(X, Z)

#' @rdname kernel_functions
#' @export
polynomial_kernel <- function(X, Z, gamma = 0.1, coef0 = 1, degree = 2) {
  if (gamma <= 0 || coef0 < 0 || degree < 1 || degree != as.integer(degree)) {
    stop("Invalid polynomial kernel parameters.")
  }
  (gamma * tcrossprod(X, Z) + coef0)^degree
}

#' @rdname kernel_functions
#' @export
rbf_kernel <- function(X, Z, gamma = 0.1) {
  if (gamma <= 0) stop("Gamma must be positive.")
  exp(-gamma * squared_distance(X, Z))
}

#' @rdname kernel_functions
#' @export
laplacian_kernel <- function(X, Z, gamma = 0.1) {
  if (gamma <= 0) stop("Gamma must be positive.")

  D <- matrix(0, nrow = nrow(X), ncol = nrow(Z))
  for (j in seq_len(ncol(X))) {
    D <- D + abs(outer(X[, j], Z[, j], "-"))
  }
  exp(-gamma * D)
}

#' Phase vector for the LPAK kernel
#'
#' Sum of sinusoids across lag positions, normalised to unit length.
#'
#' @param p Number of lags.
#' @param frequencies Numeric vector of frequencies (cycles per lag window).
#'
#' @return Numeric vector of length `p` with unit Euclidean norm.
#' @examples
#' make_omega(12, c(0.5, 1))
#' @export
make_omega <- function(p, frequencies = c(0.5)) {

  lag_index <- seq_len(p)
  omega <- numeric(p)

  for (f in frequencies) {
    omega <- omega + sin(2 * pi * f * lag_index / p)
  }

  nrm <- sqrt(sum(omega^2))
  if (nrm > 0) omega <- omega / nrm

  omega
}

#' Lag-weighted phase-augmented kernel (LPAK)
#'
#' The kernel is the product `K = G * P` of
#' \itemize{
#'   \item a lag-weighted Gaussian
#'     `G = exp(-gamma * sum_j w_j (x_j - z_j)^2)` with weights
#'     `w_j = exp(-kappa * (j - 1))`, so older lags count less, and
#'   \item a phase term `P = 1 + rho * cos(omega'x - omega'z)`.
#' }
#' Both factors are positive semi-definite for `rho >= 0`, hence so is `K`.
#' The phase term acts on a projection of the lag window, not on the calendar
#' time index.
#'
#' @param X,Z Numeric matrices with `p` columns (Lag1 = most recent).
#' @param kappa Non-negative lag-decay rate.
#' @param rho Non-negative phase weight.
#' @param gamma Positive bandwidth of the Gaussian component.
#' @param omega Numeric phase vector of length `p`, see [make_omega()].
#'
#' @return A matrix with `nrow(X)` rows and `nrow(Z)` columns.
#' @examples
#' X <- matrix(rnorm(50), 10, 5)
#' K <- lpak_kernel(X, X, kappa = 0.3, rho = 0.5, gamma = 0.1,
#'                  omega = make_omega(5, 0.5))
#' min(eigen(K, symmetric = TRUE)$values) > -1e-8
#' @export
lpak_kernel <- function(X, Z, kappa = 0.2, rho = 0.5, gamma = 0.1, omega) {

  X <- as.matrix(X)
  Z <- as.matrix(Z)
  p <- ncol(X)

  if (ncol(Z) != p) stop("X and Z must have equal numbers of columns.")
  if (length(omega) != p) stop("Length of omega must equal the number of lags.")
  if (kappa < 0 || rho < 0 || gamma <= 0) stop("Invalid LPAK parameters.")
  if (any(!is.finite(omega))) stop("Omega must contain finite values.")

  weights <- exp(-kappa * (0:(p - 1)))

  Xw <- sweep(X, 2, sqrt(weights), "*")
  Zw <- sweep(Z, 2, sqrt(weights), "*")

  G <- exp(-gamma * squared_distance(Xw, Zw))

  phase_difference <- outer(as.vector(X %*% omega),
                            as.vector(Z %*% omega), "-")

  P <- 1 + rho * cos(phase_difference)

  G * P
}

#' Kernel matrix dispatcher
#'
#' @param X,Z Numeric matrices.
#' @param kernel One of `"linear"`, `"polynomial"`, `"rbf"`, `"laplacian"`,
#'   `"lpak"`.
#' @param pars Named list of kernel parameters (`gamma`, `coef0`, `degree`,
#'   `kappa`, `rho`, `omega` as relevant for the kernel).
#'
#' @return A kernel matrix.
#' @examples
#' X <- matrix(rnorm(30), 10, 3)
#' kernel_matrix(X, X, "rbf", list(gamma = 0.2))[1:2, 1:2]
#' @export
kernel_matrix <- function(X, Z, kernel, pars = list()) {

  switch(
    kernel,
    linear     = linear_kernel(X, Z),
    polynomial = polynomial_kernel(X, Z, pars$gamma, pars$coef0, pars$degree),
    rbf        = rbf_kernel(X, Z, pars$gamma),
    laplacian  = laplacian_kernel(X, Z, pars$gamma),
    lpak       = lpak_kernel(X, Z, pars$kappa, pars$rho, pars$gamma, pars$omega),
    stop("Unknown kernel.")
  )
}
