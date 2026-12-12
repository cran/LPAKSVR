test_that("linear SVR recovers a linear signal", {
  set.seed(3)
  X <- matrix(rnorm(80 * 2), 80, 2)
  y <- 2 * X[, 1] + X[, 2]

  fit <- fit_kernel_svr(X, y, "linear", C = 100, epsilon = 0.01)
  pr  <- predict(fit, X)

  expect_s3_class(fit, "KernelSVR")
  expect_length(pr, 80)
  expect_gt(cor(pr, y), 0.98)
  expect_gt(length(fit$support_vectors), 0)
})

test_that("RBF and LPAK SVR fit a nonlinear signal", {
  set.seed(4)
  X <- matrix(rnorm(100 * 3), 100, 3)
  y <- sin(X[, 1]) + 0.5 * X[, 2]^2

  fit_rbf <- fit_kernel_svr(X, y, "rbf", list(gamma = 0.3), C = 50, epsilon = 0.01)
  fit_lp  <- fit_kernel_svr(X, y, "lpak",
                            list(kappa = 0.2, rho = 0.5, gamma = 0.3,
                                 omega = make_omega(3, 0.5)),
                            C = 50, epsilon = 0.01)

  expect_gt(cor(predict(fit_rbf, X), y), 0.9)
  expect_gt(cor(predict(fit_lp, X), y), 0.9)
})

test_that("invalid SVR inputs are rejected", {
  X <- matrix(rnorm(20), 10, 2)
  expect_error(fit_kernel_svr(X, rnorm(9), "linear"))
  expect_error(fit_kernel_svr(X, rnorm(10), "linear", C = -1))
  expect_error(fit_kernel_svr(X, rnorm(10), "nope"))
})
