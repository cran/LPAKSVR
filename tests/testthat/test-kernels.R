test_that("kernels return symmetric matrices of the right size", {
  set.seed(1)
  X <- matrix(rnorm(30 * 5), 30, 5)
  Z <- matrix(rnorm(8 * 5), 8, 5)
  om <- make_omega(5, 0.5)

  for (k in list(
    list("linear", list()),
    list("polynomial", list(gamma = 0.1, coef0 = 1, degree = 2)),
    list("rbf", list(gamma = 0.1)),
    list("laplacian", list(gamma = 0.1)),
    list("lpak", list(kappa = 0.3, rho = 0.5, gamma = 0.1, omega = om))
  )) {
    K <- kernel_matrix(X, X, k[[1]], k[[2]])
    expect_equal(dim(K), c(30, 30))
    expect_equal(K, t(K), tolerance = 1e-10)
    expect_equal(dim(kernel_matrix(X, Z, k[[1]], k[[2]])), c(30, 8))
  }
})

test_that("RBF, Laplacian and LPAK kernels are positive semi-definite", {
  set.seed(2)
  X <- matrix(rnorm(40 * 5), 40, 5)
  om <- make_omega(5, c(0.5, 1))

  mats <- list(
    rbf_kernel(X, X, 0.1),
    laplacian_kernel(X, X, 0.1),
    lpak_kernel(X, X, kappa = 0.3, rho = 0.75, gamma = 0.1, omega = om)
  )
  for (K in mats) {
    expect_gt(min(eigen(K, symmetric = TRUE, only.values = TRUE)$values), -1e-8)
  }
})

test_that("make_omega has unit norm and invalid parameters are rejected", {
  expect_equal(sqrt(sum(make_omega(12, c(0.5, 1))^2)), 1, tolerance = 1e-12)
  X <- matrix(rnorm(10), 5, 2)
  expect_error(lpak_kernel(X, X, rho = -1, omega = c(1, 0)))
  expect_error(lpak_kernel(X, X, omega = c(1, 0, 0)))
  expect_error(rbf_kernel(X, X, gamma = 0))
})
