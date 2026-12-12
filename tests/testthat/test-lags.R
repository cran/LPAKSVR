test_that("create_lags builds Lag1 = most recent value", {
  ld <- create_lags(1:10, p = 3, h = 1)
  expect_equal(dim(ld$X), c(7, 3))
  expect_equal(unname(ld$X[1, ]), c(3, 2, 1))
  expect_equal(ld$y[1], 4)
  expect_equal(ld$y[7], 10)
  expect_error(create_lags(1:3, p = 5, h = 1))
})

test_that("scale_data uses training moments only", {
  X <- matrix(c(1, 2, 3, 4, 10, 20, 30, 40), ncol = 2)
  sc <- scale_data(X[1:3, ], X[4, , drop = FALSE])
  expect_equal(unname(colMeans(sc$train)), c(0, 0), tolerance = 1e-12)
  expect_equal(unname(sc$center), c(2, 20))
})
