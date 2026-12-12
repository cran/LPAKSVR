test_that("lpak_compare runs end to end on a small series", {
  skip_on_cran()

  y <- simulate_nonlinear_series(n = 160, seed = 1)
  fit <- lpak_compare(y, p = 4, transform = "none",
                      kernels = c("linear", "lpak"),
                      n_folds = 2, max_configs = 2, verbose = FALSE)

  expect_s3_class(fit, "lpak_comparison")
  expect_true(all(c("Linear", "LPAK", "Naive_RW", "Drift", "AR_OLS") %in%
                    fit$performance_test$Model))
  expect_true(all(is.finite(fit$performance_test$RMSE)))
  expect_true(all(is.finite(fit$performance_train$RMSE)))
  expect_equal(nrow(fit$forecasts), fit$settings$n_test)
  expect_equal(nrow(fit$fitted_train), fit$settings$n_train)
  expect_false(is.null(fit$dm))
})

test_that("lpak_compare validates inputs", {
  expect_error(lpak_compare(c(1, NA, 3, 4, 5)))
  expect_error(lpak_compare(c(1, -2, 3, 4, 5), transform = "logdiff"))
  expect_error(lpak_compare(1:50, dates = 1:10))
})
