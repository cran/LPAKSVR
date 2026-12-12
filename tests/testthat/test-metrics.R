test_that("forecast_metrics matches hand calculation", {
  m <- forecast_metrics(c(1, 2, 3), c(1, 2, 4), mase_scale = 1)
  expect_equal(unname(m["RMSE"]), sqrt(1 / 3))
  expect_equal(unname(m["MAE"]), 1 / 3)
  expect_equal(unname(m["Bias"]), -1 / 3)
  expect_equal(unname(m["MASE"]), 1 / 3)
  expect_equal(unname(m["MAPE"]), (1 / 3) / 3 * 100)
  expect_error(forecast_metrics(1:3, 1:2))
})

test_that("dm_test signs and degenerate cases", {
  set.seed(5)
  e_new <- rnorm(100)
  res <- dm_test(e_ref = 2 * e_new, e_new = e_new)
  expect_gt(res[["statistic"]], 0)
  expect_lt(res[["p.value"]], 0.05)

  same <- dm_test(e_new, e_new)
  expect_true(is.na(same[["statistic"]]))
})
