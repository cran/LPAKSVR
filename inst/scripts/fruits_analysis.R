# Reproduces the Fruits analysis with the lpaksvr package.
# Run from anywhere after installing the package.

library(lpaksvr)

f      <- system.file("extdata", "Fruits_data.csv", package = "lpaksvr")
fruits <- read.csv(f)
fruits$Month <- as.Date(fruits$Month)
fruits <- fruits[order(fruits$Month), ]

fit <- lpak_compare(
  y           = fruits$Fruits,
  dates       = fruits$Month,
  p           = 12,
  train_prop  = 0.80,
  transform   = "logdiff",
  n_folds     = 3,
  max_configs = 40,
  seed        = 123
)

print(fit)

plot(fit, "train")
plot(fit, "test")
plot(fit, "gap")

# Save results
write.csv(fit$performance_train, "Fruits_SVR_Performance_Train.csv", row.names = FALSE)
write.csv(fit$performance_test,  "Fruits_SVR_Performance_Test.csv",  row.names = FALSE)
write.csv(fit$comparison,        "Fruits_SVR_Train_Test_Comparison.csv", row.names = FALSE)
write.csv(fit$dm,                "Fruits_SVR_DM_Tests.csv", row.names = FALSE)
write.csv(fit$forecasts,         "Fruits_SVR_Forecasts.csv", row.names = FALSE)
write.csv(combine_tuning_results(fit$tuning), "Fruits_SVR_Tuning_Results.csv",
          row.names = FALSE)
saveRDS(fit$models, "Fruits_SVR_Models.rds")
