# LPAKSVR

Epsilon-SVR for time-series forecasting with a proposed **lag-weighted
phase-augmented kernel (LPAK)**, compared with linear, polynomial, Gaussian RBF
and Laplacian kernels.

The LPAK kernel is `K = G * P`:

* `G = exp(-gamma * sum_j w_j (x_j - z_j)^2)`, with lag weights
  `w_j = exp(-kappa * (j - 1))` so older lags count less;
* `P = 1 + rho * cos(omega'x - omega'z)`, a phase term on a projection of the
  lag window.

Both factors are positive semi-definite for `rho >= 0`, so `K` is a valid kernel.

## Installation

```r
# from the package folder
install.packages("devtools")
devtools::document()   # builds the help pages and NAMESPACE
devtools::install()
```

or from the command line: `R CMD build LPAKSVR && R CMD INSTALL LPAKSVR_0.1.0.tar.gz`

## Quick start


```r
library(LPAKSVR)

f      <- system.file("extdata", "Fruits_data.csv", package = "LPAKSVR")
fruits <- read.csv(f)
fruits$Month <- as.Date(fruits$Month)

fit <- lpak_compare(fruits$Fruits, dates = fruits$Month,
                    p = 12, transform = "logdiff")
fit              # training, test and train-vs-test tables, Diebold-Mariano tests
plot(fit, "test")
plot(fit, "gap")
```

`transform = "logdiff"` models the monthly log growth of a trending positive
series and converts forecasts back to levels; use `transform = "none"` for
stationary series.

## Main functions

| Function | Purpose |
|---|---|
| `lpak_compare()` | End-to-end comparison with tuning, benchmarks, metrics |
| `fit_kernel_svr()`, `predict()` | Fit and predict a single kernel SVR |
| `lpak_kernel()`, `make_omega()` | The proposed kernel and its phase vector |
| `linear_kernel()`, `polynomial_kernel()`, `rbf_kernel()`, `laplacian_kernel()` | Conventional kernels |
| `tune_kernel_svr()`, `make_grids()` | Rolling-origin tuning with an equal budget |
| `forecast_metrics()`, `dm_test()` | RMSE, MAE, MAPE, MASE, sMAPE, bias; Diebold-Mariano test |
| `create_lags()`, `scale_data()` | Data preparation |
| `simulate_nonlinear_series()` | Example data |

## Notes

* The SVR dual is solved with `quadprog::solve.QP()` (dense), so cost grows
  quickly with the number of training rows.
* Level-scale RMSE/MAE are not comparable between training and test periods of
  a trending series; use the model-scale columns in `fit$comparison`.


