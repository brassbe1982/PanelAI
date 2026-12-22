# First stage of a Model D fit

The within regression of the endogenous regressor on the time-varying
exogenous regressors (and the excluded instruments) and the rank
control.

## Usage

``` r
first_stage(fit)
```

## Arguments

- fit:

  A `panelai_cfcopula` fit.

## Value

A list of class `cf_first_stage`: `coef` (within coefficients `pi`),
`r2_within`, `xdd` (within residuals), `V`, `nu` (the control), `group`
(the rank group of each row), `regressors`, `instruments`, `tie_share`.

## Examples

``` r
d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 5)
fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                   instruments = "q", margins = "gaussian",
                   vcov = "naive", n_starts = c(margin = 1),
                   control = list(diag_R = 0))
first_stage(fit)
#> Model D first stage: within regression of the endogenous regressor
#>      z      q 
#> 0.4914 0.8836 
#> Within R^2 = 0.5425; rows = 180; rank groups: 3
```
