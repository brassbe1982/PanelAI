# Over-identification tests T1 and T2 (Model D)

T1 (`type = "wald"`): Wald test of `beta_q = 0` (every instrument in
every outcome) in an E4 fit, `K m` degrees of freedom, with the variance
of the fit (`vcov`, default the analytic two-step variance). T2
(`type = "hausman"`): contrast of the coefficients of the endogenous
regressor between an E4 and an E2 fit on the same data, with the
variance of the difference from the stacked influence functions of the
two fits (same first stage and entities), never `V_E4 - V_E2`; `K`
degrees of freedom.

## Usage

``` r
cf_test(fit, fit2 = NULL, type = c("wald", "hausman"), vcov = "analytic")
```

## Arguments

- fit:

  An E4 fit (`include_instruments = TRUE`).

- fit2:

  For `type = "hausman"`: an E2 fit (`flexible_control = TRUE`) of the
  same data.

- type:

  `"wald"` (T1) or `"hausman"` (T2).

- vcov:

  Variance of T1: `"analytic"` (default) or `"bootstrap"` (if computed).

## Value

An object of class `cf_test`; for T2 also `V_diff` (stacked) and
`V_naive_diff` (`V_E4 - V_E2`, for comparison).

## Details

Interpretation: T1 and T2 test the same null (in the linear model,
`a = 0`); they are not asymptotically equivalent statistics. Rejection
means that the exclusion restriction or the copula link (or E2's
flexible control) fails; maintaining the exclusion restriction, the
copula estimator with every shifter of `x` in the first stage (E4, the
copula part of E3) is inconsistent.

## See also

[`exog_test()`](https://brassbe1982.github.io/PanelAI/reference/exog_test.md),
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)

## Examples

``` r
# \donttest{
d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian",
                     e_dist = "exponential", seed = 4)
f4 <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                  instruments = "q", include_instruments = TRUE,
                  margins = "gaussian", vcov = "analytic",
                  n_starts = c(margin = 1))
#> Warning: the copula correction is weakly identified: effective rows n_eff = rows x kappa = 3, below 100 (kappa = 0.0192, variance inflation 52 relative to OLS without endogeneity)
f2 <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                  instruments = "q", flexible_control = TRUE,
                  margins = "gaussian", vcov = "analytic",
                  n_starts = c(margin = 1))
#> Equation 1: collinear control column(s) dropped: mean.cf.bs8.
cf_test(f4)
#> T1: over-identification, H0: beta_q = 0 (y1:q) 
#>                  test statistic df p.value variance
#>  T1 Wald (beta_q = 0)    0.3619  1  0.5475 analytic
#> Note: T1 and T2 test the same null (in the linear model, a = 0); they are not asymptotically equivalent statistics. Rejection means that the exclusion restriction or the copula link (or E2's flexible control) fails; maintaining the exclusion restriction, the copula estimator with every shifter of x in the first stage (E4, the copula part of E3) is inconsistent.
cf_test(f4, f2, type = "hausman")
#> T2: Hausman contrast of y1:x between E4 and E2 
#>                  test statistic df p.value                    variance
#>  T2 Hausman (E4 - E2)    0.3565  1  0.5505 stacked influence functions
#> Note: T1 and T2 test the same null (in the linear model, a = 0); they are not asymptotically equivalent statistics. Rejection means that the exclusion restriction or the copula link (or E2's flexible control) fails; maintaining the exclusion restriction, the copula estimator with every shifter of x in the first stage (E4, the copula part of E3) is inconsistent.
# }
```
