# Endogenous regressors (Model D)

A regressor is endogenous when it is correlated with the shocks to the
outcome. The within estimator does not remove this correlation if it
varies over time.
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
adds a copula control function: it takes the within residual of the
regressor, turns it into ranks, and links it to the outcome shock.

``` r

library(PanelAI)
d <- panel_cfcop_sim(N = 400, T = 3, margins = "gaussian", rho_x = 0.5,
                     e_dist = "exponential", seed = 1)
head(d)
#>   id time         y1         x          z           q
#> 1  1    1  5.2510445  2.555213  0.6172663  0.34419403
#> 2  1    2 -2.5981801 -2.439599 -1.2545176 -0.88614959
#> 3  1    3 -1.4209784 -1.638151 -1.6616594 -0.37432892
#> 4  2    1  5.2045023  2.018362  1.7335069  0.01271984
#> 5  2    2  0.1509193 -1.567162 -1.4896126 -1.92225490
#> 6  2    3  3.7858614  1.617442  1.7573302  0.99535383
```

The true effect of `x` on `y1` is 0.5. The variable `q` is an
instrument. The within estimate is biased upwards:

``` r

coef(panel_fe(y1 ~ x + z, d, id = "id", time = "time"))
#>         x         z 
#> 0.8768535 0.5948782
```

## Fit

``` r

fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                   instruments = "q", margins = "gaussian",
                   vcov = "analytic", n_starts = c(margin = 1),
                   control = list(diag_R = 49))
summary(fit)
#> Copula control function in a CRE copula panel (Model D) 
#> Call: panel_cfcop(formula = y1 ~ x + z, data = d, id = "id", time = "time", 
#>     endog = "x", instruments = "q", margins = "gaussian", vcov = "analytic", 
#>     n_starts = c(margin = 1), control = list(diag_R = 49))
#> Estimator: E3 (joint: instruments and copula)
#> Outcomes: y1 (gaussian); endogenous regressor: x; instruments: q
#> Endogeneity link: gaussian
#> Control: within residual ranked by T_i group
#> Method: maximum likelihood; N = 400, n = 1200, balanced, T = 3
#> Log-likelihood: -1780.1861; regular maximum: yes
#> Variance: analytic two-step (accounts for the first stage and the rank step)
#> First stage: within R^2 = 0.4370; instrument coefficient(s): q = 0.7771
#> 
#> Link scale:
#>                Estimate Std. Error z value Pr(>|z|)    
#> y1:(Intercept)  0.95238    0.04722  20.170  < 2e-16 ***
#> y1:x            0.45584    0.04645   9.814  < 2e-16 ***
#> y1:z            0.81351    0.05207  15.624  < 2e-16 ***
#> y1:mean.x       0.47423    0.06703   7.074 1.50e-12 ***
#> y1:mean.z       0.62321    0.11037   5.646 1.64e-08 ***
#> y1:mean.nu      0.47078    0.37346   1.261    0.207    
#> y1:log_sigma    0.04047    0.03010   1.344    0.179    
#> y1:log_sd_b    -0.23443    0.04956  -4.731 2.24e-06 ***
#> cfx1:z_rho      0.62722    0.04808  13.045  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Natural scale (delta-method standard errors):
#>                Estimate Std. Error
#> y1:(Intercept)   0.9524    0.04722
#> y1:x             0.4558    0.04645
#> y1:z             0.8135    0.05207
#> y1:mean.x        0.4742    0.06703
#> y1:mean.z        0.6232    0.11037
#> y1:mean.nu       0.4708    0.37346
#> y1:sigma         1.0413    0.03135
#> y1:sd_b          0.7910    0.03920
#> cfx1:rho         0.5561    0.03321
```

The analytic variance accounts for the estimated first stage and for the
ranks.

## Is the regressor endogenous?

``` r

exog_test(fit)
#> T0: exogeneity test, H0: independent link(s) (cfx1:z_rho) 
#>  test statistic df   p.value                     variance
#>  Wald     275.0  1 9.053e-62 naive (valid for this model)
#>    LR     178.9  1 8.305e-41                   chi-square
#> Reported test (first row): Wald (default = "wald").
```

## Is the copula correction strong enough?

Without an instrument, the correction relies only on the regressor’s
within-entity variation not being normal.
[`cf_diagnostics()`](https://brassbe1982.github.io/PanelAI/reference/cf_diagnostics.md)
measures this and warns when the number of effective rows is too small.

``` r

cf_diagnostics(fit, R = 49)
#> Non-normality diagnostic of the within residual
#>  group rows kappa  VIF n_eff  skew exkurt skew_raw exkurt_raw p.value
#>  T = 3 1200 0.031 32.2  37.2 0.697   2.89     1.71       5.78    0.02
#> p.value: parametric bootstrap of kappa under normal innovations (R = 49).
#> skew_raw, exkurt_raw: implied by iid innovations.
#> n_eff = rows x kappa; weak-identification warning below 100.
#> Share of tied values of x: 0
#> Warning: the copula correction is weakly identified: effective rows n_eff = rows x kappa = 37, below 100 (kappa = 0.031, variance inflation 32 relative to OLS without endogeneity)
```

The warning matters here. In this sample the non-normality alone is too
weak, so the estimate above relies on the instrument. A fit without
`instruments` would be a sensitivity analysis only.

## Four estimators

| Call | Identified by |
|----|----|
| `instruments = NULL` | non-normality only |
| `instruments = "q"` | the exclusion of the instrument and non-normality |
| `instruments = "q", flexible_control = TRUE` | the exclusion of the instrument |
| `instruments = "q", include_instruments = TRUE` | non-normality only; the instrument also enters the outcome |

The last one gives a test of the exclusion restriction,
[`cf_test()`](https://brassbe1982.github.io/PanelAI/reference/cf_test.md).
The diagnostic does not detect a failure of the copula assumption
itself, so compare the estimators before you rely on one.

## Average partial effect

``` r

ape(fit, "y1", "x")
#>   outcome variable quantity  estimate  std.error
#> 1      y1        x     E[y] 0.4558398 0.04644888
```
