# Methods for Model D fits

Printing, summaries and extractors for objects returned by
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
(class `c("panelai_fit", "panelai_cfcopula")`). The coefficients are on
the link scale (names as in
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md));
`coef(scale = "natural")` gives standard deviations, correlations and
copula parameters. `vcov(type = )` returns the analytic two-step, the
naive or the bootstrap variance.
[`summary()`](https://rdrr.io/r/base/summary.html) prints both scales,
the estimator, the first-stage summary and, for the copula-only
estimators (E1, E4), the non-normality diagnostic with its warnings. For
E2 the coefficients of the flexible control (`cf.*`, their means) and
the intercept are nuisance coefficients of a series approximation: their
standard errors hold the knots fixed, so
[`summary()`](https://rdrr.io/r/base/summary.html) prints them without z
and p values. [`logLik()`](https://rdrr.io/r/stats/logLik.html) is the
log-likelihood at the estimate: for one outcome the maximised
likelihood, for two outcomes the joint log-likelihood at the IFM
estimate (`method = "ifm"`) or its maximum (`"ml"`), always with the
control's density factor 1.
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns the
marginal means of the outcomes (structural: the control integrated out),
[`residuals()`](https://rdrr.io/r/stats/residuals.html) the outcomes
minus these.

## Usage

``` r
# S3 method for class 'panelai_cfcopula'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_cfcopula'
coef(object, scale = c("link", "natural"), ...)

# S3 method for class 'panelai_cfcopula'
vcov(object, type = NULL, scale = c("link", "natural"), ...)

# S3 method for class 'panelai_cfcopula'
logLik(object, ...)

# S3 method for class 'panelai_cfcopula'
summary(object, type = NULL, ...)

# S3 method for class 'summary.panelai_cfcopula'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_cfcopula'
confint(object, parm, level = 0.95, method = c("wald", "percentile"), ...)

# S3 method for class 'panelai_cfcopula'
predict(object, newdata = NULL, ...)
```

## Arguments

- x, object:

  A `panelai_cfcopula` fit.

- digits:

  Digits to print.

- ...:

  Not used.

- scale:

  `"link"` or `"natural"`.

- type:

  Variance type: `NULL` (that of the fit), `"analytic"`, `"naive"` or
  `"bootstrap"` (if computed).

- parm:

  Parameters (names or positions); default all.

- level:

  Confidence level.

- method:

  `"wald"` (estimate +- quantile x standard error of the fit's variance)
  or `"percentile"` (percentiles of the bootstrap estimates; fits with
  `vcov = "bootstrap"` only).

- newdata:

  Not supported (the control needs the first stage of the estimation
  sample); `NULL` only.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html): named vector;
[`vcov()`](https://rdrr.io/r/stats/vcov.html): matrix;
[`logLik()`](https://rdrr.io/r/stats/logLik.html): `logLik` object;
[`summary()`](https://rdrr.io/r/base/summary.html): object of class
`summary.panelai_cfcopula`;
[`predict()`](https://rdrr.io/r/stats/predict.html): `n x K` matrix of
marginal means.

## Examples

``` r
d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 6)
fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                   instruments = "q", margins = "gaussian",
                   vcov = "naive", n_starts = c(margin = 1),
                   control = list(diag_R = 0))
coef(fit)
#> y1:(Intercept)           y1:x           y1:z      y1:mean.x      y1:mean.z 
#>      1.1265943      0.4271939      0.7994892      0.4183393      0.7439526 
#>     y1:mean.nu   y1:log_sigma    y1:log_sd_b     cfx1:z_rho 
#>     -1.3144283      0.0395456     -0.2225679      0.4635625 
coef(fit, scale = "natural")
#> y1:(Intercept)           y1:x           y1:z      y1:mean.x      y1:mean.z 
#>      1.1265943      0.4271939      0.7994892      0.4183393      0.7439526 
#>     y1:mean.nu       y1:sigma        y1:sd_b       cfx1:rho 
#>     -1.3144283      1.0403379      0.8004606      0.4329833 
logLik(fit)
#> 'log Lik.' -278.6038 (df=9)
# \donttest{
summary(fit)
#> Copula control function in a CRE copula panel (Model D) 
#> Call: panel_cfcop(formula = y1 ~ x + z, data = d, id = "id", time = "time", 
#>     endog = "x", instruments = "q", margins = "gaussian", vcov = "naive", 
#>     n_starts = c(margin = 1), control = list(diag_R = 0))
#> Estimator: E3 (joint: instruments and copula)
#> Outcomes: y1 (gaussian); endogenous regressor: x; instruments: q
#> Endogeneity link: gaussian
#> Control: within residual ranked by T_i group
#> Method: maximum likelihood; N = 60, n = 180, balanced, T = 3
#> Log-likelihood: -278.60376; regular maximum: yes
#> Variance: naive (control treated as data; valid only for T0, and only in the cases of ?exog_test)
#> First stage: within R^2 = 0.4483; instrument coefficient(s): q = 0.8098
#> 
#> Link scale:
#>                Estimate Std. Error z value Pr(>|z|)    
#> y1:(Intercept)  1.12659    0.12587   8.950  < 2e-16 ***
#> y1:x            0.42719    0.10601   4.030 5.58e-05 ***
#> y1:z            0.79949    0.11821   6.763 1.35e-11 ***
#> y1:mean.x       0.41834    0.15885   2.634  0.00845 ** 
#> y1:mean.z       0.74395    0.31030   2.398  0.01651 *  
#> y1:mean.nu     -1.31443    0.93134  -1.411  0.15815    
#> y1:log_sigma    0.03955    0.06704   0.590  0.55524    
#> y1:log_sd_b    -0.22257    0.10429  -2.134  0.03283 *  
#> cfx1:z_rho      0.46356    0.11393   4.069 4.72e-05 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Natural scale (delta-method standard errors):
#>                Estimate Std. Error
#> y1:(Intercept)   1.1266    0.12587
#> y1:x             0.4272    0.10601
#> y1:z             0.7995    0.11821
#> y1:mean.x        0.4183    0.15885
#> y1:mean.z        0.7440    0.31030
#> y1:mean.nu      -1.3144    0.93134
#> y1:sigma         1.0403    0.06974
#> y1:sd_b          0.8005    0.08348
#> cfx1:rho         0.4330    0.09257
# }
```
