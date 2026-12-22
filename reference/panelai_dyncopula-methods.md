# Methods for Model C fits

`print`, `summary`, `coef`, `vcov`, `logLik` and `predict` for fits of
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md).
`coef(fit)` and `vcov(fit)` are on the link scale (coefficients in the
units of the regressors); `scale = "natural"` gives `sigma`, `sd_b`,
`rho`, `theta`, `r1`, `r2`, `kappa` and the copula parameters on their
natural scale with delta-method variances.
[`residuals()`](https://rdrr.io/r/stats/residuals.html) are response
residuals `y - E[y | w]` of the modelled rows (`fit$resid_index` gives
their entity and wave), and
[`predict()`](https://rdrr.io/r/stats/predict.html) returns `E[y | w]`
(`type = "response"`) or the fixed part of the index (`type = "link"`)
at the observed lag.

## Usage

``` r
# S3 method for class 'panelai_dyncopula'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_dyncopula'
coef(object, scale = c("link", "natural"), ...)

# S3 method for class 'panelai_dyncopula'
vcov(object, type = NULL, scale = c("link", "natural"), ...)

# S3 method for class 'panelai_dyncopula'
logLik(object, ...)

# S3 method for class 'panelai_dyncopula'
summary(object, type = NULL, ...)

# S3 method for class 'summary.panelai_dyncopula'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_dyncopula'
predict(object, newdata = NULL, type = c("response", "link"), ...)
```

## Arguments

- x, object:

  A `panelai_dyncopula` fit.

- digits:

  Number of significant digits.

- ...:

  Not used.

- scale:

  `"link"` or `"natural"`.

- type:

  For [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html): `NULL` (the fitted
  type), `"sandwich"` or `"hessian"`. For
  [`predict()`](https://rdrr.io/r/stats/predict.html): `"response"` or
  `"link"`.

- newdata:

  Not supported for Model C (the lag and initial-condition columns need
  the whole sequence); must be `NULL`.

## Value

See the description; [`summary()`](https://rdrr.io/r/base/summary.html)
returns an object of class `summary.panelai_dyncopula`.

## Examples

``` r
d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 5)
fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                    n_starts = 1)
summary(fit)
#> Dynamic copula panel (Model C) 
#> Call: panel_dyncop(formula = y ~ x, data = d, id = "id", time = "time", 
#>     margin = "probit", n_starts = 1)
#> Outcome: y (probit); lag function: y
#> Serial copula: gaussian; initial conditions: wooldridge
#> split: total (rule: auto -> total: 0 of 80 entities have four or more waves (threshold: at least 200 and 10%))
#> Entities by modelled periods M_i: 2: 80; n4 = 0
#> Source of identification of the split: total residual persistence r1; the split between heterogeneity and serial dependence is not reported (use dependence(fit, implied_split = TRUE))
#> N = 80, modelled rows = 160; log-likelihood: -54.819952; regular maximum: yes
#> Variance: sandwich clustered by entity
#> AIC = 123.6399, BIC = 140.31409 (7 free parameters; BIC with N entities)
#> Quadrature: nq = 11; delta_loglik with 2 nq + 1 nodes = 0
#> 
#> Link scale:
#>             Estimate Std. Error z value Pr(>|z|)  
#> (Intercept) -0.08762    0.23833  -0.368   0.7131  
#> x            0.51624    0.23440   2.202   0.0276 *
#> lag.y        1.30686    0.59360   2.202   0.0277 *
#> ic.y        -0.43202    0.57235  -0.755   0.4504  
#> mean.x       0.37461    0.29886   1.253   0.2100  
#> init.x       0.25715    0.17281   1.488   0.1368  
#> cop:z_r1     0.80746    0.42587   1.896   0.0580 .
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Natural scale (delta-method standard errors):
#>    Estimate Std. Error
#> r1   0.6682     0.2357
#> Note: tau and tail dependence describe the latent serial copula, not the observed outcomes.
coef(fit, scale = "natural")
#> (Intercept)           x       lag.y        ic.y      mean.x      init.x 
#> -0.08761854  0.51624076  1.30685550 -0.43201557  0.37461265  0.25714509 
#>          r1 
#>  0.66818467 
logLik(fit)
#> 'log Lik.' -54.81995 (df=7)
```
