# Methods for Model B fits

Printing, summaries and extractors for objects returned by
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
(class `c("panelai_fit", "panelai_mcopula")`).

## Usage

``` r
# S3 method for class 'panelai_mcopula'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_mcopula'
coef(object, scale = c("link", "natural"), ...)

# S3 method for class 'panelai_mcopula'
vcov(object, type = NULL, scale = c("link", "natural"), ...)

# S3 method for class 'panelai_mcopula'
logLik(object, ...)

# S3 method for class 'panelai_mcopula'
summary(object, type = NULL, ...)

# S3 method for class 'summary.panelai_mcopula'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_mcopula'
predict(object, newdata = NULL, type = c("response", "link"), ...)
```

## Arguments

- x, object:

  A `panelai_mcopula` fit.

- digits:

  Digits to print.

- ...:

  Not used.

- scale:

  `"link"` or `"natural"`.

- type:

  Variance type for [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html): `NULL` (the type
  chosen when fitting), `"sandwich"` or `"hessian"` (ML only). For
  [`predict()`](https://rdrr.io/r/stats/predict.html): `"response"`
  (marginal means) or `"link"` (fixed parts `w'gamma` of the indices).

- newdata:

  Optional data frame for
  [`predict()`](https://rdrr.io/r/stats/predict.html).

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html): named vector.
[`vcov()`](https://rdrr.io/r/stats/vcov.html): matrix.
[`logLik()`](https://rdrr.io/r/stats/logLik.html): a `logLik` object.
[`summary()`](https://rdrr.io/r/base/summary.html): an object of class
`summary.panelai_mcopula`.
[`predict()`](https://rdrr.io/r/stats/predict.html): `n x K` matrix.
[`print()`](https://rdrr.io/r/base/print.html) methods return their
argument invisibly.

## Details

`coef(scale = "link")` returns the estimates on the unconstrained scale
of the optimisation; `scale = "natural"` returns standard deviations,
the dispersion, thresholds, correlations, copula parameters and, for
three outcomes, the implied random-effect correlation of the second pair
and (Gaussian and t vines) the implied copula correlation of the
non-pivot pair. Natural-scale standard errors are delta-method standard
errors from the analytic Jacobian of the links. No Wald standard error
is reported for the degrees of freedom `nu` of a t copula; use
[`profile_nu()`](https://brassbe1982.github.io/PanelAI/reference/profile_nu.md).

[`logLik()`](https://rdrr.io/r/stats/logLik.html) has `df` equal to the
number of free parameters and `nobs` equal to the number of entities `N`
(the independent units), so [`BIC()`](https://rdrr.io/r/stats/AIC.html)
uses `log(N)`. [`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the
number of rows `n`.
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns the
`n x K` matrix of marginal means `E[y_k | x]` (integrated over the
random effect; expected category code for ordered outcomes),
[`residuals()`](https://rdrr.io/r/stats/residuals.html) the response
minus that matrix, and
[`predict()`](https://rdrr.io/r/stats/predict.html) the marginal means
or the fixed parts of the indices, also for new data (which must contain
the entity column when Mundlak means are used; the means and `Ti` are
computed within `newdata`, from the rows that the listwise rule of the
fit would keep: every regressor observed, and every outcome that
`newdata` contains observed, so that `predict(fit, newdata = data)`
equals `fitted(fit)` on the estimation sample; with `cre_ti`, every
entity must have a value of `Ti` that the estimation sample had).

## Examples

``` r
d <- panel_mcopula_sim(N = 50, T = 3, margins = c("gaussian", "poisson"),
                       copula = "frank", seed = 3)
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "poisson"), copula = "frank",
                     n_starts = c(margin = 1, dep = 1))
#> Warning: Quadrature check: the log-likelihood changes by 0.0142 with 15 nodes per dimension (threshold 0.01 = max(tol_abs, tol_per_entity * N)); the largest change for one entity is 0.00467; increase `nq`.
coef(fit)
#> y1:(Intercept)          y1:x1          y1:x2     y1:mean.x1     y1:mean.x2 
#>     0.77019894     0.88749856    -0.86286286     0.45775120     0.82155396 
#>   y1:log_sigma    y1:log_sd_b y2:(Intercept)          y2:x1          y2:x2 
#>     0.08707747    -0.25822322     0.32897078     0.43341297    -0.28904620 
#>     y2:mean.x1     y2:mean.x2    y2:log_sd_b        re:z_12    cop12:theta 
#>     0.19277221    -0.04132558    -0.57118415     0.18040028     6.68978162 
coef(fit, scale = "natural")
#> y1:(Intercept)          y1:x1          y1:x2     y1:mean.x1     y1:mean.x2 
#>     0.77019894     0.88749856    -0.86286286     0.45775120     0.82155396 
#>       y1:sigma        y1:sd_b y2:(Intercept)          y2:x1          y2:x2 
#>     1.09098120     0.77242279     0.32897078     0.43341297    -0.28904620 
#>     y2:mean.x1     y2:mean.x2        y2:sd_b        re:r_12    cop12:theta 
#>     0.19277221    -0.04132558     0.56485617     0.17846842     6.68978162 
logLik(fit)
#> 'log Lik.' -447.845 (df=15)
AIC(fit)
#> [1] 925.69
BIC(fit)
#> [1] 954.3703
nobs(fit)
#> [1] 150
head(fitted(fit))
#>               y1        y2
#> [1,]  0.68880658 1.5889681
#> [2,]  0.60465385 1.5249910
#> [3,] -0.86236541 0.7449521
#> [4,]  0.09770709 0.8536551
#> [5,]  0.40849929 0.9935692
#> [6,]  2.74512648 3.1100796
# \donttest{
summary(fit)
#> Multivariate copula panel regression (Model B) 
#> Call: panel_mcopula(formula = cbind(y1, y2) ~ x1 + x2, data = d, id = "id", 
#>     time = "time", margins = c("gaussian", "poisson"), copula = "frank", 
#>     n_starts = c(margin = 1, dep = 1))
#> Outcomes: y1 (gaussian), y2 (poisson)
#> Copula: frank
#> Random effects: correlated; CRE: mundlak
#> Method: IFM (two-step); N = 50, n = 150, balanced, T = 3
#> Log-likelihood: -447.84498; regular maximum: yes
#> Variance: Godambe (IFM sandwich, stacked entity scores)
#> AIC = 925.68995, BIC = 954.3703 (15 free parameters; BIC with N entities)
#> Diagnostics of the reported run: code 0 (optim), max|score|/N = 1.1e-07, Newton decrement = 3.7e-12, min eigenvalue (scaled -H) = 0.8, max link SE = 0.2
#> Runs: 1, regular: 1; runs reaching the best value (within 1e-4): 1
#> Quadrature: nq = 7 (adaptive); delta_loglik = 0.0142 (threshold 0.01; largest entity change 0.00467); delta_pivot = NA; fallbacks = 0
#> 
#> Link scale:
#>                Estimate Std. Error z value Pr(>|z|)    
#> y1:(Intercept)  0.77020    0.26679   2.887 0.003890 ** 
#> y1:x1           0.88750    0.10791   8.225  < 2e-16 ***
#> y1:x2          -0.86286    0.18246  -4.729 2.25e-06 ***
#> y1:mean.x1      0.45775    0.18648   2.455 0.014100 *  
#> y1:mean.x2      0.82155    0.45243   1.816 0.069391 .  
#> y1:log_sigma    0.08708    0.06734   1.293 0.195981    
#> y1:log_sd_b    -0.25822    0.18772  -1.376 0.168964    
#> y2:(Intercept)  0.32897    0.19404   1.695 0.090006 .  
#> y2:x1           0.43341    0.07934   5.463 4.69e-08 ***
#> y2:x2          -0.28905    0.17353  -1.666 0.095770 .  
#> y2:mean.x1      0.19277    0.21433   0.899 0.368429    
#> y2:mean.x2     -0.04133    0.36145  -0.114 0.908973    
#> y2:log_sd_b    -0.57118    0.16290  -3.506 0.000454 ***
#> re:z_12         0.18040    0.24648   0.732 0.464226    
#> cop12:theta     6.68978    1.03758   6.447 1.14e-10 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Natural scale (delta-method standard errors):
#>                Estimate Std. Error
#> y1:(Intercept)  0.77020    0.26679
#> y1:x1           0.88750    0.10791
#> y1:x2          -0.86286    0.18246
#> y1:mean.x1      0.45775    0.18648
#> y1:mean.x2      0.82155    0.45243
#> y1:sigma        1.09098    0.07347
#> y1:sd_b         0.77242    0.14500
#> y2:(Intercept)  0.32897    0.19404
#> y2:x1           0.43341    0.07934
#> y2:x2          -0.28905    0.17353
#> y2:mean.x1      0.19277    0.21433
#> y2:mean.x2     -0.04133    0.36145
#> y2:sd_b         0.56486    0.09201
#> re:r_12         0.17847    0.23863
#> cop12:theta     6.68978    1.03758
#> Note: tau and tail dependence describe the latent copula; they are not the Kendall's tau of the observed outcomes.
vcov(fit)[1:3, 1:3]
#>                y1:(Intercept)        y1:x1        y1:x2
#> y1:(Intercept)    0.071175261 -0.010101896 -0.002053375
#> y1:x1            -0.010101896  0.011643689 -0.002401426
#> y1:x2            -0.002053375 -0.002401426  0.033290019
predict(fit, newdata = d[d$id <= 3, ])
#>                y1        y2
#>  [1,]  0.68880658 1.5889681
#>  [2,]  0.60465385 1.5249910
#>  [3,] -0.86236541 0.7449521
#>  [4,]  0.09770709 0.8536551
#>  [5,]  0.40849929 0.9935692
#>  [6,]  2.74512648 3.1100796
#>  [7,]  1.07320074 1.5742061
#>  [8,]  1.67733176 2.1144200
#>  [9,]  2.10514493 2.2827223
# }
```
