# Methods for fitted panel models

Extractors and printing for objects returned by
[`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
and its wrappers.

## Usage

``` r
# S3 method for class 'panelai_fit'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_fit'
summary(object, type = NULL, ...)

# S3 method for class 'summary.panelai_fit'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'panelai_fit'
coef(object, ...)

# S3 method for class 'panelai_fit'
vcov(object, type = NULL, ...)

# S3 method for class 'panelai_fit'
nobs(object, ...)

# S3 method for class 'panelai_fit'
residuals(object, ...)

# S3 method for class 'panelai_fit'
fitted(object, ...)

# S3 method for class 'panelai_fit'
predict(object, newdata = NULL, ...)
```

## Arguments

- x, object:

  A `panelai_fit`.

- digits:

  Number of significant digits to print.

- ...:

  Not used.

- type:

  Variance type for [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html): `NULL` (the type
  chosen when fitting) or one of the types the model accepts
  (`"conventional"`, `"cluster"`, `"cluster_ss"` for the least squares
  models; see
  [`panel_models()`](https://brassbe1982.github.io/PanelAI/reference/panel_models.md)).
  Mean group fits have only `"mg"`.

- newdata:

  Optional data frame for
  [`predict()`](https://rdrr.io/r/stats/predict.html). Supported for
  pooled, between, random effects and one-way within fits (the latter
  needs the entity column and returns `NA` for entities not in the
  estimation sample).

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html): named numeric vector.
[`vcov()`](https://rdrr.io/r/stats/vcov.html): matrix.
[`nobs()`](https://rdrr.io/r/stats/nobs.html): integer.
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`predict()`](https://rdrr.io/r/stats/predict.html): numeric vectors.
[`summary()`](https://rdrr.io/r/base/summary.html): an object of class
`summary.panelai_fit` holding the coefficient table.
[`print()`](https://rdrr.io/r/base/print.html) methods return their
argument invisibly.

## Details

[`residuals()`](https://rdrr.io/r/stats/residuals.html) returns the
residuals of the transformed regression (entity demeaned for within
fits, quasi-demeaned for random effects and Mundlak fits, differenced
rows for first differences, one per entity for between fits, stacked
entity residuals for mean group fits).
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns fitted
values on the scale of the response: `y - residuals` for pooled, within
(including the estimated effects) and mean group fits, the linear
predictor `z'delta` for random effects and Mundlak fits, the fitted
differences for first differences and the fitted entity means for
between fits. [`nobs()`](https://rdrr.io/r/stats/nobs.html) is the
number of rows `n` of the estimation sample.

## Examples

``` r
set.seed(1)
d <- expand.grid(t = 1:5, id = 1:15)
d$x <- rnorm(nrow(d))
d$y <- 2 + d$x + rnorm(15)[d$id] + rnorm(nrow(d))
m <- panel_re(y ~ x, d, id = "id", time = "t")
m
#> Random effects (Swamy-Arora) 
#> Call: panel_re(formula = y ~ x, data = d, id = "id", time = "t")
#> N = 15, n = 75, balanced, T = 5
#> Variance components: idios = 0.7646, id = 0.6431
#> 
#> Coefficients:
#> (Intercept)           x 
#>       1.946       0.956 
summary(m, type = "cluster")
#> Random effects (Swamy-Arora) 
#> Call: panel_re(formula = y ~ x, data = d, id = "id", time = "t")
#> N = 15, n = 75, balanced; residual df = 73
#> Variance: cluster-robust by entity (c = 1)
#> Variance components: idios = 0.7646, id = 0.6431
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  1.94584    0.22065   8.819   <2e-16 ***
#> x            0.95596    0.09614   9.943   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
coef(m)
#> (Intercept)           x 
#>   1.9458420   0.9559593 
vcov(m, type = "cluster_ss")
#>               (Intercept)             x
#> (Intercept)  0.0528777095 -0.0008157498
#> x           -0.0008157498  0.0100388491
nobs(m)
#> [1] 75
head(residuals(m))
#> [1] -0.8838719  0.9021932  0.8098385  0.4567085  1.2875828  0.6842889
head(fitted(m))
#>        1        2        3        4        5        6 
#> 1.346978 2.121398 1.147015 3.470866 2.260838 1.161508 
predict(m, newdata = data.frame(x = c(0, 1)))
#> [1] 1.945842 2.901801
```
