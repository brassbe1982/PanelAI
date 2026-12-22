# Classical panel models (Model A)

Model A holds the standard linear panel estimators. One engine,
[`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md),
fits them all, and each has a wrapper such as
[`panel_fe()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
or
[`panel_re()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md).

``` r

library(PanelAI)
set.seed(42)
d <- expand.grid(year = 1:6, firm = 1:150)
effect <- rnorm(150)[d$firm]
d$x <- 0.5 * effect + rnorm(nrow(d))
d$y <- 1 + 0.5 * d$x + effect + rnorm(nrow(d))
```

The true slope is 0.5, and `x` is correlated with the firm effect.

## The estimators side by side

``` r

f <- y ~ x
fits <- list(
  pooled  = panel_pooled(f, d, id = "firm", time = "year"),
  within  = panel_fe(f, d, id = "firm", time = "year"),
  between = panel_between(f, d, id = "firm", time = "year"),
  fd      = panel_fd(f, d, id = "firm", time = "year"),
  random  = panel_re(f, d, id = "firm", time = "year"),
  mundlak = panel_mundlak(f, d, id = "firm", time = "year")
)
round(sapply(fits, function(m) coef(m)[["x"]]), 3)
#>  pooled  within between      fd  random mundlak 
#>   0.877   0.494   1.613   0.511   0.641   0.494
```

The within and Mundlak slopes are equal. The Mundlak regression adds the
firm means of `x`, which absorb the correlation with the firm effect.

## Clustered standard errors

`"conventional"` is the default variance. Use a clustered one whenever
serial correlation or heteroskedasticity is possible. You can switch
after fitting.

``` r

summary(fits$mundlak, type = "cluster")
#> Mundlak correlated random effects 
#> Call: panel_mundlak(formula = f, data = d, id = "firm", time = "year")
#> N = 150, n = 900, balanced; residual df = 897
#> Variance: cluster-robust by entity (c = 1)
#> Variance components: idios = 0.9844, id = 0.4009
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  1.02729    0.06087   16.88   <2e-16 ***
#> x            0.49407    0.03381   14.61   <2e-16 ***
#> x.mean       1.11903    0.10540   10.62   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

[`panel_models()`](https://brassbe1982.github.io/PanelAI/reference/panel_models.md)
lists every model with the variance types it accepts.

## Fixed or random effects?

``` r

panel_hausman(fits$within, fits$random)
#> 
#>  Hausman test (contrast form)
#> 
#> data:  y ~ x
#> chisq = 1206.3, df = 1, p-value < 2.2e-16
#> alternative hypothesis: one model is inconsistent
#> sample estimates:
#>          x 
#> -0.1468116
panel_hausman(f, d, id = "firm", time = "year",
              method = "regression", vcov = "cluster")
#> 
#>  Regression-based Hausman test (Mundlak form), vcov = cluster
#> 
#> data:  y ~ x
#> chisq = 112.71, df = 1, p-value < 2.2e-16
#> alternative hypothesis: one model is inconsistent
#> sample estimates:
#>   x.mean 
#> 1.119033
```

The contrast form compares the two sets of slopes. Its statistic can
come with a warning, because the difference of the two variances need
not be positive in a given sample. The second form tests the Mundlak
terms. With a clustered variance it remains valid under
heteroskedasticity and serial correlation.

## Cross-section dependence

A shock common to all entities makes their errors correlated.
[`panel_cd()`](https://brassbe1982.github.io/PanelAI/reference/panel_cd.md)
computes the Pesaran CD test. In long panels,
[`panel_ccemg()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
allows for common factors and for slopes that differ across entities.

``` r

set.seed(3)
long <- expand.grid(t = 1:30, id = 1:20)
shock <- rnorm(30)[long$t]
long$x <- rnorm(nrow(long)) + 0.5 * shock
long$y <- 1 + long$x + shock + rnorm(nrow(long))
panel_cd(panel_fe(y ~ x, long, id = "id", time = "t"))
#> 
#>  Pesaran CD test for cross-sectional dependence
#> 
#> data:  y ~ x
#> z = 21.223, p-value < 2.2e-16
#> alternative hypothesis: cross-sectional dependence
panel_ccemg(y ~ x, long, id = "id", time = "t")
#> CCE mean group 
#> Call: panel_ccemg(formula = y ~ x, data = long, id = "id", time = "t")
#> N = 20, n = 600, balanced, T = 30
#> 
#> Coefficients:
#> (Intercept)           x       y.bar       x.bar 
#>    0.004507    0.983570    1.004123   -0.982439
```
