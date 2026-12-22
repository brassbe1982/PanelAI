# Hausman test: contrast and regression (Mundlak) forms

The contrast form compares a within fit and a random effects fit,
`H = |d' (V_W - V_RE)^-1 d|` with `d` the difference of the coefficients
on the time-varying regressors and the conventional variances of both
fits (as [`plm::phtest()`](https://rdrr.io/pkg/plm/man/phtest.html)).
The regression form is the Wald statistic for `xi = 0` in the Mundlak
regression, `H_M = xi' V(xi)^-1 xi`, with the conventional or a
cluster-robust variance; with `vcov = "cluster"` it is valid under
heteroskedasticity and serial correlation.

## Usage

``` r
panel_hausman(x, ...)

# S3 method for class 'panelai_fit'
panel_hausman(x, y, ...)

# S3 method for class 'formula'
panel_hausman(
  x,
  data,
  id = NULL,
  time = NULL,
  method = c("contrast", "regression"),
  vcov = "conventional",
  aux_intercept = c("quasi", "constant"),
  ...
)
```

## Arguments

- x:

  Either a within fit from
  [`panel_fe()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  (then `y` is the random effects fit from
  [`panel_re()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)),
  or a formula.

- ...:

  Not used.

- y:

  A `panelai_fit` of the random effects model.

- data, id, time:

  Data and panel identifiers, as in
  [`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md).

- method:

  `"contrast"` (classical) or `"regression"` (Mundlak form).

- vcov:

  Variance type for the regression form: `"conventional"`, `"cluster"`
  or `"cluster_ss"`. The contrast form always uses the conventional
  variances.

- aux_intercept:

  `"quasi"` (default; the Mundlak regression) or `"constant"` (the
  auxiliary regression of `plm`).

## Value

An object of class `htest` with `statistic` (chi-square), `parameter`
(degrees of freedom, the number of time-varying regressors), `p.value`,
`method`, `data.name` and `alternative`. The contrast form also returns
`pd`, a logical saying whether `V_W - V_RE` is positive definite (a
warning is given if not); the regression form returns `estimate` (the
tested coefficients) and `vcov_type`.

## Details

In unbalanced panels `plm::phtest(method = "aux")` replaces the
quasi-demeaned intercept `1 - theta_i` by an ordinary constant. That
auxiliary regression is available with `aux_intercept = "constant"`; the
default `"quasi"` is the Mundlak regression itself. Both give the same
statistic in balanced panels.

## References

Hausman, J. A. (1978). Specification tests in econometrics.
Econometrica, 46, 1251-1271.
[doi:10.2307/1913827](https://doi.org/10.2307/1913827)

## Examples

``` r
set.seed(2)
d <- expand.grid(t = 1:5, id = 1:30)
a <- rnorm(30)[d$id]
d$x <- 0.7 * a + rnorm(nrow(d))
d$y <- 1 + d$x + a + rnorm(nrow(d))
fe <- panel_fe(y ~ x, d, id = "id", time = "t")
re <- panel_re(y ~ x, d, id = "id", time = "t")
panel_hausman(fe, re)
#> 
#>  Hausman test (contrast form)
#> 
#> data:  y ~ x
#> chisq = 2156.2, df = 1, p-value < 2.2e-16
#> alternative hypothesis: one model is inconsistent
#> sample estimates:
#>          x 
#> -0.1948371 
#> 
panel_hausman(y ~ x, d, id = "id", time = "t", method = "regression",
              vcov = "cluster")
#> 
#>  Regression-based Hausman test (Mundlak form), vcov = cluster
#> 
#> data:  y ~ x
#> chisq = 37.289, df = 1, p-value = 1.018e-09
#> alternative hypothesis: one model is inconsistent
#> sample estimates:
#>   x.mean 
#> 1.073069 
#> 
```
