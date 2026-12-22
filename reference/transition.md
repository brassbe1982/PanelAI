# Transition probabilities (Model C)

`P(y_t = j | y_{t-1} = k, x)` averaged over the random effect given
`(y_i1, x_i)`, for discrete outcomes (probit, ordered probit). The
structural version holds the disturbance at its marginal (uniform)
distribution, averaged over the modelled rows; the observed version
conditions on the event of the previous period, so it includes the
heterogeneity and the serial dependence; it is computed at the second
modelled period (wave 3) for the entities with three or more waves.

## Usage

``` r
transition(fit, newdata = NULL)
```

## Arguments

- fit:

  A
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit.

- newdata:

  Not supported (must be `NULL`).

## Value

A data frame with `from`, `to`, `structural`, `observed`.

## Details

Under `initial = "heckman"` the random effect is not independent of
`y_i1`, and the structural version averages over its marginal
distribution `N(0, sd_b^2)` (the average structural transition
probability over the rows of waves `t >= 2`), not over its distribution
given `(y_i1, x_i)`; the observed version is `NA` because the pair
probabilities it needs are computed for the Wooldridge model only.

## Examples

``` r
d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 6)
fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                    n_starts = 1)
transition(fit)
#>   from to structural  observed
#> 1    0  0  0.5007839 0.7955801
#> 2    0  1  0.4992161 0.2044199
#> 3    1  0  0.3326557 0.1395073
#> 4    1  1  0.6673443 0.8604927
```
