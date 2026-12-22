# Profile likelihood of the t-copula degrees of freedom (Model B)

For a
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
fit with a t copula, refits the other parameters (for IFM fits the
dependence parameters) with `nu` fixed at each value of `grid` and
returns the profile log-likelihood and the likelihood-ratio confidence
set `{nu: 2 (max - loglik(nu)) <= qchisq(level, 1)}`. No Wald interval
is reported for `nu` because it is weakly identified.

## Usage

``` r
profile_nu(fit, grid = c(2.5, 3, 4, 6, 8, 12, 20, 50, 100), level = 0.95)
```

## Arguments

- fit:

  A `panelai_mcopula` fit with a t copula.

- grid:

  Values of `nu` (greater than 2).

- level:

  Confidence level.

## Value

A data frame with columns `nu`, `loglik`, `lr`, `in_set`, of class
`mcop_profile`, with attributes `set` (range of the grid values in the
set) and `loglik_max`.

## Examples

``` r
# \donttest{
d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "gaussian"),
                       copula = "t", seed = 7)
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "gaussian"), copula = "t",
                     n_starts = c(margin = 1, dep = 1))
profile_nu(fit, grid = c(3, 5, 10, 30))
#> Profile log-likelihood of nu (95% likelihood-ratio set):
#>  nu    loglik          lr in_set
#>   3 -549.7094 2.624469316   TRUE
#>   5 -548.7195 0.644638629   TRUE
#>  10 -548.4005 0.006573852   TRUE
#>  30 -548.5150 0.235676396   TRUE
#> Set over the grid: [3, 30]
# }
```
