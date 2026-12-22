# Average partial effects of a Model D fit

Structural average partial effects: Model B's formulas
([`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md)) at
the parameters of Model D, with the control integrated out (the latent
uniform at its marginal law), for the endogenous regressor and the
exogenous regressors. `ape(fit, ...)` on a Model D fit calls
`cf_ape(fit, ..., hold = "none")`. `hold = "control"` gives the
conditional effect at the observed control (labelled "not structural"),
for the Gaussian link and latent-normal margins (Gaussian, probit,
ordered probit, Tobit) and a regressor entering its own column only: the
conditional index is `eta + sigma rho nu` with the disturbance scale
`sigma sqrt(1 - rho^2)`. For E2 the flexible control columns are held at
their observed values. Standard errors: delta method with the variance
of the fit (two-step, bootstrap or naive as chosen); `population = TRUE`
uses the two-step influence functions.

## Usage

``` r
cf_ape(
  fit,
  outcome,
  variable,
  hold = c("none", "control"),
  population = FALSE,
  type = c("auto", "continuous", "discrete")
)
```

## Arguments

- fit:

  A `panelai_cfcopula` fit.

- outcome:

  Outcome name or position.

- variable:

  Regressor (as in
  [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md)).

- hold:

  `"none"` (structural) or `"control"`.

- population, type:

  As in
  [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md).

## Value

A data frame as
[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md).

## Examples

``` r
d <- panel_cfcop_sim(N = 60, T = 3, margins = "probit", seed = 7)
fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                   instruments = "q", margins = "probit",
                   vcov = "naive", n_starts = c(margin = 1),
                   control = list(diag_R = 0))
cf_ape(fit, "y1", "x")
#>   outcome variable quantity   estimate  std.error
#> 1      y1        x P(y = 1) 0.07679881 0.03841776
# \donttest{
cf_ape(fit, "y1", "x", hold = "control")
#>   outcome variable      quantity   estimate  std.error
#> 1      y1        x P(y = 1 | nu) 0.07318637 0.03631219
# }
```
