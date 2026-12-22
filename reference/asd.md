# Average state dependence (Model C)

`ASD(from, to)`: the average over the modelled rows (`t >= 2`) of
`mbar(etat_it + g(to)' lambda) - mbar(etat_it + g(from)' lambda)`, where
`etat_it` is the fixed part of the index without the lag term and `mbar`
the conditional mean integrated over the random effect. For a binary
outcome this is the average partial effect of the lag of Wooldridge
(2005). Under `split = "total"` the composite scale is used with no
random effect; the value is the same as under the full model, of which
the total form is a reparametrisation. The ASD is identified with three
waves.

## Usage

``` r
asd(fit, from = NULL, to = NULL, population = FALSE)
```

## Arguments

- fit:

  A
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit.

- from, to:

  Values of the previous outcome. Defaults: 0 and 1 (probit, Gaussian),
  the first and last category (ordered probit, one value per category
  probability), 0 and the median positive outcome (counts, Tobit).

- population:

  Logical: add the sampling variation of the regressors (the
  influence-function variance of the population estimand, as for
  [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md) of
  Model B).

## Value

A data frame with `quantity`, `from`, `to`, `estimate`, `std.error`.

## Examples

``` r
d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 4)
fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                    n_starts = 1)
asd(fit)
#>   quantity from to  estimate std.error
#> 1 P(y = 1)    0  1 0.0782683 0.1438854
```
