# Persistence decomposition (Model C)

Observed persistence at the second modelled period (wave 3),
`OP_i = P(y_i3 in A | y_i2 in A, y_i1, x_i) - P(y_i3 in A | y_i2 not in A, y_i1, x_i)`,
averaged over the entities with at least three waves, and its Shapley
decomposition into state dependence (`SD`: the lag term of the period-3
index deleted, `lambda = 0`), heterogeneity (`H`: `b_i` replaced by
independent per-period draws) and serial dependence (`S`: the chain
replaced by independent uniforms). Under `split = "total"` `H` and `S`
are merged into one player `R` (residual persistence), whose share is
identified; the three-component decomposition is identified only through
entities with four or more waves or by functional form.

## Usage

``` r
persistence(
  fit,
  event = NULL,
  nq = 21L,
  se = TRUE,
  method = c("auto", "numeric")
)

# S3 method for class 'dyncop_persistence'
print(x, digits = 4, ...)
```

## Arguments

- fit:

  A
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit with a probit or ordered probit margin and
  `initial = "wooldridge"`.

- event:

  Ordered probit: the event is `y >= event` (default `J`).

- nq:

  Quadrature nodes for the numerical path.

- se:

  Logical: delta-method standard errors (central differences).

- method:

  `"auto"` (closed form where available) or `"numeric"`.

- x:

  A `dyncop_persistence` object.

- digits:

  Significant digits.

- ...:

  Not used.

## Value

A list of class `dyncop_persistence` with `values` (the game `v(S)` for
every subset), `shapley` (data frame of shares with standard errors),
`OP` and `players`.

## Details

For latent-normal margins with a Gaussian serial copula each `v(S)` is a
bivariate normal probability with correlation `r_S`; otherwise the
probabilities are integrated by Gauss-Hermite quadrature with `nq` nodes
per random effect.

## Examples

``` r
d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 5)
fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                    n_starts = 1)
persistence(fit, se = FALSE)
#> Observed persistence at wave 3 (80 entities): OP = 0.7589
#> Shapley decomposition (SD, R):
#>  component  share std.error fraction
#>         SD 0.3568        NA   0.4701
#>          R 0.4022        NA   0.5299
#> R = heterogeneity and serial dependence merged (split = 'total').
```
