# Simulate panel data from Model B

Simulates a panel with two or three outcomes of mixed type from the
data-generating process of Model B: Mundlak correlated random effects,
multivariate normal random effects across outcomes, and a period copula
(a D-vine with a pivot for three outcomes).

## Usage

``` r
panel_mcopula_sim(
  N = 1000,
  T = 4,
  margins = c("gaussian", "probit"),
  copula = "gaussian",
  rotation = 0,
  pivot = 2,
  truth = NULL,
  design = c("cre_exact", "cre_misspec", "serial"),
  unbalanced = FALSE,
  seed = NULL
)
```

## Arguments

- N:

  Number of entities.

- T:

  Number of periods.

- margins:

  Character vector of length 2 or 3; each one of `"gaussian"`,
  `"probit"`, `"oprobit"` (4 categories), `"poisson"`, `"negbin"`,
  `"tobit"`.

- copula:

  Period copula. Two outcomes: one of `"independence"`, `"gaussian"`,
  `"t"`, `"clayton"`, `"gumbel"`, `"frank"`. Three outcomes:
  `"gaussian"` or `"t"` (the trivariate elliptical copula as a D-vine),
  one family name for all three pair copulas, or
  `list(tree1a = , tree1b = , tree2 = )`.

- rotation:

  Rotation in degrees (0, 90, 180, 270; Clayton and Gumbel only). For
  three outcomes a scalar or a vector named `tree1a`, `tree1b`, `tree2`.

- pivot:

  Three outcomes: position of the pivot outcome.

- truth:

  `NULL` for the default true values, or a list returned by
  [`panel_mcopula_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_truth.md)
  (whose `margins`, `copula`, `rotation` and `pivot` are then used).

- design:

  `"cre_exact"`, `"cre_misspec"` or `"serial"`.

- unbalanced:

  Logical; drop periods at random (see Details).

- seed:

  Optional integer seed. If given, the random number generator state of
  the session is restored on exit.

## Value

A data frame with columns `id`, `time`, `y1`, ..., `yK`, `x1`, `x2`,
sorted by `id` and `time`, with attributes `truth` (the list of
[`panel_mcopula_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_truth.md)),
`latent` (list with `b`, the `N x K` random effects in formula order,
and `U`, the `n x K` period uniforms) and `call`.

## Details

Design `"cre_exact"`: `c_i ~ N(0, 1)`, `x1 = 0.5 c_i + sqrt(0.75) e`,
`x2 = 1{0.4 c_i + v > 0}`; entity means over the kept periods; random
effects `b_i = Lambda z_i`; period uniforms `U_it` from the copula by
conditional inversion; `y = F^{-1}(U; eta)` with `eta = w' gamma + b`.
`"cre_misspec"` adds `0.5 (xbar1_i^2 - mean)` to every entity effect.
`"serial"` gives the independent uniforms used by the conditional
inversion a Gaussian AR(1) dependence over time (coefficient 0.5 on the
normal scale), so that the copula within a period is unchanged.
`unbalanced = TRUE` keeps each `(i, t)` with probability 0.8, at least
one period per entity.

## See also

[`panel_mcopula_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_truth.md)

## Examples

``` r
d <- panel_mcopula_sim(N = 50, T = 3, margins = c("gaussian", "probit"),
                       copula = "frank", seed = 1)
head(d)
#>   id time          y1 y2          x1 x2
#> 1  1    1  2.74232076  0  0.03154290  1
#> 2  1    2  2.30349434  1 -0.85048021  0
#> 3  1    3  1.21228134  1  0.07664656  1
#> 4  2    1 -0.03246466  1 -0.43820874  1
#> 5  2    2  0.55254604  1  0.12829508  1
#> 6  2    3  0.22494458  0  0.07574838  0
d3 <- panel_mcopula_sim(N = 50, T = 3,
                        margins = c("probit", "gaussian", "poisson"),
                        copula = "clayton", pivot = 2, seed = 2)
colMeans(d3[, c("y1", "y2", "y3")])
#>        y1        y2        y3 
#> 0.4266667 0.9315293 1.4800000 
```
