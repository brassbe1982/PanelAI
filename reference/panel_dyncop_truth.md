# True parameter values and simulation of Model C panels

`panel_dyncop_truth()` returns default true values for a margin and
serial copula, on the natural scale and on the link scale of the default
fit (`ic_means = "modelled+initial"`, one regressor `x`), and for
latent-normal margins the `(s, r1, r2)` coordinates of
`split = "total"`. `panel_dyncop_sim()` simulates a panel from them.

## Usage

``` r
panel_dyncop_truth(
  margin = "probit",
  copula = "gaussian",
  rotation = 0,
  design = c("wooldridge_exact", "stationary", "heckman_exact"),
  natural = NULL,
  gas = FALSE,
  gap_power = FALSE
)

panel_dyncop_sim(
  N = 1000,
  T = 4,
  margin = "probit",
  copula = "gaussian",
  rotation = 0,
  truth = NULL,
  design = c("wooldridge_exact", "stationary", "heckman_exact"),
  theta_link = NULL,
  gap = NULL,
  gas = FALSE,
  burnin = 50,
  unbalanced = FALSE,
  T_dist = NULL,
  seed = NULL
)
```

## Arguments

- margin, copula, rotation:

  As in
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md).
  A rotation other than 0 is refused for every family but Clayton and
  Gumbel, as the estimator refuses it; this also holds for the
  `rotation` of a `truth` passed to `panel_dyncop_sim()`.

- design:

  `"wooldridge_exact"`, `"stationary"` or `"heckman_exact"`.

- natural:

  Optional named natural-scale values replacing defaults (names as in
  the `natural` element of the result, e.g. `"lambda"`, `"sd_b"`,
  `"rho"`, `"theta"`, `"rho1"`, `"kappa"`).

- gas:

  Logical: score-driven copula parameter.

- gap_power:

  Logical: the Gaussian copula parameter of a pair is `rho1^gap` (needs
  `gap` in the simulation).

- N, T:

  Entities and waves (maximum number of waves with `T_dist`).

- truth:

  A truth from `panel_dyncop_truth()` (default: built from the other
  arguments).

- theta_link:

  Not used in 0.2.0 (must be `NULL`); see `gap_power`.

- gap:

  `NULL` or a vector of gap values (years); each pair gets one value
  drawn at random, stored in the column `gap`.

- burnin:

  Pre-sample periods of the `"stationary"` design.

- unbalanced:

  Logical: `T_i` uniform on `2..T`.

- T_dist:

  Optional probability vector over `T_i` values, e.g.
  `c("3" = 0.9, "4" = 0.1)`.

- seed:

  Optional seed (the session RNG is restored).

## Value

`panel_dyncop_truth()`: a list with `natural`, `link` (layout of the
default fit), `total` (latent-normal margins: `s`, `r1`, `r2` and the
link vector of `split = "total"`), and the settings.
`panel_dyncop_sim()`: a data frame with columns `id`, `time`, `y`, `x`
(and `gap`), with the truth as attribute `"truth"`.

## Details

Designs: `"wooldridge_exact"` (the model of
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
holds exactly: `y_i1` is drawn first, the random effect is
`a_i = g(y_i1)' xi_1 + xbar_i xi_2 + x_i1 xi_3 + b_i` with `xbar_i` the
mean of `x` over waves `2..T_i`, and the latent uniforms of waves
`2..T_i` form a Markov chain); `"stationary"` (one chain from
`t = -burnin` with `a_i = 0.6 c_i + b_i` and the same index in every
period; the Wooldridge model is then an approximation);
`"heckman_exact"` (the wave-1 index
`pi0 + 0.5 x_i1 + 0.3 xbar_i + kappa b_i` with `xbar_i` over all waves,
the chain starting at wave 1). The regressor is
`x_it = 0.5 c_i + sqrt(0.75) e_it`.

Default truth (probit): intercept -0.3, `beta = 0.5`, `lambda = 0.8`,
`xi_1 = 0.5`, `xi_2 = 0.3`, `xi_3 = 0.1`, `sd_b = 0.8`; Gaussian copula
`rho = 0.4`, Clayton `theta = 0.8`, Gumbel `theta = 1.35`, Frank
`theta = 2.6`; Gaussian margin `sigma = 1`, `lambda = 0.5`; counts
`lambda = 0.3` on `log1p(y)`, intercept -0.2, `xi_1 = 0.2`,
`sd_b = 0.5`; ordered probit with three categories, thresholds -0.2 and
1.3, `lambda = (0.4, 0.8)`, `xi_1 = (0.2, 0.4)`; Tobit
`lambda = (0.3, 0.2)` on `(1{y > 0}, y)`. GAS (Gaussian margin and
copula): `omega = 0.1`, `A = 0.1`, `B = 0.8`.

## Examples

``` r
tr <- panel_dyncop_truth("probit")
tr$link
#> (Intercept)           x       lag.y        ic.y      mean.x      init.x 
#>  -0.3000000   0.5000000   0.8000000   0.5000000   0.3000000   0.1000000 
#>    log_sd_b   cop:z_rho 
#>  -0.2231436   0.4236489 
d <- panel_dyncop_sim(N = 50, T = 4, margin = "probit", seed = 1)
head(d)
#>   id time y           x
#> 1  1    1 1  0.03154290
#> 2  1    2 1 -0.85048021
#> 3  1    3 1  0.07664656
#> 4  1    4 1  0.04132549
#> 5  2    1 1 -0.43820874
#> 6  2    2 1  0.12829508
```
