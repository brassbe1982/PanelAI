# True values of the Model D simulator

True parameters of
[`panel_cfcop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_sim.md)
in the layout of Model D (link scale and natural scale) and the
structural average partial effects of `x` and `z` by simulation (Model
B's formulas at the parameters of Model D, the control integrated out).

## Usage

``` r
panel_cfcop_truth(
  margins = "probit",
  link = "gaussian",
  rho_x = 0.5,
  e_dist = "chi2_3",
  T = 3,
  pi_q = 0.8,
  instrument = TRUE,
  design = "within_exact",
  copula = "independence",
  xi_nu = 0,
  unbalanced = FALSE,
  preset = c("default", "header"),
  n_ape = 1e+06,
  seed = 1L
)
```

## Arguments

- margins:

  One or two margins (as
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)).

- link:

  Endogeneity link family.

- rho_x:

  Gaussian link correlation (other families: the same Kendall's tau;
  Clayton and Gumbel: non-negative only); length 1 or `K`.

- e_dist:

  Innovation law: `"chi2_3"`, `"gamma_3"`, `"exponential"`,
  `"lognormal"` (0, 0.5), `"t5"`, `"normal"` (standardised).

- T:

  Periods (at least 2).

- pi_q:

  First-stage coefficient of the instrument.

- instrument:

  Logical: generate the instrument `q`.

- design:

  `"within_exact"`, `"innovation"`, `"wrong_link"` or
  `"omitted_shifter"`.

- copula:

  Two outcomes: the period copula given the control.

- xi_nu:

  Coefficient of the Mundlak mean of the control.

- unbalanced:

  Logical (see Details).

- preset:

  `"default"` or `"header"`.

- n_ape:

  Entities of the simulation of the average partial effects (`0`: none).

- seed:

  Optional seed (the session's random number generator state is
  restored).

## Value

A list: `natural` and `link` (named vectors, names as in
[`coef()`](https://rdrr.io/r/stats/coef.html) of a Model D fit;
coefficients of the instruments and their means are 0, the value under
the exclusion restriction), `ape` (data frame), `margins`,
`link_family`, `copula`, `design`, `preset`.

## See also

[`panel_cfcop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_sim.md)

## Examples

``` r
panel_cfcop_truth("probit", rho_x = 0.5, n_ape = 2e4)$link
#> y1:(Intercept)           y1:x           y1:z           y1:q      y1:mean.x 
#>     -0.3000000      0.5000000      0.6000000      0.0000000      0.4000000 
#>      y1:mean.z      y1:mean.q     y1:mean.nu    y1:log_sd_b     cfx1:z_rho 
#>      0.4000000      0.0000000      0.0000000     -0.1053605      0.5493061 
```
