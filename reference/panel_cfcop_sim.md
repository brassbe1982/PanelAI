# Simulate panel data from Model D

Simulates a panel with one or two outcomes and one endogenous regressor
from the data-generating processes described below.

## Usage

``` r
panel_cfcop_sim(
  N = 1000,
  T = 3,
  margins = "probit",
  link = "gaussian",
  rho_x = 0.5,
  e_dist = c("chi2_3", "gamma_3", "exponential", "lognormal", "t5", "normal"),
  pi_q = 0.8,
  instrument = TRUE,
  design = c("within_exact", "innovation", "wrong_link", "omitted_shifter"),
  copula = "independence",
  truth = NULL,
  xi_nu = 0,
  unbalanced = FALSE,
  preset = c("default", "header"),
  seed = NULL,
  .truth_only = FALSE
)
```

## Arguments

- N:

  Entities.

- T:

  Periods (at least 2).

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

- pi_q:

  First-stage coefficient of the instrument.

- instrument:

  Logical: generate the instrument `q`.

- design:

  `"within_exact"`, `"innovation"`, `"wrong_link"` or
  `"omitted_shifter"`.

- copula:

  Two outcomes: the period copula given the control.

- truth:

  Optional list from
  [`panel_cfcop_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_truth.md).

- xi_nu:

  Coefficient of the Mundlak mean of the control.

- unbalanced:

  Logical (see Details).

- preset:

  `"default"` or `"header"`.

- seed:

  Optional seed (the session's random number generator state is
  restored).

- .truth_only:

  Internal.

## Value

A data frame with columns `id`, `time`, `y1` (`y2`), `x`, `z` and `q`
(unless omitted), attributes `truth` and `latent` (`xdd`, `V`, `nu`,
`U`, `b`).

## Details

Design `"within_exact"`: `c_i ~ N(0, 1)`,
`z = 0.5 c_i + sqrt(0.75) N(0, 1)`, `q ~ N(0, 1)`, iid standardised
innovations `e` from `e_dist`, `x = 0.5 z + pi_q q + c_i + e`; the
control is `V = F_T(xdd)` with `xdd = e - ebar_i` (the within residual
of the true first stage); outcome uniforms `U_k = hinv_k(W_k | V)`
through the endogeneity link (Gaussian: `rho_x`; other families with the
same Kendall's tau), `(W_1, W_2)` from the period copula given the
control; Model B's index with `beta = 0.5` on `x`, `0.4` on `xbar`
(count margins: `0.2` and `0.2`, so that the heavy-tailed `x` does not
give huge counts), `xi_nu` on `nubar` and B's other defaults;
`y = F^{-1}(U; eta + b)`. `"innovation"`: the link is to the raw
innovation, `V = F_e(e)`. `"wrong_link"`: Gaussian margin with
disturbance `0.7 (xdd^2 - E xdd^2) + N(0, 1)`. `"omitted_shifter"`:
`"within_exact"` without the column `q`. `unbalanced = TRUE`: `T_i`
drawn uniformly from `2..T`. `preset = "header"`: a linear design
(Gaussian margin, `beta = 1`, `gamma_z = 0.5`,
`a_i = 0.4 xbar_i + N(0, 0.5^2)`, `Exp(1) - 1` innovations,
`pi_q = 0.8`, unit error variance).

## See also

[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md),
[`panel_cfcop_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_truth.md)

## Examples

``` r
d <- panel_cfcop_sim(N = 50, T = 3, margins = c("probit", "gaussian"),
                     copula = "clayton", seed = 1)
head(d)
#>   id time y1        y2          x           z          q
#> 1  1    1  1  2.580625  0.9554339  0.03154290  0.4094018
#> 2  1    2  0 -2.180969 -2.1004806 -0.85048021  0.1362219
#> 3  1    3  1  1.125012  0.9793834  0.07664656  0.8936737
#> 4  2    1  0  1.212328  1.5540069 -0.43820874  1.6888733
#> 5  2    2  1  3.153838  1.0560157  0.12829508  0.4071676
#> 6  2    3  0  0.706078 -1.5156222  0.07574838 -1.0472981
```
