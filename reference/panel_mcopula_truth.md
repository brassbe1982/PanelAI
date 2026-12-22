# True parameter values of the Model B simulator

Returns the default true parameter vector of the Model B simulation
design in the parameter layout of the package, on the link scale and on
the natural scale.

## Usage

``` r
panel_mcopula_truth(
  margins = c("gaussian", "probit"),
  copula = "gaussian",
  rotation = 0,
  pivot = 2,
  natural = NULL
)
```

## Arguments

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

- natural:

  Optional named numeric vector of natural-scale values that replace the
  defaults (names as in the `natural` element of the result).

## Value

A list with elements `link` (named link-scale vector, names as in
[`coef()`](https://rdrr.io/r/stats/coef.html) of a fit), `natural`
(named natural-scale vector), `margins`, `copula`, `rotation`, `pivot`,
`order` (positions of the outcomes A, B and the pivot P), `R_b`
(random-effect correlation matrix in formula order), `Sigma_b`, `Lambda`
(Cholesky factor of `Sigma_b` in the order (A, B, P)) and `layout` (data
frame of parameter names, blocks and links).

## Details

Model B is a frequentist correlated-random-effects copula model for
mixed-type panel outcomes: Mundlak means per outcome, correlated normal
random effects across outcomes, and a copula for the errors of a period;
for two outcomes this is the structure of Gunawan, Carter, Fiebig and
Kohn (2017), and for three outcomes the period copula is a D-vine on the
latent scale with a pivot outcome.

## References

Gunawan, D., Carter, C. K., Fiebig, D. G. and Kohn, R. (2017). Efficient
Bayesian estimation for flexible panel models for multivariate outcomes:
impact of life events on mental health and excessive alcohol
consumption. arXiv:1706.03953.

## See also

[`panel_mcopula_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_sim.md)

## Examples

``` r
tr <- panel_mcopula_truth(c("gaussian", "probit"), copula = "clayton",
                          rotation = 180)
tr$link
#>  y1:(Intercept)           y1:x1           y1:x2      y1:mean.x1      y1:mean.x2 
#>       1.0000000       0.8000000      -0.5000000       0.5000000       0.3000000 
#>    y1:log_sigma     y1:log_sd_b  y2:(Intercept)           y2:x1           y2:x2 
#>       0.0000000      -0.2231436      -0.3000000       0.6000000      -0.4000000 
#>      y2:mean.x1      y2:mean.x2     y2:log_sd_b         re:z_12 cop12:log_theta 
#>       0.4000000      -0.2000000      -0.1053605       0.5493061       0.4054651 
tr$natural
#> y1:(Intercept)          y1:x1          y1:x2     y1:mean.x1     y1:mean.x2 
#>            1.0            0.8           -0.5            0.5            0.3 
#>       y1:sigma        y1:sd_b y2:(Intercept)          y2:x1          y2:x2 
#>            1.0            0.8           -0.3            0.6           -0.4 
#>     y2:mean.x1     y2:mean.x2        y2:sd_b        re:r_12    cop12:theta 
#>            0.4           -0.2            0.9            0.5            1.5 
panel_mcopula_truth(c("probit", "gaussian", "poisson"), copula = "gaussian",
                    pivot = 2)$natural
#> y1:(Intercept)          y1:x1          y1:x2     y1:mean.x1     y1:mean.x2 
#>     -0.3000000      0.6000000     -0.4000000      0.4000000     -0.2000000 
#>        y1:sd_b y2:(Intercept)          y2:x1          y2:x2     y2:mean.x1 
#>      0.9000000      1.0000000      0.8000000     -0.5000000      0.5000000 
#>     y2:mean.x2       y2:sigma        y2:sd_b y3:(Intercept)          y3:x1 
#>      0.3000000      1.0000000      0.8000000      0.2000000      0.4000000 
#>          y3:x2     y3:mean.x1     y3:mean.x2        y3:sd_b        re:r_13 
#>     -0.3000000      0.3000000      0.2000000      0.6000000      0.3000000 
#>        re:r_12      re:r_32.1      cop12:rho      cop23:rho    cop13.2:rho 
#>      0.5000000      0.3026138      0.5000000      0.4000000      0.2000000 
```
