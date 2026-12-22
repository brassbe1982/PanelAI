# Quadrature check (Models B and C)

For a
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
fit: refits the model from its estimate with `nq` quadrature nodes per
dimension and reports the change of every estimate in units of its
standard error. For IFM fits each margin and the dependence stage are
refitted.

## Usage

``` r
quad_check(fit, nq = NULL, refit = NULL)
```

## Arguments

- fit:

  A `panelai_mcopula` fit, or a Model C fit
  ([`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)).

- nq:

  Nodes per dimension (default `2 nq + 1`).

- refit:

  Model C only: `FALSE` (default) evaluates the log-likelihood at the
  estimate with `nq` nodes; `TRUE` refits. A
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  fit is always refitted (`refit` must be `NULL` or `TRUE`).

## Value

With a refit (every
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
fit; a
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
fit with `refit = TRUE`): a data frame with the columns `parameter`,
`estimate`, `refit` and `change_se` (the change in standard errors of
the fit), with the attributes `max_change` (the largest absolute change
among the free parameters; `NA`, with a message, when the fit has no
standard errors) and `nq` (for a
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
fit also `loglik`, the two log-likelihoods). Without a refit (a
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
fit, default): a data frame with two rows and the columns `nq`, `loglik`
and `delta` (the log-likelihood with `nq` nodes less that of the fit),
and no attribute `max_change`.

## Details

For a
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
fit the default is a check without a refit: the log-likelihood at the
estimate is computed again with `nq` nodes (the check that the fit
itself makes with `2 nq + 1` nodes and reports in `fit$quad` and in a
warning), and the result is a data frame with one row for the nodes of
the fit and one for `nq`. `refit = TRUE` runs the optimiser once from
the estimate with `nq` nodes and returns the table described under
Value, as for
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md);
it takes about as long as one start of the fit.

Memory: the margins of every node and period of one entity are held at
once, about `nq^D * Ti * K` margin objects with their derivatives; for
`K = 3` and `Ti = 10` this is about 120 MB at `nq = 15` and 330 MB at
`nq = 21`, so very large `nq` should be avoided with three outcomes.

## Examples

``` r
# \donttest{
d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "poisson"),
                       seed = 6)
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "poisson"),
                     n_starts = c(margin = 1, dep = 1))
quad_check(fit, nq = 9)
#>         parameter    estimate       refit     change_se
#> 1  y1:(Intercept)  1.28929702  1.28929702  5.687691e-14
#> 2           y1:x1  0.66330045  0.66330045 -6.846157e-14
#> 3           y1:x2 -0.30408029 -0.30408029  2.032322e-13
#> 4      y1:mean.x1  0.63534917  0.63534917 -6.638687e-14
#> 5      y1:mean.x2 -0.47433443 -0.47433443  1.734465e-13
#> 6    y1:log_sigma -0.11686290 -0.11686290  3.031253e-10
#> 7     y1:log_sd_b -0.26630336 -0.26630336 -1.178334e-10
#> 8  y2:(Intercept)  0.09158333  0.09162877  2.429837e-04
#> 9           y2:x1  0.50409740  0.50408494 -1.371574e-04
#> 10          y2:x2  0.06004097  0.06003431 -3.560366e-05
#> 11     y2:mean.x1  0.26742530  0.26740962 -8.269607e-05
#> 12     y2:mean.x2 -0.16134812 -0.16133884  2.367856e-05
#> 13    y2:log_sd_b -0.55842185 -0.55874360 -2.050906e-03
#> 14        re:z_12  0.50447221  0.50451822  2.163009e-04
#> 15    cop12:z_rho  0.53502819  0.53499199 -3.510083e-04
# }
```
