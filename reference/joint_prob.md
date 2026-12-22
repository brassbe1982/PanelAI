# Joint probabilities and joint partial effects (Model B)

`joint_prob()` returns the sample average over rows of the model-implied
probability of a joint event given the regressors, integrating the
random effects with a non-adaptive Gauss-Hermite product rule (`nq`
nodes per dimension; defaults 31 for two outcomes and 15 for three).
With `given`, the average of the conditional probabilities
`P(events, given) / P(given)` is returned. `joint_pe()` returns the
joint partial effect of a regressor: the average over rows of
`sum_k beta_k dP/d(w_k'gamma_k)`, with central differences (step `1e-4`)
in each fixed part; a regressor absent from equation `k` has
`beta_k = 0`.

## Usage

``` r
joint_prob(
  fit,
  events,
  newdata = NULL,
  given = NULL,
  nq = NULL,
  nq_se = NULL,
  se = TRUE,
  by_row = FALSE
)

joint_pe(
  fit,
  events,
  variable,
  newdata = NULL,
  given = NULL,
  nq = NULL,
  nq_se = NULL,
  se = TRUE
)
```

## Arguments

- fit:

  A `panelai_mcopula` fit.

- events:

  Named list of events
  ([`ev_eq()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md),
  [`ev_le()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md),
  [`ev_gt()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md),
  [`ev_between()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md),
  [`ev_any()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md));
  outcomes not named are unrestricted.

- newdata:

  Optional data frame of rows to average over.

- given:

  Optional named list of conditioning events on other outcomes.

- nq, nq_se:

  Quadrature nodes for the estimate and for the gradient.

- se:

  Logical: compute standard errors.

- by_row:

  Logical: also return the per-row probabilities.

- variable:

  Regressor name (`joint_pe()`).

## Value

A data frame with `estimate` and `std.error` (and attribute `rows` with
per-row values if `by_row = TRUE`).

## Details

Identification status: a joint probability given the regressors is a
feature of the observable distribution; a joint partial effect is
identified under the conditions stated for
[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md).

A regressor that also enters interaction or transformed columns has the
derivative of every such column in each index (as in
[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md)); a
level column of a factor is refused (compare `joint_prob()` at the two
levels with `newdata`). With `newdata`, rows with a missing regressor
are dropped.

Standard errors are delta-method standard errors with a numerical
gradient (steps on the internal scaled parameters, so they do not depend
on the units of the regressors); to save time the gradient uses `nq_se`
nodes per dimension (defaults: 15 for two outcomes and 7 for three in
`joint_prob()`; 11 and 5 in `joint_pe()`). Product nodes with weight
below `1e-14` are dropped. For three outcomes with restrictions on all
three (or on the two outcomes other than the pivot), every row needs a
pivot integral at every node; these are computed by the compiled kernel
of the likelihood (with the thread count of the fit, `control$threads`),
but remain much slower than events on one or two outcomes. Restrict the
rows with `newdata` or lower `nq` if needed.

## See also

[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
[`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)

## Examples

``` r
d <- panel_mcopula_sim(N = 60, T = 3, margins = c("probit", "probit"),
                       seed = 4)
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("probit", "probit"),
                     n_starts = c(margin = 1, dep = 1))
joint_prob(fit, list(y1 = ev_eq(1), y2 = ev_eq(1)), se = FALSE)
#>   estimate std.error
#> 1 0.219009        NA
# \donttest{
joint_prob(fit, list(y1 = ev_eq(1)), given = list(y2 = ev_eq(1)))
#>    estimate  std.error
#> 1 0.5986889 0.07315906
joint_pe(fit, list(y1 = ev_eq(1), y2 = ev_eq(1)), variable = "x1")
#>    estimate  std.error
#> 1 0.1199101 0.03277828
# }
```
