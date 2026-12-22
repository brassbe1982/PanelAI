# Dependence measures (Model B)

Dependence measures of a
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
fit, with delta-method standard errors (numerical gradients, variance of
the fit) and confidence intervals:

- random-effect standard deviations and correlations (all pairs);

- for each pair copula of the period ("latent period copula"): Kendall's
  tau and the lower and upper tail-dependence coefficients; for three
  outcomes the tree-2 copula is conditional on the pivot, and the
  unconditional Kendall's tau of the non-pivot pair is added
  (`(2/pi) asin(R)` for Gaussian and t vines, otherwise by numerical
  integration); for an independence pair copula these measures are exact
  zeros with standard error 0. `lambda_L` and `lambda_U` are the
  coefficients of the lower-left and upper-right corners: a Clayton or
  Gumbel copula rotated by 90 or 270 degrees has both equal to 0, its
  tail dependence being in an off-diagonal corner (`2^(-1/theta)` for
  Clayton, `2 - 2^(1/theta)` for Gumbel), which is not reported;

- for pairs of outcomes whose margins are Gaussian, probit, ordered
  probit or Tobit: the normal-scores correlation `rho_eps` of the copula
  (Hoeffding's formula on the distribution function), the within-period
  correlation of the composite errors `rho_W`, the across-period
  correlation `rho_A` and, when they have the same sign, the persistent
  share `rho_A/rho_W`;

- for all pairs of outcomes (`covariance = TRUE`): the covariance
  decomposition on the outcome scale,
  `Cov(y_k, y_l | x) = Cov(m_k, m_l | x) + E[Cov(y_k, y_l | x, b) | x]`,
  with `m_k = E[y_k | x, b]`, averaged over the rows of the estimation
  sample: `cov_persistent` (the random-effect layer), `cov_period` (the
  period-copula layer) and `cov_total`. The persistent layer depends on
  `Sigma_b` and the margins only and is zero when the two random effects
  are uncorrelated; the period layer is zero for the independence
  copula. Ordered outcomes enter with their original integer codes. Both
  layers integrate the random effects with the non-adaptive
  Gauss-Hermite rule (`nq` nodes per dimension, defaults 31 for two
  outcomes and 15 for three; `nq_se` for the numerical gradient of the
  standard errors, defaults 15 and 7). Given the random effects, the
  period covariance is Hoeffding's integral of `C(u, v) - u v` against
  the margins, with the copula tabulated on a grid of normal scores
  (spacing 1/8; 1/4 for the non-pivot pair of a non-elliptical vine) and
  counts truncated at the `1 - 1e-10` quantile.

## Usage

``` r
dependence(
  fit,
  se = TRUE,
  covariance = TRUE,
  nq = NULL,
  nq_se = NULL,
  ...,
  level = 0.95,
  interval = c("onesided", "union", "closed", "transformed")
)

# S3 method for class 'panelai_dependence'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- fit:

  A `panelai_mcopula` fit, or a Model C fit
  ([`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)):
  the latent serial copula (tau, tail dependence) and, for latent-normal
  margins with a Gaussian serial copula and a constant link (no
  gap-power or covariate link, no score-driven recursion), the latent
  table: `r1`, `r2` and the heterogeneity share. Only then are the
  lag-one and lag-two correlations of the composite error
  `w + (1 - w) * rho` and `w + (1 - w) * rho^2`, with `w` the share and
  `rho` the correlation of the copula; for another family or link the
  table is not reported. Or a Model D fit
  ([`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)).

- se:

  Logical: compute standard errors and confidence intervals.

- covariance:

  Logical: add the outcome-scale covariance decomposition.

- nq, nq_se:

  Gauss-Hermite nodes per dimension for the covariance decomposition and
  for the gradient of its standard errors.

- ...:

  Model C only: `implied_split = TRUE` adds the split `(sigma_b^2, rho)`
  implied by `(r1, r2)` under `split = "total"`; it must be named in
  full and be `TRUE` or `FALSE`. Any other argument that ends up here is
  an error for the three models, so that a misspelt or positional
  `level` is not dropped.

- level:

  Confidence level of the intervals (default 0.95). It comes after `...`
  and must be named in full.

- interval:

  What is reported for a quantity that is a monotone function of one
  estimated parameter: `"onesided"` (default; the transformed interval,
  extended towards independence, or towards 0 for `sd_b`, by the delta
  end point on that side only, where that value is a bound that the link
  scale reaches only in the limit; otherwise the transformed interval),
  `"union"` (the union of the transformed and the delta interval, cut to
  the parameter space), `"closed"` (the transformed interval, closed at
  independence for a Clayton or Gumbel copula) or `"transformed"` (the
  transformed interval). See the section "Confidence intervals". It must
  be named in full.

- x:

  The result of `dependence()` for a Model C fit (a list of tables of
  class `panelai_dependence`).

- digits:

  Significant digits.

## Value

A data frame with columns `measure`, `pair`, `estimate`, `std.error`,
`conf.low`, `conf.high` and `ci.method` (section "Confidence
intervals"); the attribute `level` holds the confidence level and the
attribute `ci_note` a one-line description of the methods. For a Model C
fit, a list of such tables (first column `quantity`) with the same two
attributes and the class `panelai_dependence`, whose print method shows
the tables without the attributes.

## Details

Identification status: Kendall's tau, tail dependence and `rho_W`,
`rho_A` for non-Gaussian margins are identified only under the
parametric model. When a margin is discrete, tau and tail dependence
describe the latent copula; they are not the Kendall's tau of the
observed outcomes. The total covariance is identified without the model;
its split into the two layers is identified under strict exogeneity
alone when the regressors are constant over time, and otherwise only
through the parametric index.

## Confidence intervals

The columns `conf.low` and `conf.high` hold a confidence interval of
level `level`, and `ci.method` says how each one was computed. One rule
is used for every row and for the three copula models. A quantity that
is a monotone function of one estimated parameter has two intervals, and
`interval` says what is reported for it. Every other quantity gets the
delta-method interval.

- `T`, the transformed interval, is the image of the Wald interval of
  that one parameter on the scale on which it is estimated (the link
  scale): the two end points, `estimate -/+ z * std.error` of the
  parameter, are mapped through the quantity and ordered. It lies inside
  the parameter space, is not symmetric around the estimate, and covers
  exactly when the link-scale interval of
  [`summary()`](https://rdrr.io/r/base/summary.html) covers.

- `D`, the delta interval, is `estimate -/+ z * std.error` of the
  quantity itself. It can leave the parameter space.

**The rule of the default, `interval = "onesided"`** (the one-sided
union). Let `[L, U]` be the parameter space of the quantity. Its *null
value* is its value when the dependence or the heterogeneity that it
measures is absent. It is defined relative to the fitted family and its
link scale:

- for a measure of a pair copula, the value at the member of the family,
  or at the limit of its link scale, that stands for no dependence. For
  the Gaussian (link `atanh(rho)`) and Frank families that is the
  independence copula, at the link value 0. For the Clayton and Gumbel
  families, and for the gap-power link of
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md),
  it is the independence copula too, but as a limit of the link scale
  only (minus infinity). In all these cases the null value is 0 for tau,
  the tail dependence and `rho_eps`. The t copula never is and never
  tends to the independence copula; its member without correlation is
  `rho = 0`, at the link value 0, where tau and `rho_eps` are 0 and the
  tail dependence is `2 * pt(-sqrt(nu + 1), nu + 1)`, above 0;

- 0 for a standard deviation, 0 for a variance share (the heterogeneity
  has no share in the variance), 0 for a correlation that is the
  hyperbolic tangent of its parameter (`re_corr`; `r1` under
  `split = "total"`);

- for `r1` of the latent table of a
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit, which is a composite, `r1 = w + (1 - w) * rho` with `w` the share
  of the heterogeneity and `rho` the correlation of the Gaussian serial
  copula (the latent table exists for this family with a constant link
  only; see `fit`): where one estimated parameter alone moves it, its
  value when the component that this parameter measures is absent, the
  other being held. That is `w` when the copula parameter is the
  estimated one (no serial dependence; 0 when `sd_b` is at the boundary,
  where `r1` is the copula parameter), and `rho` when `log_sd_b` or
  `log_sigma` is the estimated one (the heterogeneity has no share in
  the variance; the copula parameter is then fixed by the user);

- for `r2` of that table, `r2 = w + (1 - w) * rho^2`, in the second of
  these cases only: `rho^2`, its value where the heterogeneity has no
  share in the variance. When the copula parameter is estimated `r2` is
  not a monotone function of it (it is even in `rho`), and it gets the
  delta interval.

The rule:

- If the null value is a bound of `[L, U]` that the link scale reaches
  only in the limit, at minus or plus infinity, `T` can never contain
  it. The interval is then `T`, extended towards the null value by the
  end point of `D` on that side only, and cut at the null value:
  `[max(L, min(T_lo, D_lo)), T_hi]` when the null value is `L`, and
  `[T_lo, min(U, max(T_hi, D_hi))]` when it is `U`. The end point on the
  other side is that of `T` in every fit. `ci.method` is
  `"transformed U delta, one-sided"`.

- Otherwise the interval is `T`, and `ci.method` is `"transformed"`.
  This is the case when the null value is taken at a finite value of the
  link scale, so that `T` can contain it, and when it is not a bound of
  `[L, U]`.

The values of `ci.method` under the default, and the rows that get them:

- `"transformed U delta, one-sided"`:

  - Kendall's tau, the tail-dependence coefficients and `rho_eps` of a
    Clayton or Gumbel pair copula (link scales `log(theta)` and
    `log(theta - 1)`; independence is the limit at minus infinity). For
    tau and `rho_eps` the space is `[0, 1]`, with the null value 0 as
    its lower bound; when the copula is rotated by 90 or 270 degrees the
    space is `[-1, 0]`, the null value 0 is its upper bound, and the
    rule is mirrored, so that the extension is always towards
    independence. For the tail dependence the space is `[0, 1]` and the
    null value its lower bound. This holds for the period copulas of
    [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md),
    for the serial copula of
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    with a constant link, and for each endogeneity link and the period
    copula given the control of
    [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md);

  - the copula parameter of a Clayton or Gumbel serial copula of
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    on its natural scale (space `[0, Inf)` or `[1, Inf)`; the null value
    0 or 1 is the lower bound at every rotation);

  - `theta` (the average over pairs) and tau of the Gaussian serial
    copula of
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    with the gap-power link (`gap_link = "power"`, which only this
    family has). The correlation of a pair is `rho1^gap` with
    `rho1 = (1 + tanh(z)) / 2` in `(0, 1)`, so both quantities are in
    `[0, 1]` and independence is their lower bound 0, reached only in
    the limit of `z` at minus infinity. This differs from the Gaussian
    copula with a constant link, below, whose independence is the link
    value 0; for the gap-power link independence is not a link value, so
    the principle of the rule applies;

  - the random-effect standard deviation `sd_b` (the exponential of its
    parameter; space `[0, Inf)`, null value 0), for
    [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
    and
    [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
    fits;

  - for a
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    fit, the share `sigma_b^2 / (sigma_b^2 + sigma^2)` of the latent
    table when one estimated parameter alone moves it (space `[0, 1]`,
    null value 0). With a probit or ordered probit margin (`sigma = 1`),
    or with `log_sigma` fixed, that parameter is `log_sd_b`, and the
    share is 0 only in its limit at minus infinity. With `log_sd_b`
    fixed by the user at a positive value it is `log_sigma`, and the
    share is 0 only in its limit at plus infinity; 0 is then the value
    at which the heterogeneity has no share in the variance, not the
    value at `sd_b = 0`;

  - for a
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    fit whose copula parameter is fixed by the user
    (`fixed = c("cop:z_rho" = )`, at the correlation `rho`), `r1` of the
    latent table when `log_sd_b` or `log_sigma` alone moves it. Then
    `r1 = rho + (1 - rho) * w` is an increasing function of the share
    `w` and of nothing else, its space is `[rho, 1]`, and its null value
    `rho` is the lower bound, reached only in the same limit as the 0 of
    the share. Its interval is the image of that of the share under this
    map; with the copula parameter fixed at 0 the two rows are the same
    number and have the same interval. As for the gap-power link, the
    space is the one that the link implies, not `[-1, 1]`;

  - `r2` of the latent table in the same case (the copula parameter
    fixed by the user, `log_sd_b` or `log_sigma` alone estimated). Then
    `r2 = rho^2 + (1 - rho^2) * w` is an increasing function of the
    share and of nothing else, its space is `[rho^2, 1]`, and its null
    value `rho^2` is the lower bound, reached only in the same limit.
    Its interval is the image of that of the share under this map, under
    each value of `interval`; with the copula parameter fixed at 0 the
    rows `r1`, `r2` and the share are the same number and have the same
    interval. In this case the standard errors of `r1` and `r2` are that
    of the share times `1 - rho` and `1 - rho^2` (the chain rule, exact
    for these maps).

- `"transformed U delta, one-sided, truncated"`: the same, where the end
  point of `D` lay beyond the null value and the interval ends at it.
  For tau of a Clayton or Gumbel copula this happens exactly when the
  Wald test of tau = 0 does not reject at level `level` (two-sided:
  `|estimate| <= z * std.error` in the `tau` row). So the interval of
  tau contains independence (for a
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  link: exogeneity) exactly when that test does not reject. The same
  holds for tau of the gap-power link, and for the copula parameter of a
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit and its independence value: its interval contains it whenever that
  of tau contains 0.

- `", closed at independence"` after the first label: the tail
  dependence or `rho_eps` of a Clayton or Gumbel copula, whose interval
  was extended to 0 because the interval of tau of the same copula
  contains 0 and its own did not. The Wald ratios of these measures are
  not that of tau, so their own delta end points decide differently in
  some fits (up to 9% of the fits for `rho_eps` in the Monte Carlo
  study). With this rule the measures of one copula agree that
  independence is not excluded whenever tau says so. The same is done
  for `theta` of the gap-power link, whose Wald ratio is larger than
  that of tau.

- `"transformed"`: `T`, for the quantities whose null value is taken at
  a finite value of the link scale, or is not a bound of `[L, U]`:

  - tau and `rho_eps` of a Gaussian or Frank copula (link scales
    `atanh(rho)` and `theta`; independence is the link value 0, and the
    two measures are in `[-1, 1]`; these copulas have no tail
    dependence, a structural zero). The Gaussian serial copula of
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    with the gap-power link is not in this case (above);

  - the measures of a t copula. Its null value is taken at `rho = 0`
    (the definition above): `tau = 0` and `rho_eps = 0` are at the link
    value 0 of `atanh(rho)`, as for the Gaussian copula, and so is its
    tail dependence at `rho = 0`, which is positive. The tail
    dependence, a function of the correlation alone when `nu` is fixed,
    is 0 only in the limit `rho = -1`; that is the far bound of the
    family and not its null value, because the t copula at `rho = -1` is
    not the independence copula. So no row of a t copula is extended.
    This is a choice of the implementation; the intervals of the t
    copula were not scored by Monte Carlo;

  - a random-effect correlation `re_corr` that is the hyperbolic tangent
    of one parameter (the correlation of two outcomes, and for three
    outcomes those of the first outcome of the internal order
    `(A, B, P)` with the other two; `P` is the pivot of the vine): the
    null value 0 is the link value 0, and -1 and 1 are far bounds;

  - for a
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    fit: the copula parameter of a t or Frank serial copula and of a
    Gaussian one with a constant link, `r1` under `split = "total"`, `B`
    of the score-driven recursion, and `r1` of the latent table when the
    copula parameter alone moves it. That `r1` is
    `w + (1 - w) * tanh(z)` with the share `w` fixed (by the user, or at
    0 when `sd_b` is at the boundary, where `r1` is the copula parameter
    itself). Its space is `[2 * w - 1, 1]`, and its null value `w` is
    taken at the link value 0, so that `T` can contain it; the two
    bounds are far bounds.

- `"delta"`: `D`; `"delta, truncated"`: `D` cut to the parameter space
  of the quantity, where one of its end points lay outside it (`[0, 1]`
  for a tail dependence coefficient and a variance share, `[-1, 1]` for
  a correlation and a tau, `[0, Inf)` for `rho_A/rho_W` and a variance;
  the cut changes the coverage of no value in the space). `rho_A/rho_W`
  is positive where it is reported and is not bounded by 1: it exceeds 1
  when the period dependence has the sign opposite to the persistent
  one. Used for the quantities that move with several estimated
  parameters or are not monotone in one: the third random-effect
  correlation of three outcomes (the pair of `B` and the pivot, which
  moves with the three correlation parameters), `rho_W`, `rho_A` and
  their ratio, the covariance decomposition, the unconditional tau and
  the `rho_eps` of the non-pivot pair of a vine (and the structural
  period copula of
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)),
  the tail dependence and `rho_eps` of a t copula whose degrees of
  freedom are estimated, the measures of a
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit with a covariate link, its `r2` and implied split, and `omega` and
  `A` of its recursion (estimated on their own scale). A parameter fixed
  by the user does not count, so that the tail dependence of a t copula
  with `nu` fixed is not a delta row, and neither is `r2` of a
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit whose copula parameter is fixed and that estimates one of
  `log_sd_b`, `log_sigma` alone (above). `r2` is a delta row whenever
  the copula parameter is estimated, alone or not, because it is not
  monotone in it (it is even in `rho`). One exception to "does not
  count": the two measures of the non-pivot pair of a vine keep the
  delta method whatever is fixed (a documented exception). In general
  they are not monotone in a tree-1 parameter (for a Gaussian vine the
  correlation of that pair has an interior maximum in it). In two cases
  they are monotone functions of one estimated parameter and still get
  `D`, which can then leave the range that the fixed copulas allow.
  First, in the tree-2 parameter alone they are monotone, so this is the
  case when neither tree-1 copula has an estimated parameter (both fixed
  by the user, or both independence copulas). Their null value there,
  the value under conditional independence given the pivot, is not 0 in
  general and has no closed form outside the Gaussian and t types (where
  the correlation of the pair is then the product of the two tree-1
  correlations). With independence copulas in tree 1 the unconditional
  tau is the tau of the tree-2 copula, whose own row follows the rule.
  Second, in a truncated vine (the tree-2 copula is the independence
  copula, `tree2 = "independence"`, or its parameter is fixed at
  independence) they are monotone in each tree-1 parameter, so this is
  the case when one tree-1 parameter is fixed by the user and the other
  is estimated. Their null value there is 0 (an outcome that is
  independent of the pivot is then independent of the third outcome), at
  the link value 0 or in the limit of the link scale of the estimated
  copula, as for its own rows. The same two cases exist for the
  structural period copula of a
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  fit and the `rho_eps` of its pair of outcomes: both endogeneity links
  fixed by the user, and the period copula given the control at
  independence with one link fixed.

- `"constant"`: the quantity is constant over the interval, which is the
  point. This is a structural zero (independence copula, a tail without
  tail dependence), or a measure that does not move in double precision
  at the estimate and at the two mapped end points (for example a tau
  equal to 1). `NA`: no standard error (`se = FALSE`, a fixed quantity,
  a fit without a variance).

The other values of `interval` report, for the rows that are
`"transformed"` or `"transformed U delta, one-sided"` under the default:

- `interval = "union"`: the two-sided union,
  `[max(L, min(T_lo, D_lo)), min(U, max(T_hi, D_hi))]`, for every such
  row, whatever its family. `ci.method` is `"transformed U delta"`, with
  `", truncated"` when an end point of `D` lay outside `[L, U]`, and
  with `", closed at independence"` as above. Here the parameter space
  of `sd_b` is `[0, Inf)`, that of a correlation and of tau and
  `rho_eps` of a Gaussian, t or Frank copula `[-1, 1]`, that of `theta`
  and tau of the gap-power link `[0, 1]`, and that of `r1` of the latent
  table the one given above (`[rho, 1]` with the copula parameter fixed,
  `[2 * w - 1, 1]` with the share fixed); that of `r2` with the copula
  parameter fixed is `[rho^2, 1]`.

- `interval = "closed"`: `T`, closed at independence. When the Wald test
  of tau = 0 of a Clayton or Gumbel copula, or of the Gaussian serial
  copula with the gap-power link, does not reject at level `level`, the
  transformed interval of every measure of that copula is extended to
  its independence value (0 for tau, the tail dependence and `rho_eps`;
  0 or 1 for the Clayton or Gumbel parameter of a
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fit; 0 for `theta` of the gap-power link) and `ci.method` is
  `"transformed, closed at independence"`; when it rejects,
  `"transformed"`.

- `interval = "transformed"`: `T` alone, `ci.method` `"transformed"`.
  For a Clayton or Gumbel copula, and for the gap-power link, it never
  contains independence.

The four are nested: in every row of every fit the interval of
`"transformed"` is inside that of `"closed"`, that one inside that of
`"onesided"`, and that one inside that of `"union"`.

The intervals, like the standard errors, use the variance stored in the
fit, which is the one `vcov(fit)` and `summary(fit)` use by default.
"Covers when the link-scale interval of
[`summary()`](https://rdrr.io/r/base/summary.html) covers" refers to
that default; another variance asked of
[`summary()`](https://rdrr.io/r/base/summary.html) through `type` is not
used here.

The columns `estimate` and `std.error` do not depend on `interval`; the
standard error is the delta-method one.

Why the one-sided union (Monte Carlo study; coverage of 95% intervals
over the fits that report standard errors, `T = 3`). Neither `T` nor `D`
is adequate alone, and they fail in different places:

- Near the far bound, `D` is too short. Probit-probit, Clayton, tau 0.5,
  `N = 50`: `D` covered 0.90 for tau over the regular fits and 0.63 in
  the fits with the largest link-scale standard errors, `T` 0.96 and
  0.93. The one-sided union: 0.96 and 0.93, its upper end being that of
  `T`.

- Under weak dependence `T` covers less than `D` for tau, and this is
  systematic, not chance: the map from the link scale to tau is convex
  below tau = 1/2 for the Clayton copula, so the lower end point of `T`
  lies above that of `D`, and the fits kept as regular in a small panel
  err upwards. Clayton, tau 0.2: `T` 0.86, 0.92, 0.945 at `N` = 50, 100,
  150 against 0.91, 0.95, 0.97 for `D`; 16, 13 and 10 fits were covered
  by `D` alone and none by `T` alone. All of them are missed by `T` on
  the side of independence. The one-sided union: 0.91, 0.95, 0.97.

- At independence `T` of a Clayton or Gumbel copula covers tau = 0 in no
  fit (independent data, Gaussian and probit outcomes, `N = 500`; 70 and
  64 regular fits); `D`, the closed interval, the union and the
  one-sided union cover it in 0.94 and 0.92, one minus the rejection
  rate of the Wald test.

- Near independence the closed interval repairs the point tau = 0 only.
  For a true tau between 0 and about one standard error of its estimate,
  every fit whose test rejects has a lower end point of `T` above the
  truth. Two Gaussian outcomes, Clayton, tau 0.02, `N = 300` (172
  regular fits of 400): `T` and the closed interval covered 0.814, `D`
  0.948, the one-sided union 0.948. For a
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  fit with a Clayton link on exogenous data (`N = 200`; 167 regular fits
  of 400) the one-sided union covers exogeneity in 0.928, as `D` and the
  closed interval.

- Against the two-sided union. For tau of a Clayton or Gumbel copula the
  one-sided union had the coverage of the union in every cell of the
  study, with no fit covered by one and not by the other: what the union
  gains over `T` it gains on the side of independence. On the far side
  the union costs: where `D` reaches beyond the far bound it ends
  exactly at that bound. With tau 0.5 at `N = 50` the union of tau ended
  at 1 in 14% of the fits, that of `rho_eps` in 47% and that of the
  lower tail dependence in 58%. The one-sided union ends at the far
  bound only where `T` does (in these cells in no fit for tau and the
  tail dependence; for `rho_eps` in 0.2% to 2.7% of the fits, where its
  numerical grid is clamped at 1).

- Length. The one-sided union is never longer than the union and never
  shorter than the closed interval. In median it is 0% to 11% shorter
  than the union away from independence and 0% to 14% longer than `T`
  (9% to 12% for tau at tau 0.2, 2% to 6% at tau 0.5); at and near
  independence it is the interval of the union, 1.7 times as long as `D`
  at independence, because its upper end is that of `T`.

Limits (from the same Monte Carlo study):

- The one-sided union is not an exact interval. It contains `T`, so it
  covers whenever `T` does, and it covers a value between the null value
  and `T` whenever `D` does. Where both fail it fails: with a Gaussian
  copula fitted to Clayton data at tau 0.5 it covers tau in 0.575.

- Where it covers less than the two-sided union. The lower tail
  dependence at tau 0.5 (0 to 7 fits per cell of 200 to 500; coverage
  0.95 to 0.975, that of `T`), `rho_eps` at tau 0.5 and `N = 150` (1 or
  2 fits), and the families that keep `T`: for Frank fits at tau 0.5 `T`
  covered 0.967, 0.946, 0.975 and 0.935 at `N` = 50 to 200 where the
  union covered 0.986, 0.966, 0.980 and 0.955; all these fits have the
  truth above the upper end of `T`. `interval = "union"` gives that
  interval.

- What was scored. The study scored tau, the lower tail dependence and
  `rho_eps` of Clayton, Gumbel, Gaussian and Frank fits at the 95%
  level. The rows of a t copula, `sd_b`, `re_corr` and the rows of
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  follow the same rule without a Monte Carlo of their own.

- Coverage of independence. The Wald test of tau = 0 is not exact at the
  boundary, and its size among the fits that report an interval is above
  the level by construction. The regularity rule R3c discards the fits
  whose link-scale standard error exceeds its bound (3 by default), and
  under independence none of these would reject. For the Clayton copula
  the size among the fits kept is `(1 - pnorm(z)) / (1 - pnorm(1/3))`
  asymptotically, 0.068 at the 5% level. The study gave 0.057 (Clayton)
  and 0.078 (Gumbel), and 0.072 for a Clayton link of
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md).
  So the coverage of independence is about 0.93 at the 95% level by
  design, not 0.95 up to simulation noise; this holds for `D`, for the
  closed interval, for the union and for the one-sided union alike.

- Gumbel. The Fisher information of the Gumbel parameter is infinite at
  independence, so the Wald ratio has no standard null distribution
  there. The Clayton family is regular at independence.

- `sd_b`. An interval of `sd_b` that ends at 0 says that its delta end
  point reached 0. It is not a test of "no random effect", whose null
  value is on the boundary of the parameter space.

- Fits without an interval. At independence about two thirds of the
  Clayton and Gumbel fits are not regular and report no standard error
  and no interval (65% and 68% in the study; 58% of the
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  fits with a Clayton link). The figures above are over the other third.

- `interval = "closed"` near independence. Its asymptotic coverage falls
  to 0.86 at the 95% level (0.835 among the fits R3c keeps) where the
  true parameter is 0.72 of its standard error; `D`, and so the union
  and the one-sided union, keep 0.96 there. The closure cannot change
  the coverage of a true `|tau|` of `1 / (1 + exp(2))` = 0.119 or more,
  for both families, at any level and any `N`, so the cells of the study
  at tau 0.2 and 0.5 could not show a change; the one-sided union does
  change them.

## See also

[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
[`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)

## Examples

``` r
d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "probit"),
                       copula = "clayton", seed = 5)
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "probit"), copula = "clayton",
                     n_starts = c(margin = 1, dep = 1))
dependence(fit)
#>           measure  pair   estimate  std.error   conf.low conf.high
#> 1            sd_b    y1 0.83633398 0.10969530 0.62133514 1.0814965
#> 2            sd_b    y2 1.24484481 0.34263086 0.57330066 2.1350093
#> 3         re_corr y1-y2 0.48046860 0.15714087 0.12254467 0.7277950
#> 4             tau y1-y2 0.28724319 0.09496806 0.10110921 0.5000842
#> 5        lambda_L y1-y2 0.42317159 0.16880685 0.09231624 0.7071893
#> 6        lambda_U y1-y2 0.00000000 0.00000000 0.00000000 0.0000000
#> 7         rho_eps y1-y2 0.43883432 0.12621665 0.19145424 0.6842265
#> 8           rho_W y1-y2 0.45434094 0.07231622 0.31260375 0.5960781
#> 9           rho_A y1-y2 0.24907553 0.09518493 0.06251649 0.4356346
#> 10    rho_A/rho_W y1-y2 0.54821283 0.16142379 0.23182801 0.8645977
#> 11 cov_persistent y1-y2 0.10282074 0.04356556 0.01743382 0.1882077
#> 12     cov_period y1-y2 0.08146108 0.02717583 0.02819743 0.1347247
#> 13      cov_total y1-y2 0.18428183 0.03893756 0.10796561 0.2605981
#>                         ci.method
#> 1  transformed U delta, one-sided
#> 2  transformed U delta, one-sided
#> 3                     transformed
#> 4  transformed U delta, one-sided
#> 5  transformed U delta, one-sided
#> 6                        constant
#> 7  transformed U delta, one-sided
#> 8                           delta
#> 9                           delta
#> 10                          delta
#> 11                          delta
#> 12                          delta
#> 13                          delta
```
