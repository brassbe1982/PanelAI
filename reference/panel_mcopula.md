# Multivariate copula panel regression (Model B)

Fits Model B of PanelAI: a frequentist correlated-random-effects copula
model for two or three panel outcomes of mixed type (Gaussian, probit,
ordered probit, Poisson, negative binomial, Tobit). Each outcome has its
own index with Mundlak means of its time-varying regressors; the entity
random effects are jointly normal across outcomes; the outcomes of one
period are linked by a copula (for three outcomes a D-vine on the latent
scale with a pivot outcome). For two outcomes this two-layer structure
is that of the Bayesian model of Gunawan, Carter, Fiebig and Kohn
(2017); PanelAI adds frequentist IFM and full maximum likelihood
estimation with Godambe and sandwich inference, three outcomes, and the
estimands
[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
[`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md),
[`joint_pe()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
and
[`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md).

## Usage

``` r
panel_mcopula(
  formula,
  data,
  id = NULL,
  time = NULL,
  margins,
  copula = "gaussian",
  rotation = 0,
  pivot = NULL,
  nu = "auto",
  cre = c("mundlak", "none"),
  cre_means = c("own", "all"),
  cre_ti = c("none", "intercept", "interact"),
  re = c("correlated", "diagonal", "none"),
  method = c("ifm", "ml"),
  nq = NULL,
  adaptive = TRUE,
  pivot_rule = c("dense", "standard"),
  n_starts = NULL,
  seed = 1L,
  vcov = c("sandwich", "hessian"),
  fixed = NULL,
  control = list()
)
```

## Arguments

- formula:

  Either a formula with a [`cbind()`](https://rdrr.io/r/base/cbind.html)
  response, e.g. `cbind(y1, y2) ~ x1 + x2` (the same regressors in every
  equation), or a list of `K` two-sided formulas (one per outcome,
  regressors may differ). A single response gives the univariate
  correlated random effects model (`K = 1`). An outcome must not be a
  regressor of another equation: such a recursive (triangular) system is
  not the model of this function, and the formula is refused. Under
  `method = "ifm"` the margin of that equation would be estimated as if
  the regressor were exogenous, and `cre = "mundlak"` would add the
  entity mean of the outcome, which is endogenous, to it: neither is a
  coherent estimator of a recursive model. The likelihood of
  `method = "ml"` with `cre = "none"` is that of a triangular system
  (full-information maximum likelihood: the outcome on the right-hand
  side is endogenous in that equation through the period copula and the
  random effects), and this one combination is fitted for research use
  with `control = list(allow_recursive = TRUE)` and a warning. It is
  identified by an exclusion restriction, a regressor of the equation of
  that outcome that is left out of the equation it enters (when the
  outcome on the right-hand side is discrete, the functional form can
  stand in for it; not when only the other outcome is discrete); the
  case is outside the documented scope of Model B, its standard errors
  and estimands have not been validated, and
  [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
  [`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
  and
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  ignore the recursion. Only a triangular system is fitted: outcomes
  that are regressors of each other's equations, directly or through a
  third equation, form a simultaneous system, of which this likelihood
  is not the likelihood, and are refused under every method. An outcome
  among the regressors of its own equation is refused. For one
  continuous endogenous regressor see
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md),
  which accepts no outcome on a right-hand side.

- data:

  A data frame or
  [`panel_data()`](https://brassbe1982.github.io/PanelAI/reference/panel_data.md)
  object.

- id, time:

  Entity and period columns (optional for `panel_data`).

- margins:

  Character vector of length `K`: `"gaussian"`, `"probit"`, `"oprobit"`,
  `"poisson"`, `"negbin"` (NB2) or `"tobit"` (left-censored at zero).

- copula:

  Period copula. `K = 2`: `"independence"`, `"gaussian"`, `"t"`,
  `"clayton"`, `"gumbel"`, `"frank"`. `K = 3`: `"gaussian"`, `"t"`, one
  family name for all pair copulas, or
  `list(tree1a = , tree1b = , tree2 = )` (no `"t"` inside a mixed list).

- rotation:

  0, 90, 180 or 270 (Clayton and Gumbel); for `K = 3` a scalar or a
  vector named `tree1a`, `tree1b`, `tree2`.

- pivot:

  `K = 3`: name or position of the pivot outcome; `NULL` chooses among
  the Gaussian (else Tobit, else all) outcomes the one most dependent on
  the other two.

- nu:

  Student-t degrees of freedom: `"auto"` (estimated if some margin is
  Gaussian or Tobit, else fixed at 8 with a message), `"estimate"`, or a
  number greater than 2 (fixed).

- cre:

  `"mundlak"` (entity means of the time-varying regressors of each
  equation) or `"none"`.

- cre_means:

  `"own"` (means of the equation's own regressors) or `"all"` (of the
  union over equations).

- cre_ti:

  `"none"`, `"intercept"` or `"interact"`.

- re:

  Random effects: `"correlated"`, `"diagonal"` (uncorrelated across
  outcomes) or `"none"` (no random effects, no Mundlak means).

- method:

  `"ifm"` or `"ml"`.

- nq:

  Gauss-Hermite nodes per dimension (default 7 for `K <= 2`, 5 for
  `K = 3`). The univariate models of IFM step 1 use at least 7. Memory
  grows like `nq^D`: the margins of all nodes and periods of one entity
  are held at once (about 120 MB for `K = 3`, 10 periods and `nq = 15`;
  see
  [`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md)).

- adaptive:

  Adaptive quadrature (`TRUE`); `FALSE` needs
  `control$allow_nonadaptive = TRUE` (tests only).

- pivot_rule:

  Composite rule of the pivot integrals: `"dense"` (default, rule D on
  every row) or `"standard"` (rules S and D by row type).

- n_starts:

  Named integer vector with elements `margin`, `dep`, `ml` (defaults 2,
  6, 4; 2, 3, 2 with a discrete-type pivot). Missing elements take their
  default.

- seed:

  Integer seed of the perturbed starts. The session's random number
  generator state is restored.

- vcov:

  `"sandwich"` (default; Godambe for IFM, entity-clustered sandwich
  for ML) or `"hessian"` (inverse Hessian; ML only).

- fixed:

  Named numeric vector of link-scale values (names as in `coef(fit)`)
  held fixed. Values must be finite, except `-Inf` for a
  `<outcome>:log_sd_b`, which fixes `sd_b = 0`: the random effect is
  removed from the quadrature and its correlations are fixed at 0.

- control:

  List of tuning options: `maxit` (500), `reltol` (1e-10), `outer_max`
  (10), `polish_max` (5), `check_gradient` (`FALSE`), `force_vcov`
  (`FALSE`), `allow_nonadaptive` (`FALSE`), `allow_slow_ml` (`FALSE`),
  `allow_recursive` (`FALSE`; see `formula`), `quad_check` (`TRUE`; the
  check with `2 nq + 1` nodes; the pivot-integral check always runs),
  `tol_abs` (1e-2; alias `tol_delta_loglik`) and `tol_per_entity` (1e-4;
  the same default in
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  and
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)):
  the node check flags
  `abs(delta_loglik) > max(tol_abs, tol_per_entity * N)`;
  `tol_delta_pivot` (1e-4), `kendall_max` (2000), `trace` (`FALSE`),
  `threads` (threads of the compiled likelihood; default
  `getOption("PanelAI.threads")`, otherwise 2; under `R CMD check` 1 by
  default and at most 2, and never more than `OMP_THREAD_LIMIT`), and
  `regular`, a named list of thresholds of the regular-maximum rule
  (section "Regular-maximum rule"); entries not given keep their
  defaults.

## Value

An object of class `c("panelai_fit", "panelai_mcopula")`. Besides the
elements common to `panelai_fit` objects it holds `par` (link scale,
equal to `coefficients`), `par_natural`, `loglik`, `ll_i`, `scores`
(`N x p` entity scores of the joint log-likelihood, link scale; for IFM
these are the joint scores at the IFM estimate, whose margin columns are
not the IFM estimating functions: the estimating functions of IFM enter
through `influence` and `ifm`), `hessian` (internal scale, free
parameters; for IFM its columns for the dependence parameters),
`vcov_all`, `runs` (one row per optimisation run) and `runs_par`,
`regular`, `flags` (selection flags of the reported stage;
`flags$stages` holds those of every stage: `step1` per outcome, `step2`,
`ml`; `flags$re_boundary` marks random effects at the boundary),
`re_boundary` (outcomes whose `sd_b` is fixed at 0, section "Random
effects at the boundary"), `re_boundary_test` (per outcome, `NULL` or
the trigger of the boundary refit, the likelihood-ratio statistic `lr`,
its critical value `crit` and whether the boundary fit was `accepted`),
`re_corr_fixed` (random-effect correlations fixed at 0 by rule (a) of
section "Random effects at the boundary"; `flags$re_corr_fixed`),
`boundary_refits` (one record per refit pass of that section),
`reported_run` (stage and label of the reported run in `runs`), `pivot`,
`order`, `quad`, `ifm`, `timing`, `layout`, `influence` (`N x p`, the
influence function of the estimator, link scale; `NA` when the standard
errors are), `frame` (the regressor variables of the estimation sample)
and the internal model object.

## Estimation

`method = "ifm"` (default) is the two-step estimator of inference
functions for margins: each margin is fitted alone (step 1,
`n_starts["margin"]` starts), then the random-effect correlations and
copula parameters are estimated with the margins held fixed (step 2,
`n_starts["dep"]` starts). Its variance is the Godambe (sandwich) matrix
of the stacked estimating equations built from the entity scores.
`method = "ml"` maximises the joint likelihood from `n_starts["ml"]`
starts, the first being the IFM estimate; its variance is the
entity-clustered sandwich (default) or the inverse Hessian
(`vcov = "hessian"`).

The likelihood and its analytic gradient are computed in C++. Random
effects are integrated out by adaptive Gauss-Hermite quadrature (`nq`
nodes per dimension, default 7 for two outcomes and 5 for three); the
modes are refreshed between optimiser calls until the log-likelihood
changes by less than `1e-6`. The mode search of an entity starts at zero
random effects; where a period contribution is at the numerical floor
`1e-300` there (a count in the thousands in a panel of small counts), it
starts at the best point of a grid search instead (from zero the nodes
would miss the mode, so that a negative binomial margin of such data had
no regular maximum and failed the quadrature check by a wide margin).
The warnings of R's
[`pnbinom()`](https://rdrr.io/r/stats/NegBinomial.html) and
[`ppois()`](https://rdrr.io/r/stats/Poisson.html) about a
log-probability that underflows to `-Inf` are not passed on: such a cell
goes to the floor, and the fit counts the values at the floor at the
estimate (`fit$quad$n_floor`) and warns when there are any. Each run is
BFGS with the analytic gradient (nlminb as fallback) followed by Newton
steps with a Hessian from central differences of the gradient.
Regressors are scaled to unit standard deviation internally; results are
reported on the original scale.

Every run is checked against the regular-maximum rule: convergence (R1),
small score (R2), a negative definite and well-conditioned Hessian with
link-scale standard errors of variance and dependence parameters at most
10 in the margin stage and 1 in the joint stage (`max(1, sqrt(200 / N))`
below 200 entities) (R3), and dependence and variance parameters inside
their ranges (R4); the thresholds are set by `control$regular` (section
"Regular-maximum rule"). The Hessian of a run is computed at its final
point with the final adaptive nodes. The reported estimate is the
regular run with the largest log-likelihood; `fit$runs` records every
run, and warnings are given when no run is regular, when the best run is
irregular, or when regular maxima with equal likelihood differ. Without
a regular maximum the standard errors are `NA` unless
`control$force_vcov = TRUE`.

After estimation the log-likelihood is re-evaluated with `2 nq + 1`
nodes. `fit$quad$delta_loglik` is the change of the log-likelihood and
`fit$quad$delta_entity_max` the largest change of one entity's
contribution; a warning is given when the absolute change exceeds
`max(tol_abs, tol_per_entity * N)` (`fit$quad$tol_delta`; defaults
`1e-2` and `1e-4`, so the threshold is `0.05` at `N = 500`; the absolute
tolerance binds up to `N = 100`). The quadrature error of the
log-likelihood is a sum over entities, so an absolute threshold alone
warns routinely for large panels. The same rule and the same defaults
apply to
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
and
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md).
The per-entity tolerance was examined on the two stages of the Monte
Carlo study (fits of this model with `N` from 200 to 2000). A fit counts
as affected when its estimates move by more than 0.1 standard errors
with `2 nq + 1` nodes. Over both stages, of the 171 affected fits at the
default `nq`, the default `1e-4` warned for 97%, and for 9.5% of the
17,841 unaffected fits; in the first stage alone (96 affected fits, 83
of them in correctly specified designs) it warned for all of them. A
larger tolerance was evaluated and not adopted: `3e-4` warned for 1.2%
of the unaffected fits but for 39% of the affected ones only, and `2e-4`
for 3.2% and 65%; the fits they miss move by 0.1 to 0.2 standard errors.
Every fit that moved by more than 0.5 standard errors was caught by all
three values. So about one warning in ten at the default is a false
alarm in these designs: compare estimates across `nq`
([`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md))
when the check warns. `control = list(tol_per_entity = )` sets another
value. Where the model has pivot integrals the log-likelihood is also
re-evaluated with rule D and every panel of the composite rule halved
(`fit$quad$delta_pivot`, warning above `1e-4`).

Contributions at the floor. A period contribution below `1e-300` is set
to that value. `fit$quad$n_floor` counts the values of period
contributions at the floor at the estimate, over the quadrature nodes
that carry more than `1e-12` of the likelihood of their entity (the rule
of
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)).
It is a count of values at nodes, not of periods: one period that is at
the floor where the mass of its entity is counts once for each node with
weight, up to `nq` per random-effect dimension (49 for two outcomes at
the default `nq = 7`). The fit warns when the count is positive: the
log-likelihood is then inaccurate for those entities, and an entity
floored for every value of its random effects passes the node check,
because a constant does not move with the nodes. Causes other than the
start of the mode search (see above) remain, among them the cells in the
far upper tail of a margin under a Clayton or Gumbel copula, whose
probability is computed by differences that lose all digits (the limit
stated in
[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)).
The same count and warning apply to
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md).

Timing: for three outcomes with a discrete-type pivot one likelihood
call is timed before step 2 with the thread count of the fit (the
projected run time is reported), and a second call with one thread; if
the one-thread call, projected to `N = 1000`, `T = 3`, `nq = 5`, takes
more than twice the target of 90 seconds (stated for one thread),
`method = "ml"` stops (IFM remains available;
`control$allow_slow_ml = TRUE` overrides). Both times are in
`fit$timing` (`call_seconds`, `call_seconds_1thread`, `threads`).

## Random effects at the boundary

If the first IFM step gives `sd_b_k / s_k < 0.02` for an outcome `k`
(`s_k = sigma_k` for Gaussian and Tobit margins, 1 otherwise), the
outcome is refitted with its random effect fixed at the boundary,
`sd_b_k = 0` (link value `-Inf`): the random effect is removed from the
quadrature and every random-effect correlation involving `k` is fixed at
0. Fixed parameters are exempt from R3c and R4, so the fit can be
regular, with standard errors for every other parameter; full ML keeps
the same parameters fixed. The outcomes are listed in `fit$re_boundary`
(and `fit$flags$re_boundary`) and a warning is given. Inference on
`sd_b_k` itself is non-standard at the boundary of the parameter space
(Self and Liang 1987): the standard errors of the other parameters treat
`sd_b_k = 0` as known, and a test of `sd_b_k = 0` has a mixture null
distribution. A `log_sd_b` given in `fixed` is left as given. The rule
also applies to a single outcome (`K = 1`).

The same refit is made when the step-1 maximum is irregular only through
`log_sd_b_k` (its link-scale standard error fails R3c, or `sd_b_k / s_k`
is below the lower end of R4e, while every other condition holds), which
happens when the optimiser stops on the flat ridge just above `0.02`.
The boundary fit is then kept if it is regular and the likelihood-ratio
statistic `2 (loglik - loglik(sd_b_k = 0))` does not reject `sd_b_k = 0`
at the 5% level of the 50:50 mixture of `chi2(0)` and `chi2(1)`, i.e. is
at most `qchisq(0.90, 1) = 2.71`; otherwise the irregular fit is kept.
`fit$re_boundary_test` records the trigger and the statistic for each
outcome.

Under either trigger the refit is adopted only if the boundary is a
maximum. On the log scale the score of `log_sd_b_k` vanishes as `sd_b_k`
goes to 0 whatever the data, so a run that did not converge can stop
there. The step-1 log-likelihood is evaluated on a line that leaves the
refit (`sd_b_k` from 0.02 to 0.75 times `s_k`, at a constant variance of
`b + e` when the scale is free; parameters in `fixed` keep their values
on the line and in the run made from it). Its best point is compared
with a reference: under the first trigger the refit itself; under the
second the higher of the selected step-1 run and the refit (the two
terms of the likelihood-ratio rule; `maximum` then says that no point of
the line is above every step-1 run made so far, and the log-likelihood
can rise along the line by up to 1.35). When the best point is more than
0.01 above the reference, the refit is not adopted, a run with `sd_b_k`
free starts from that point (run `i<pass>`), and the selection and the
two triggers are applied again (three passes at most; the rule stops
earlier, with a warning, when the run does not change the selection).
Under the first trigger, when that run comes back to
`sd_b_k/s_k < 0.02`, the band that the rule treats as the boundary, with
a small score (rule R2), without a contribution at the numerical floor
and at a log-likelihood not below the point it started from, the rise
seen on the line leads back into the band: the reference becomes that
run and the refit is adopted, with `maximum` `TRUE` (`returned` in the
record). The run need not have converged, and this does not say that the
likelihood has a maximum inside the band. `fit$re_boundary_test` then
has `maximum` (`FALSE` when the refit is not adopted for this reason),
`slope` (the forward difference of the log-likelihood in `sd_b_k^2` at
the boundary), `probe_gain` and `probe_reference`.
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
applies the same rule to its step 1. The refits of (b) below, which can
also fix an `sd_b` at 0 in the joint stages, are not probed.

The rule is extended to the joint stages. (a) When the selected maximum
of IFM step 2 or of full ML is irregular only through random-effect
correlations (`|r|` above the R4a bound, or a link-scale standard error
above the R3c bound), the stage is refitted with those correlations
fixed at 0. If both random effects of each pair are weak (the larger
`sd_b/s` of the pair at most 0.5; their correlation is then not
identified) the refit is kept unless the likelihood-ratio statistic
exceeds `qchisq(1 - 1e-5, q)` (19.5 for one correlation; a correlation
the data support overwhelmingly is not set to 0); otherwise only when
the statistic is at most `qchisq(0.95, q)` (`q` correlations), so that a
well-supported correlation of strong random effects is not replaced by 0
(the irregular fit is then kept). (b) Full ML repeats the step-1 checks:
an outcome whose `sd_b/s` falls below the lower end of R4e, or whose
`log_sd_b` fails R3c while every other condition holds, is refitted at
`sd_b = 0` (with its free correlations at 0), down to no random effect
at all; the refit is kept when the statistic is at most the 5% point of
the 50:50 `chi2(q)/chi2(q + 1)` mixture, `q` the number of free
correlations fixed with it (2.71, 5.14, 7.05 for `q = 0, 1, 2`).
Outcomes are removed one at a time, and the check is repeated on each
refit (at most `K + 1` passes); the passes are kept only if every
restriction passes its rule and the final maximum is regular.
`fit$re_corr_fixed` lists the correlations fixed by (a),
`fit$boundary_refits` records every pass (stage, kind, parameters,
`sd_b/s`, statistic, degrees of freedom, critical value, accepted), the
outcomes of (b) are added to `fit$re_boundary` and
`fit$re_boundary_test`, and the refit runs are labelled `z<pass>.<i>`
(step 2) and `mb<pass>.<i>` (ML) in `fit$runs`. As for step 1, the
standard errors treat the fixed values as known; with discrete margins
and a small but non-zero `sd_b` they can understate the sampling
variability.

## Data rules

Rows are sorted by entity and period; the estimation sample is listwise
over all outcomes and regressors; entity means are computed on it. A
Mundlak mean collinear with the other columns is dropped with a message.
`cre_ti = "intercept"` adds indicators of the number of periods `Ti`,
`"interact"` also interacts the means with them (Wooldridge 2019); a
random-effect variance that depends on `Ti` is not implemented. Entities
with one period are kept. If no entity has two periods the function
stops unless `re = "none"`, because with one period the random-effect
covariance and the period copula are not identified separately. Ordered
outcomes are recoded to `1..J` (at least three observed categories).

## Regular-maximum rule

The thresholds of the rule are entries of `control$regular` (defaults in
parentheses); all conditions are evaluated on the internal (scaled link)
parameters, and fixed parameters are exempt from R3c and R4. The
defaults of R2a, R2b, R3b and R3c were calibrated by Monte Carlo and
differ between the margin stage (one-outcome fits, the first step of
IFM) and the joint stage (the dependence step of IFM and full ML); they
are given as margin / joint. A value given in `control$regular` applies
to both stages.

- `R2a` (`1e-6` / `3.16e-7`): largest absolute score divided by `N`.

- `R2b` (`1e-10` / `1e-10`): Newton decrement `S' (-H)^{-1} S`. The
  Newton polish after BFGS stops when R2a and R2b hold, with the same
  values.

- `R3b` (`1e-8` / `1e-8`): smallest eigenvalue of the Hessian scaled to
  unit diagonal (lower bound).

- `R3c` (`10` / `1`): link-scale standard error of every random-effect,
  variance, dispersion and copula parameter (upper bound). The degrees
  of freedom of the t copula are exempt (they get no Wald inference; R4d
  guards their range), and the Frank parameter, whose link is the
  identity, is measured on the `atanh(tau)` scale by the delta method.

- `R3c_smallN` (`FALSE` / `TRUE`) and `R3c_Nref` (`200`): with
  `R3c_smallN = TRUE` the bound is `R3c * max(1, sqrt(R3c_Nref / N))`,
  i.e. `max(1, sqrt(200 / N))` for the joint stage, so that it is
  unchanged for `N >= 200` and scales like the standard errors below 200
  entities. The joint bound `1` was calibrated for `N >= 200` with
  Gaussian and probit margins; the small-panel scaling and the Frank and
  `nu` rules are still to be validated on count, ordered and Tobit
  margins.

- `R3c_form` (`"absolute"`) and `R3c_scaled` (`30`): with
  `R3c_form = "scaled"`, R3c bounds the standard error times `sqrt(N)`
  (the per-entity scale) by `R3c_scaled` instead; standard errors shrink
  like `1/sqrt(N T)`, so the absolute bound is weaker in larger panels.
  The default `30` equals the absolute bound `3` at `N = 100`.
  `R3c_smallN` does not apply to this form.

- `R4a` (`0.995`): absolute random-effect correlations (pairwise and
  partial).

- `R4b` (`0.90`): absolute Kendall's tau of every pair copula.

- `R4c_clayton` (`0.01`), `R4c_gumbel` (`1.01`): lower bounds of the
  Clayton and Gumbel parameters (independence boundary).

- `R4d` (`c(2.1, 100)`): range of the t degrees of freedom, when
  estimated.

- `R4e` (`c(0.02, 1e3)`): range of `sd_b / s` (`s = sigma` for Gaussian
  and Tobit margins, 1 otherwise).

- `R4f_sigma` (`1e-4`): lower bound of `sigma / sd(y)`; `R4f_alpha`
  (`c(1e-4, 1e3)`): range of the negative binomial `alpha`; `R4f_gap`
  (`1e-6`): lower bound of the gaps between ordered-probit thresholds.

The R4 values are conventions. `fit$runs` reports the diagnostics of
every run (`max_score`, `decrement`, `min_eig_scaled`, `max_se_link`,
the largest unscaled standard error checked by R3c, and `R3c_bound`, the
bound it was compared with), `fit$control$regular` the entries given by
the user and `fit$control$regular_used` the thresholds used in each
stage (`margin`, `joint`).

## References

Gunawan, D., Carter, C. K., Fiebig, D. G. and Kohn, R. (2017). Efficient
Bayesian estimation for flexible panel models for multivariate outcomes:
impact of life events on mental health and excessive alcohol
consumption. arXiv:1706.03953.

Joe, H. (2005). Asymptotic efficiency of the two-stage estimation method
for copula-based models. Journal of Multivariate Analysis, 94, 401-419.
[doi:10.1016/j.jmva.2004.06.003](https://doi.org/10.1016/j.jmva.2004.06.003)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. Journal of the American Statistical Association, 82,
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

Wooldridge, J. M. (2019). Correlated random effects models with
unbalanced panels. Journal of Econometrics, 211, 137-150.
[doi:10.1016/j.jeconom.2018.12.010](https://doi.org/10.1016/j.jeconom.2018.12.010)

## See also

[`panel_mcopula_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_sim.md),
[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
[`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md),
[`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md),
[panelai_mcopula-methods](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md),
[`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md),
[`profile_nu()`](https://brassbe1982.github.io/PanelAI/reference/profile_nu.md).

## Examples

``` r
d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "probit"),
                       copula = "gaussian", seed = 1)
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "probit"),
                     n_starts = c(margin = 1, dep = 1))
fit
#> Multivariate copula panel regression (Model B) 
#> Call: panel_mcopula(formula = cbind(y1, y2) ~ x1 + x2, data = d, id = "id", 
#>     time = "time", margins = c("gaussian", "probit"), n_starts = c(margin = 1, 
#>         dep = 1))
#> Outcomes: y1 (gaussian), y2 (probit)
#> Copula: gaussian
#> Random effects: correlated; CRE: mundlak
#> Method: IFM (two-step); N = 60, n = 180, balanced, T = 3
#> Log-likelihood: -374.67301; regular maximum: yes
#> 
#> Coefficients (link scale):
#> y1:(Intercept)          y1:x1          y1:x2     y1:mean.x1     y1:mean.x2 
#>        0.83404        0.82489       -0.60817        0.53484        0.37855 
#>   y1:log_sigma    y1:log_sd_b y2:(Intercept)          y2:x1          y2:x2 
#>       -0.01317       -0.02588       -0.95472        0.42113       -0.44548 
#>     y2:mean.x1     y2:mean.x2    y2:log_sd_b        re:z_12    cop12:z_rho 
#>        0.55520        0.43903        0.19055        0.75951        0.40420 
coef(fit, scale = "natural")
#> y1:(Intercept)          y1:x1          y1:x2     y1:mean.x1     y1:mean.x2 
#>      0.8340433      0.8248873     -0.6081654      0.5348429      0.3785517 
#>       y1:sigma        y1:sd_b y2:(Intercept)          y2:x1          y2:x2 
#>      0.9869117      0.9744506     -0.9547237      0.4211288     -0.4454755 
#>     y2:mean.x1     y2:mean.x2        y2:sd_b        re:r_12      cop12:rho 
#>      0.5551957      0.4390311      1.2099125      0.6407867      0.3835388 
# \donttest{
summary(fit)
#> Multivariate copula panel regression (Model B) 
#> Call: panel_mcopula(formula = cbind(y1, y2) ~ x1 + x2, data = d, id = "id", 
#>     time = "time", margins = c("gaussian", "probit"), n_starts = c(margin = 1, 
#>         dep = 1))
#> Outcomes: y1 (gaussian), y2 (probit)
#> Copula: gaussian
#> Random effects: correlated; CRE: mundlak
#> Method: IFM (two-step); N = 60, n = 180, balanced, T = 3
#> Log-likelihood: -374.67301; regular maximum: yes
#> Variance: Godambe (IFM sandwich, stacked entity scores)
#> AIC = 779.34603, BIC = 810.7612 (15 free parameters; BIC with N entities)
#> Diagnostics of the reported run: code 0 (optim), max|score|/N = 2e-08, Newton decrement = 1.1e-13, min eigenvalue (scaled -H) = 0.7, max link SE = 0.24
#> Runs: 1, regular: 1; runs reaching the best value (within 1e-4): 1
#> Quadrature: nq = 7 (adaptive); delta_loglik = -0.000847 (threshold 0.01; largest entity change -0.000132); delta_pivot = NA; fallbacks = 0
#> 
#> Link scale:
#>                Estimate Std. Error z value Pr(>|z|)    
#> y1:(Intercept)  0.83404    0.26441   3.154 0.001608 ** 
#> y1:x1           0.82489    0.09886   8.344  < 2e-16 ***
#> y1:x2          -0.60817    0.20579  -2.955 0.003124 ** 
#> y1:mean.x1      0.53484    0.30368   1.761 0.078208 .  
#> y1:mean.x2      0.37855    0.48809   0.776 0.438000    
#> y1:log_sigma   -0.01317    0.06003  -0.219 0.826276    
#> y1:log_sd_b    -0.02588    0.13478  -0.192 0.847716    
#> y2:(Intercept) -0.95472    0.39098  -2.442 0.014612 *  
#> y2:x1           0.42113    0.20017   2.104 0.035392 *  
#> y2:x2          -0.44548    0.32406  -1.375 0.169235    
#> y2:mean.x1      0.55520    0.34860   1.593 0.111235    
#> y2:mean.x2      0.43903    0.66444   0.661 0.508772    
#> y2:log_sd_b     0.19055    0.25488   0.748 0.454708    
#> re:z_12         0.75951    0.20547   3.696 0.000219 ***
#> cop12:z_rho     0.40420    0.16316   2.477 0.013234 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Natural scale (delta-method standard errors):
#>                Estimate Std. Error
#> y1:(Intercept)   0.8340    0.26441
#> y1:x1            0.8249    0.09886
#> y1:x2           -0.6082    0.20579
#> y1:mean.x1       0.5348    0.30368
#> y1:mean.x2       0.3786    0.48809
#> y1:sigma         0.9869    0.05924
#> y1:sd_b          0.9745    0.13133
#> y2:(Intercept)  -0.9547    0.39098
#> y2:x1            0.4211    0.20017
#> y2:x2           -0.4455    0.32406
#> y2:mean.x1       0.5552    0.34860
#> y2:mean.x2       0.4390    0.66444
#> y2:sd_b          1.2099    0.30839
#> re:r_12          0.6408    0.12110
#> cop12:rho        0.3835    0.13916
#> Note: tau and tail dependence describe the latent copula; they are not the Kendall's tau of the observed outcomes.
dependence(fit)
#>           measure  pair   estimate  std.error   conf.low conf.high
#> 1            sd_b    y1 0.97445059 0.13133239 0.71704385 1.2690573
#> 2            sd_b    y2 1.20991250 0.30838655 0.60548596 1.9939353
#> 3         re_corr y1-y2 0.64078669 0.12110399 0.34238209 0.8217641
#> 4             tau y1-y2 0.25058955 0.09592478 0.05368165 0.4252234
#> 5        lambda_L y1-y2 0.00000000 0.00000000 0.00000000 0.0000000
#> 6        lambda_U y1-y2 0.00000000 0.00000000 0.00000000 0.0000000
#> 7         rho_eps y1-y2 0.38353884 0.13915513 0.08422305 0.6193695
#> 8           rho_W y1-y2 0.52089888 0.06800869 0.38760430 0.6541935
#> 9           rho_A y1-y2 0.34702852 0.06788614 0.21397413 0.4800829
#> 10    rho_A/rho_W y1-y2 0.66621092 0.12182851 0.42743142 0.9049904
#> 11 cov_persistent y1-y2 0.15324568 0.03560738 0.08345651 0.2230349
#> 12     cov_period y1-y2 0.07678009 0.03304593 0.01201126 0.1415489
#> 13      cov_total y1-y2 0.23002578 0.04053707 0.15057458 0.3094770
#>                         ci.method
#> 1  transformed U delta, one-sided
#> 2  transformed U delta, one-sided
#> 3                     transformed
#> 4                     transformed
#> 5                        constant
#> 6                        constant
#> 7                     transformed
#> 8                           delta
#> 9                           delta
#> 10                          delta
#> 11                          delta
#> 12                          delta
#> 13                          delta
ape(fit, outcome = "y2", variable = "x1")
#>   outcome variable quantity   estimate  std.error
#> 1      y2       x1 P(y = 1) 0.08542323 0.03806481
fit_ml <- panel_mcopula(list(y1 ~ x1 + x2, y2 ~ x1), d, id = "id",
                        time = "time", margins = c("gaussian", "probit"),
                        method = "ml", n_starts = c(margin = 1, dep = 2, ml = 2))
summary(fit_ml)
#> Multivariate copula panel regression (Model B) 
#> Call: panel_mcopula(formula = list(y1 ~ x1 + x2, y2 ~ x1), data = d, 
#>     id = "id", time = "time", margins = c("gaussian", "probit"), 
#>     method = "ml", n_starts = c(margin = 1, dep = 2, ml = 2))
#> Outcomes: y1 (gaussian), y2 (probit)
#> Copula: gaussian
#> Random effects: correlated; CRE: mundlak
#> Method: full ML; N = 60, n = 180, balanced, T = 3
#> Log-likelihood: -375.58315; regular maximum: yes
#> Variance: sandwich clustered by entity
#> AIC = 777.1663, BIC = 804.39278 (13 free parameters; BIC with N entities)
#> Diagnostics of the reported run: code 0 (optim), max|score|/N = 3.1e-08, Newton decrement = 3.8e-13, min eigenvalue (scaled -H) = 0.12, max link SE = 0.26
#> Runs: 2, regular: 2; runs reaching the best value (within 1e-4): 2
#> Quadrature: nq = 7 (adaptive); delta_loglik = -0.000394 (threshold 0.01; largest entity change -5.66e-05); delta_pivot = NA; fallbacks = 0
#> 
#> Link scale:
#>                Estimate Std. Error z value Pr(>|z|)    
#> y1:(Intercept)  0.81331    0.22730   3.578 0.000346 ***
#> y1:x1           0.82532    0.09909   8.329  < 2e-16 ***
#> y1:x2          -0.54603    0.20177  -2.706 0.006806 ** 
#> y1:mean.x1      0.53140    0.30327   1.752 0.079732 .  
#> y1:mean.x2      0.35361    0.41899   0.844 0.398698    
#> y1:log_sigma   -0.01279    0.06021  -0.212 0.831749    
#> y1:log_sd_b    -0.02593    0.13486  -0.192 0.847547    
#> y2:(Intercept) -0.92080    0.23059  -3.993 6.52e-05 ***
#> y2:x1           0.40116    0.19464   2.061 0.039298 *  
#> y2:mean.x1      0.55324    0.34369   1.610 0.107463    
#> y2:log_sd_b     0.09457    0.25113   0.377 0.706496    
#> re:z_12         0.77425    0.22159   3.494 0.000476 ***
#> cop12:z_rho     0.39146    0.16290   2.403 0.016260 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Natural scale (delta-method standard errors):
#>                Estimate Std. Error
#> y1:(Intercept)   0.8133    0.22730
#> y1:x1            0.8253    0.09909
#> y1:x2           -0.5460    0.20177
#> y1:mean.x1       0.5314    0.30327
#> y1:mean.x2       0.3536    0.41899
#> y1:sigma         0.9873    0.05944
#> y1:sd_b          0.9744    0.13141
#> y2:(Intercept)  -0.9208    0.23059
#> y2:x1            0.4012    0.19464
#> y2:mean.x1       0.5532    0.34369
#> y2:sd_b          1.0992    0.27604
#> re:r_12          0.6494    0.12814
#> cop12:rho        0.3726    0.14028
#> Note: tau and tail dependence describe the latent copula; they are not the Kendall's tau of the observed outcomes.
# }
```
