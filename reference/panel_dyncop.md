# Dynamic copula panel: state dependence versus heterogeneity (Model C)

Fits Model C of PanelAI: one outcome observed over consecutive waves,
with a lagged outcome in the index (state dependence), a correlated
random effect with Wooldridge (2005) initial conditions (heterogeneity)
and a first-order Markov copula for the latent uniforms of consecutive
periods (residual serial dependence). Margins and copula families are
those of
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md).

## Usage

``` r
panel_dyncop(
  formula,
  data,
  id = NULL,
  time = NULL,
  margin,
  lag = "default",
  initial = c("wooldridge", "heckman"),
  ic_means = c("modelled+initial", "modelled", "all"),
  cre_ti = c("none", "intercept", "interact"),
  presample = NULL,
  copula = "gaussian",
  rotation = 0,
  theta_link = ~1,
  gap = NULL,
  gap_link = c("none", "power"),
  gas = FALSE,
  split = c("auto", "total", "full"),
  nq = 11L,
  adaptive = TRUE,
  n_starts = 4L,
  seed = 1L,
  vcov = c("sandwich", "hessian"),
  fixed = NULL,
  threads = NULL,
  control = list()
)
```

## Arguments

- formula:

  A two-sided formula `y ~ x + ...` with one outcome.

- data:

  A data frame or
  [`panel_data()`](https://brassbe1982.github.io/PanelAI/reference/panel_data.md)
  object.

- id, time:

  Entity and wave columns; `time` must be an integer wave index. After
  the first missing wave the rows of an entity are dropped. An entity
  whose modelled sequence has a block of more than three periods (with
  probit, ordered probit, Poisson or negative binomial outcomes: four or
  more modelled periods) is dropped with a message; the fit is refused
  only when every entity has one. With a Tobit outcome a block is a run
  of censored values together with the uncensored periods on either side
  of it (e.g. the sequence 1.2, 0, 0, 0.7 is one block of four; 0.5, 0,
  0.7, 0, 0.9 is two blocks of three and is fitted); an entity with a
  block of four or more is not dropped, because that would select on the
  outcome, and the fit is refused (use the first four waves of every
  entity, three under `"heckman"`, instead).

- margin:

  One of `"gaussian"`, `"probit"`, `"oprobit"` (outcome `1..J`),
  `"poisson"`, `"negbin"`, `"tobit"` (left-censored at 0).

- lag:

  Lag function `g()`: `"default"` or an alternative listed in the Model
  section.

- initial:

  `"wooldridge"` (default) or `"heckman"` (refused with a probit margin,
  and with an ordered probit of two observed categories, unless
  `control$allow_heckman_probit = TRUE`).

- ic_means, cre_ti:

  Initial-condition and Mundlak columns (see Model).

- presample:

  Optional one-sided formula of extra wave-1 variables (`heckman` only;
  refused under `"wooldridge"`).

- copula:

  Serial copula family: `"gaussian"`, `"clayton"`, `"gumbel"`,
  `"frank"`, `"independence"`, or `"t"` (all-continuous sequences only).

- rotation:

  Rotation of a Clayton or Gumbel copula (0, 90, 180, 270).

- theta_link:

  One-sided formula of the copula covariate link (`split = "full"`
  only), evaluated at the period that ends each pair. The years between
  waves must be declared through `gap`, also when they enter
  `theta_link`: only then does rule F4 refuse a gap-dependent link below
  the four-wave threshold; a gap column used in `theta_link` without
  `gap =` is treated as an ordinary covariate.

- gap:

  Name of a column with the years between waves `t - 1` and `t`.

- gap_link:

  `"none"` or `"power"` (Gaussian copula, `split = "full"`).

- gas:

  Logical: score-driven copula parameter (see above).

- split:

  `"auto"`, `"total"` or `"full"` (see above).

- nq:

  Number of quadrature nodes.

- adaptive:

  Logical: adaptive quadrature.

- n_starts:

  Number of optimisation runs (at least 8 with `heckman`); one more run
  starts from the mirror point where there is one (section "Likelihood
  and estimation").

- seed:

  Seed of the random starts (the session RNG is restored). The first two
  starts (eight under `"heckman"`) do not depend on it (section
  "Likelihood and estimation").

- vcov:

  `"sandwich"` (entity-clustered, default) or `"hessian"`.

- fixed:

  Named link-scale values held fixed (names as in `coef(fit)`); finite,
  except `-Inf` for `log_sd_b` (sd_b = 0) and `cop:z_r2`. Their standard
  errors are `NA`, and the other standard errors treat them as known.

- threads:

  Threads of the compiled likelihood (default `NULL`:
  `getOption("PanelAI.threads")`, otherwise 2; under `R CMD check` 1 by
  default and at most 2).

- control:

  List: `allow_functional_form` (rules F3, F4), `gas_min_M`,
  `split_threshold = c(share = 0.10, n = 200)` (the four-wave threshold
  of `split`), `regular` (thresholds of the regular-maximum rule, as in
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)),
  `force_vcov`, `quad_check`, `tol_abs` (1e-2), `tol_per_entity` (1e-4):
  the check with `2 nq + 1` nodes warns above
  `max(tol_abs, tol_per_entity * N)`, the rule and the defaults of
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  and
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  (one rule for the three models; the evidence for `1e-4` comes from
  fits of
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md),
  see its help page, and the Monte Carlo study has no fit of this
  model), `maxit`, `reltol`, `outer_max`, `polish_max`,
  `heckman_restarts`, `mirror_start` (`TRUE`: the run from the mirror
  point, section "Likelihood and estimation"), `kendall_max`, `trace`,
  `allow_heckman_probit` (`FALSE`: `initial = "heckman"` with a probit
  margin, or with an ordered probit of two observed categories, is
  refused; `TRUE` for research use, every fit without a regular maximum
  is then flagged `fit$unreliable`).

## Value

An object of class `c("panelai_fit", "panelai_dyncopula")` with methods
`print`, `summary`, `coef(scale = )`, `vcov`, `logLik`, `nobs`,
`predict`, `residuals` and the estimand functions
[`asd()`](https://brassbe1982.github.io/PanelAI/reference/asd.md),
[`persistence()`](https://brassbe1982.github.io/PanelAI/reference/persistence.md),
[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
[`transition()`](https://brassbe1982.github.io/PanelAI/reference/transition.md),
[`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md),
[`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md).
Components include `loglik`, `regular`, `split`, `split_rule`,
`identification`, `counts` (entities by modelled periods), `n4`, `runs`,
`maxima` (the distinct regular maxima of the multistart; its attribute
`"mirror"` is the outcome of the mirror run), `mirror` (the record of
the run from the mirror point), `flags` (`no_regular`, `top_irregular`,
`multiple_maxima`, `n_maxima`, `n_best_repeat`, `mirror_failed`,
`boundary_only`), `heckman_maxima`, `gas_info`, `quad` and `timing`.
`boundary` (`NULL` when no boundary refit was triggered) describes the
boundary refit (the last one when the rule was applied more than once,
`passes`): `name` (the coordinate set to the boundary), `trigger`, `LR`,
`loglik`, `regular` and `coefficients` (of the refit), `kept` (adopted
as the reported fit), `maximum` (`FALSE` when a point of the line that
leaves the boundary is more than 0.01 above the reference, the refit
under the first trigger (or the run made from the probe when it came
back to the band `sd_b/s < 0.02`) and the higher of the selected run and
the refit under the second; the refit is then not adopted), `slope` and
`probe` (section "Likelihood and estimation"), `withheld` (`TRUE` when
it would have been kept but is not adopted under `initial = "heckman"`
with a probit margin, or an ordered probit with two observed categories,
a safeguard) and `kappa_fixed` (the refit held `w1:kappa` at 1).
`unreliable` is `TRUE` for a fit under `initial = "heckman"` with a
probit margin (or an ordered probit of two observed categories; only
with `control$allow_heckman_probit = TRUE`) that has no regular maximum,
whether or not a boundary refit was withheld: its point estimates are
then not determined by the data,
[`print()`](https://rdrr.io/r/base/print.html) says so and the estimand
functions warn.

## Model

For the modelled periods `t = 2..T_i` (`initial = "wooldridge"`)
`eta_it = x_it' beta + h_i' delta + g(y_i,t-1)' lambda + a_i` with
`a_i = g(y_i1)' xi_1 + xbar_i' xi_2 + x_i1' xi_3 + b_i`,
`b_i ~ N(0, sd_b^2)`, and `y_it = F^{-1}(U_it; eta_it)` where the latent
uniforms form a Markov chain with pair copula `C_theta`. The lag
function `g()` is `y` (probit, Gaussian), the indicators of categories
`2..J` (ordered probit; `lag = "linear"`: the category), `log1p(y)`
(counts; `"indicator"`, `"both"`) and `(1{y > 0}, y)` (Tobit;
`"level"`). `ic_means = "modelled+initial"` (default) uses the means
over the modelled periods and the initial-wave values (the remedy of
Rabe-Hesketh and Skrondal 2013); `"modelled"` the means only; `"all"`
the means over all waves (replication only). With `cre_ti = "none"` the
same `xi` and `sd_b` apply to entities with different numbers of waves;
`"intercept"` adds indicators of `T_i`, `"interact"` also interacts the
mean and initial columns with them (Wooldridge 2019; parts (a), (b)).

`initial = "heckman"` models all waves: wave 1 has its own reduced-form
index `w_i1' pi + kappa b_i` (with its own constant, also for the
ordered probit) and the chain starts at wave 1. A regressor that does
not vary in wave 1 (the dummy of a later period, a trend in a panel
whose entities all start in the same wave), or that is collinear there
with the regressors before it, is left out of the wave-1 index, with a
message and a note: the wave-1 constant and the other columns span it,
so the model is unchanged, and the index of the later waves keeps the
regressor. The loading is bounded, `kappa = 20 tanh(w1:kappa / 20)` (so
`w1:kappa` on the link scale equals `kappa` to 1% for `|kappa| <= 3`).
With a probit margin it is refused by default, because with three waves
the data hardly determine `sd_b` and the wave-1 loading (see
`control$allow_heckman_probit`). An ordered probit with two observed
categories is the same model as the probit (one threshold identifies no
scale ratio between wave 1 and the later waves; the likelihood is the
probit's up to the coding of the outcome) and is treated as the probit
in every rule of `heckman`: refused by default, and with the opt-in it
has the restarts, the withheld boundary refit and the flag
`fit$unreliable` described here for the probit. The count is of the
categories observed in the data, so an outcome coded `1, 3` is such a
model. With every margin, `initial = "heckman"` is refused when no
entity has three waves (not identified) and always runs at least 8
starts; for the probit these are followed by restarts from the
observationally equivalent points of the correlation system (the regular
maxima, compared at `2 nq + 1` nodes, are kept in `fit$heckman_maxima`).
With a discrete margin, entities with four or more waves are dropped (a
discrete run of four periods; see the arguments `id`, `time`), so
`heckman` with probit or ordered-probit outcomes is in practice a
three-wave model. At `sd_b = 0` (fixed by the user or by the boundary
refit) `kappa` is not identified and is held at 1.

Identification under `initial = "heckman"` (the statements are for
latent-normal margins and a Gaussian serial copula with a constant
parameter, on `sd_b > 0`):

- Gaussian and Tobit margins: `kappa`, `sd_b` and `rho` are globally
  identified, given that the lag coefficient is identified from the
  means (a time-varying regressor with a non-zero coefficient, or a
  wave-1 coefficient on the first-wave regressor), so that the
  covariances of the composite errors are; the closed-form result
  assumes this, with three waves and with four or more, and without it
  identification has only numerical support and is weaker. With three
  waves the result rests on the restriction that wave 1 has the same
  `sigma` as the later waves. With four or more waves it does not:
  `sd_b`, `sigma` and `rho` come from waves 2 onwards alone, and wave 1
  gives `kappa`. The ordered probit with three or more observed
  categories is globally identified with three waves through the shared
  thresholds, at the level of the correlations of the composite errors
  and the threshold ratio (that the cell probabilities identify these in
  the layout of `heckman` is not shown). These fits carry no
  identification warning.
  [`summary()`](https://rdrr.io/r/base/summary.html) has a note:
  "globally identified with four or more waves; kappa is weakly
  identified when sd_b is small relative to sigma" when the four-wave
  threshold (`control$split_threshold`) holds, and otherwise that
  `kappa`, `sd_b` and `rho` are identified through the restriction on
  wave 1 and may be weakly identified. Both notes say "on sd_b \> 0".

- Global identification is not strong identification: the information on
  `kappa` vanishes in proportion to `sd_b^2` whatever the number of
  waves. With a small `sd_b` relative to `sigma` the fit often ends at
  the boundary refit `sd_b = 0` or without a regular maximum, which the
  regular-maximum rule and the boundary refit report.

- Probit margin, and an ordered probit with two observed categories,
  which is the same model (both run only with
  `control$allow_heckman_probit = TRUE`): locally, not globally,
  identified, at the level of the three correlations of the composite
  errors. Whenever the serial correlation is positive a second parameter
  point has the same likelihood, and the fit warns. The second point can
  have a very large `|kappa|` and then lies outside the parameter space
  of the fit (`|kappa| < 20`).

- Independence copula with a latent-normal margin: the model is the
  restriction `rho = 0` of the cases above, and `kappa` and `sd_b` are
  globally identified with three or more waves (for the probit and the
  ordered probit at the level of the correlations; the second point of
  the probit needs `rho > 0`).
  [`summary()`](https://rdrr.io/r/base/summary.html) has a note and the
  fit carries no identification warning. The default refusal of the
  probit applies with this copula too.

- Other serial copula families, covariate or gap links and count margins
  (with every copula): global identification of `kappa`, `sd_b` and
  `theta` has not been established. The fit warns when the four-wave
  threshold fails, and
  [`summary()`](https://rdrr.io/r/base/summary.html) has a note
  otherwise.

## Identification and `split`

With latent-normal margins (`gaussian`, `probit`, `oprobit`, `tobit`), a
Gaussian serial copula and at most three waves per entity, heterogeneity
(`sd_b`) and serial dependence (`rho`) are not separately identified;
only the total residual persistence `r1` is. `split = "total"` writes
the same model in the coordinates `(s, r1, r2)`: `s` the composite scale
(fixed at 1 for the probit and ordered probit, so the coefficients are
`gamma/s`), `r1`, `r2` the correlations of composite errors one and two
periods apart (`r2` only if some entity has four or more waves). It is
exactly equivalent to `"full"` for every pattern of `T_i`.
`split = "full"` estimates `(sd_b, theta)` and is refused where it is
not identified (rules F1 to F4: F1, no entity has three or more waves;
F2, with no entity of four or more waves, a latent-normal margin and a
Gaussian copula with a constant parameter, where the split is exactly
not identified; F3, with no entity of four or more waves in the other
cases, where only functional form identifies the split; F4, a
gap-dependent link below the four-wave threshold. F3 and F4 can be
overridden with `control$allow_functional_form`). The four-wave
threshold is at least 200 entities and 10% of them
(`control$split_threshold`); the share counts the entities left after
the data rules, i.e. after the single-wave entities (under
`"wooldridge"`) and the entities with a long discrete run (see the
arguments `id`, `time`) are dropped. `"auto"` chooses `"full"` when the
threshold holds, else `"total"`. The count of 200 comes from the Monte
Carlo study of the model: with a Gaussian margin, the 95% interval of
`rho` of the full form covered 0.875 with 180 four-wave entities of 2000
and 0.955 with 219 and with 402. The threshold is a convention, not a
guarantee: with a probit margin, 500 entities and four waves for all of
them that interval covered 0.700.
`control = list(split_threshold = c(share = 0.10, n = 100))` gives a
lower threshold; the two rules below apply under any threshold. Two
rules keep the requested serial copula in view when `"auto"` does not
choose `"full"` by the threshold. (i) `copula = "independence"` is
fitted in the full form whatever the threshold, as long as some entity
has three waves: it has no serial parameter and no split to identify,
and the total form would replace it by the Gaussian copula, so that a
likelihood-ratio test of serial dependence made with two default calls
would be 0 by construction. This changes the default fit with the
independence copula on every panel below the threshold, three-wave
panels included. With no entity of four or more waves that likelihood
ratio is still 0, now by identification: with a latent-normal margin the
independence copula with `sd_b` free and the Gaussian serial copula have
the same likelihood whenever the total residual persistence `r1` is not
negative, and with a count margin a serial copula would be identified by
functional form only (rule F3). The fit then has a note that `rho = 0`
is assumed and cannot be tested on this panel (for a count margin, also
that the split is assumed, not estimated); it is not a warning and the
fit is the one asked for. (ii) When `"auto"` resolves to `"total"` on a
panel with four-wave entities and the requested family is replaced (by
the Gaussian copula, latent-normal margins) or dropped (a count margin,
fitted with the independence copula and `sd_b` free), the fit **warns**,
names what was replaced and points to `split = "full"`. "Requested"
includes the default `copula = "gaussian"`: a call with a count margin
and no `copula` argument on such a panel warns that the Gaussian serial
copula was dropped. With no four-wave entity, and when `split = "total"`
is asked for, the replacement is a message (a note for a count margin),
as before. Covariate (`theta_link`) and gap-power (`gap_link = "power"`,
`rho_it = rho1^gap_it`) links are available only under `"full"`; with a
gap link the split is identified from three-wave entities only by the
functional form of the link. For count margins `"total"` fixes the
copula at independence (the split is assumed).

`gas = TRUE` (Gaussian margin and copula) makes `atanh(rho)` follow a
score-driven recursion; it is refused unless half of the entities have
at least `control$gas_min_M` (default 10) modelled periods, its
parameters are very weakly identified with few waves (`fit$gas_info`),
and no test of a constant copula is offered.

## Likelihood and estimation

The likelihood is exact for every entity whose sequence decomposes into
blocks of at most three periods (every entity with at most four waves
under `"wooldridge"`, three under `"heckman"`, and every all-continuous
sequence); entities with longer discrete runs are dropped (a Tobit panel
with such an entity is refused). One random effect is integrated by
adaptive Gauss-Hermite quadrature (`nq` nodes, checked with `2 nq + 1`).
The compiled likelihood (Model B's kernels) returns analytic scores;
full ML uses BFGS, a Newton polish and the regular-maximum rule of Model
B, with multistart.

Local maxima. With a Gaussian (or Tobit) margin the later waves are
`y_it = lambda y_i,t-1 + x_it' beta + c_i + b_i + e_it` with
`e_it = rho e_i,t-1 + v_it`, that is
`(1 - lambda L)(1 - rho L) y_it = (1 - rho L) x_it' beta + (1 - rho)(c_i + b_i) + v_it`:
the left-hand side is symmetric in the lag coefficient and the serial
correlation, and only the lagged regressors and the start of the
sequence tell the two apart: wave 1 under `initial = "heckman"`, and
under `"wooldridge"` the first modelled period (wave 2), whose
disturbance has the marginal variance `sigma^2` and not that of the
innovation. The likelihood can therefore have two local maxima, one near
`(lambda, rho)` and one near `(rho, lambda)`, also where the model is
globally identified. The starts of the multistart take the lag
coefficient from the fit without a serial copula and can all end at the
same maximum, so one more run starts from the mirror point of the best
run (the two swapped, with `(1 - rho) sd_b`, the time-invariant part of
the index times `1 - rho` and the innovation variance
`sigma^2 (1 - rho^2)` kept; `control$mirror_start`, default `TRUE`; run
`"mirror"` in `fit$runs`). It is made for Gaussian and Tobit margins
with a serial copula that has a constant parameter, under both
treatments of the first wave and both values of `split` (with three
waves under `split = "total"` the start `(lambda + 2 r1, -r1)` is a
heuristic, and its lag coefficient can exceed 1); other margins have no
such closed form and no mirror run. The trade-off between state
dependence and serial dependence exists for the probit, ordered probit
and count margins as well, without a closed form (the lag acts on the
observed outcome, the copula on the latent error); their starts take the
lag coefficient and the sign of the dependence from the same preliminary
fit and can all end in one basin, so a profile in the lag coefficient is
advisable when both are free. `fit$maxima` lists the distinct regular
maxima found, for every margin (one row each: log-likelihood, distance
from the highest, number of runs, natural values of the lag coefficients
and of the dependence parameters), `fit$flags$n_maxima` counts them and
`fit$flags$multiple_maxima` is `TRUE` when there are two or more (also,
as in Models B and D, when regular runs reach the same log-likelihood at
different points, which is one row of `fit$maxima`). The highest is the
run selected (the boundary refit `sd_b = 0` and the restarts from the
equivalent points of the probit under `"heckman"` come after this
selection and have their own records),
[`summary()`](https://rdrr.io/r/base/summary.html) has a note, and the
fit warns when the second one is within `qchisq(0.95, 2) / 2 = 3.0` of
the first, because the data then hardly choose between two readings of
the persistence. The record and the warning are not limited to Gaussian
margins: a probit under `initial = "heckman"` (opt-in) whose starts end
at two regular maxima has them too. For example, the log wage of
[`plm::Males`](https://rdrr.io/pkg/plm/man/Males.html) (eight waves,
`initial = "heckman"`) has a local maximum at lag 0.56, serial
correlation -0.31, log-likelihood -2052.85; the maximum is at lag -0.33,
serial correlation 0.66, -2019.70. A multistart is not a proof of a
global maximum: a profile of the log-likelihood in the lag coefficient
(`fixed = c("lag.<y>" = value)` on a grid) shows the shape.

The outcome of the run from the mirror point is recorded in `fit$mirror`
(`attempted`, `outcome`, `failed`, and `runs`: label, log-likelihood,
whether regular, whether at the boundary `sd_b = 0`, lag coefficient,
the reason when not regular, and `class` with `same_as`) and printed. A
mirror run is read by what it established (`class`): `"regular"`, it
ended at a regular maximum; `"returned"`, it converged, away from the
boundary `sd_b = 0`, to a point that an earlier run had found
(`same_as`; log-likelihoods within 0.001 or free coordinates within
0.01), regular or not, so the run from the mirror point came back to the
point of the starts; `"boundary"`, it is the run that the multistart
selects and the boundary rule below acts on it (or it ended at the
boundary `sd_b = 0` at the log-likelihood of the selected run, itself at
that boundary); `"failed"` otherwise. A mirror run that ends at `sd_b`
near 0 while a run away from the boundary is selected is `"failed"`,
converged or not: the boundary rule looks at the selected run only. When
the first run is `"failed"`, a second run is made in two stages (run
`"mirror2"`: the lag coefficient and the copula parameter are first held
at their mirror values while the other parameters adjust, then every
parameter is released). When both have failed the basin of the opposite
sign was not explored: `fit$mirror$outcome` is `"failed"`,
`fit$flags$mirror_failed` is `TRUE`, the fit warns, and
`fit$flags$n_maxima = 1` then does not say that the likelihood has one
maximum. (On the log employment of
[`plm::EmplUK`](https://rdrr.io/pkg/plm/man/EmplUK.html) under
`"wooldridge"` with year dummies the starts end at 748.5974, a point
irregular only through `log_sd_b`, the second mirror run converges to
that point, and the outcome is `"returned to a point of the starts"`;
the boundary refit is then adopted as before.) The mirror run is made
once, from the run selected among the starts, before the boundary rule:
when that rule ends at a run `"interior"`, `fit$mirror` describes the
mirror of the run selected before it, not of the reported maximum. An
example of a failed first mirror run: on the log hours of
[`plm::LaborSupply`](https://rdrr.io/pkg/plm/man/LaborSupply.html) with
the 61 men whose hours leave `[1/2, 2]` times their median set aside
(`initial = "heckman"`), the starts end at 2539.09 (lag 0.654) and the
first mirror run ends without convergence at 1640.60; the second run
reaches the higher maximum 2548.04 at lag -0.277, serial correlation
0.619.

The boundary refit (`sd_b = 0`; under `split = "total"`, `r2 = r1^2`;
the rule of
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md))
is adopted only if the boundary is a maximum. On the log scale the score
of `log_sd_b` vanishes as `sd_b` goes to 0 whatever the data, so a run
that did not converge can stop there. The log-likelihood is evaluated on
a line that leaves the refit (`sd_b` from 0.02 to 0.75 times `sigma`, or
times 1 for the margins without a scale, at a constant variance of
`b + e` when `sigma` is free; under `"heckman"` the loading `kappa` at
-1, 0.5, 1 and 2). Parameters in `fixed` keep their values on the line
and in the run made from it: with `log_sigma` fixed, `sd_b` leaves 0 at
that `sigma`. The best point of the line is compared with a reference:
under the first trigger of the boundary refit (an estimate at the
boundary) the refit itself, so that `fit$boundary$maximum` says that the
log-likelihood does not rise by more than 0.01 along the line; under the
second trigger (a run irregular only through this coordinate, with the
likelihood-ratio rule) the higher of the selected free run and the
refit, so that `maximum` then says that no point of the line is more
than 0.01 above every run made so far (the free run can be up to 1.35
above the refit, and `slope` can be positive with `maximum` `TRUE`).
When the best point is more than 0.01 above the reference, the refit is
not adopted (`fit$boundary$maximum` is `FALSE`, with `slope`, the
forward difference of the log-likelihood in `sd_b^2` at the boundary,
and `probe`: `gain` over the refit, `loglik`, `at`, `kappa`, the
`reference` and `returned`), a run with the parameters of the fit free
starts from that point (run `"interior"`), and the selection and the
rule are applied again (three passes at most; the rule stops earlier,
with a warning and no regular maximum, when the run does not change the
selection). One case ends otherwise: under the first trigger, when the
run `"interior"` comes back into the band that the boundary refit treats
as the boundary (`sd_b/s < 0.02`; under `split = "total"` the internal
coordinate of `r2` below -15, that is `r2` at `r1^2`), with a small
score (rule R2), without a contribution at the numerical floor and at a
log-likelihood not below the point it started from, the rise seen on the
line leads back into the band; the reference becomes that run, `maximum`
is `TRUE` although `probe$gain` exceeds 0.01, the refit is adopted, and
`fit$boundary$probe$returned` names the run. The run need not have
converged, and this does not say that the likelihood has a maximum
inside the band: on the ridge of the loading `kappa` under `"heckman"`
with three waves and no random effect it stops with the loading at its
bound. The refit adopted is that of the run selected before the probe.
The log-likelihood of the selected run is never the evidence for this.
Under `"heckman"` `slope` is the largest of the four loadings of the
line, not a property of the boundary alone: the one-sided derivative in
`sd_b^2` is a quadratic in `kappa`, and a rise that needs a loading
outside these four is not seen. When a refit is adopted although no run
of the multistart was regular, `fit$flags$boundary_only` is `TRUE` and
[`print()`](https://rdrr.io/r/base/print.html) says so next to "regular
maximum: yes": the refit is regular in the coordinates it leaves free,
and `fit$flags$n_maxima` is 0. An example of a boundary that is not a
maximum: for the log hours of
[`plm::LaborSupply`](https://rdrr.io/pkg/plm/man/LaborSupply.html) under
`"wooldridge"` with the lag coefficient and the serial correlation fixed
(`fixed = c("lag.lnhr" = -0.150, "cop:z_rho" = 0.426)`) the boundary
refit has log-likelihood -191.99, whereas the maximum given the fixed
values is -85.40 at `sd_b = 0.140`.

With a coefficient of the index in `fixed` (the lag coefficient of a
profile, for example), the start values are computed given the fixed
values: the pooled regression takes the fixed coefficients as an offset,
and when the preliminary fit without a serial copula ends at `sd_b = 0`
it is made again there and its coefficients are used. `seed` moves the
random starts only: the first two starts (the first eight under
`"heckman"`) are a fixed grid, so a second fit with another seed and the
same `n_starts` repeats them, and `n_starts` has to be raised to obtain
other starts.

A run that ends without optimiser convergence at a point that meets the
other conditions of the regular-maximum rule (small score and Newton
decrement, negative definite Hessian, R4) is continued once from that
point when no run is regular (run `"<label>+"`); rule R1 itself is
unchanged.

The mode search of the adaptive quadrature starts at `b_i = 0`. Where
the contribution of an entity is at the numerical floor `1e-300` there
(a sequence of very large counts), the search starts instead at the best
point of a grid (nodes left at 0 would miss the mode, and the
log-likelihood would move with the number of nodes). A limit remains for
Clayton and Gumbel serial copulas: the probability of a cell in the far
upper tail of the margin (a count many standard deviations above its
mean) is computed by differences that lose all digits, and such a
contribution stays at the floor whatever the random effect; the
reflection that cures this is available only for the radially symmetric
families (Gaussian, t, Frank). The fit warns when contributions are at
the floor at the estimate (`fit$quad$n_floor`). A floored piece at a
quadrature node is counted only when that node carries more than `1e-12`
of the likelihood of its entity; otherwise the count would grow with the
number of nodes where the outer nodes of an entity with very large
counts are floored without any effect on the integral. The number counts
values at nodes: a piece that is at the floor where the mass of its
entity is counts once for each node with weight.

## References

Hyslop, D. R. (1999). State dependence, serial correlation and
heterogeneity in intertemporal labor force participation of married
women. Econometrica, 67, 1255-1294.
[doi:10.1111/1468-0262.00080](https://doi.org/10.1111/1468-0262.00080)

Wooldridge, J. M. (2005). Simple solutions to the initial conditions
problem in dynamic, nonlinear panel data models with unobserved
heterogeneity. Journal of Applied Econometrics, 20, 39-54.
[doi:10.1002/jae.770](https://doi.org/10.1002/jae.770)

## See also

[`panel_dyncop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop_truth.md),
[`asd()`](https://brassbe1982.github.io/PanelAI/reference/asd.md),
[`persistence()`](https://brassbe1982.github.io/PanelAI/reference/persistence.md)

## Examples

``` r
d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 4)
fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                    n_starts = 1)
fit
#> Dynamic copula panel (Model C) 
#> Call: panel_dyncop(formula = y ~ x, data = d, id = "id", time = "time", 
#>     margin = "probit", n_starts = 1)
#> Outcome: y (probit); lag function: y
#> Serial copula: gaussian; initial conditions: wooldridge
#> split: total (rule: auto -> total: 0 of 80 entities have four or more waves (threshold: at least 200 and 10%))
#> Entities by modelled periods M_i: 2: 80; n4 = 0
#> Source of identification of the split: total residual persistence r1; the split between heterogeneity and serial dependence is not reported (use dependence(fit, implied_split = TRUE))
#> N = 80, modelled rows = 160; log-likelihood: -59.406904; regular maximum: yes
#> 
#> Coefficients (link scale):
#> (Intercept)           x       lag.y        ic.y      mean.x      init.x 
#>     -0.6946      0.5516      0.3047      1.3395      0.4280     -0.0309 
#>    cop:z_r1 
#>      0.8480 
asd(fit)
#>   quantity from to  estimate std.error
#> 1 P(y = 1)    0  1 0.0782683 0.1438854
```
