# PanelAI plug-in contract (models B to D)

This file tells developers how to add a model to
[`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md).
It is excluded from the package build (`.Rbuildignore`).

## Registry

Models live in the internal environment `.panel_registry`
(`R/panel_lm.R`). A model is added with

``` r

register_panel_model(name, fit, label, inference = c("t", "z"),
                     vcov = c("conventional", "cluster", "cluster_ss"),
                     vcov_fun = NULL, multivariate = FALSE, family = "B")
```

- `vcov`: the variance types the model accepts, any character values
  (for an ML model e.g. `c("sandwich", "opg", "hessian")`). The engine
  checks the user’s `vcov` against this set only;
  `panel_lm(vcov = NULL)` selects the first type, which is therefore the
  model’s default.
- `vcov_fun`: optional `function(object, type)` returning the variance
  of a fitted object for any declared `type`. `vcov(fit, type = )` calls
  it. If it is `NULL`, `vcov(fit, type = )` recomputes a least squares
  variance from `fit$ls` (see below). An ML model therefore either
  supplies `vcov_fun`, or stores every variant in the fit and supplies a
  `vcov_fun` that picks one, or writes its own `vcov` method for class
  `panelai_<model>`.
- `multivariate`: `TRUE` lets a `cbind(y1, ..., yK) ~ x` response pass
  the frame stage (see below). Univariate models reject such a response.

Registration happens at load time: add one call (or a
`register_model_B()` function) to `.onLoad()` in `R/zzz.R`, after
`register_model_A()`. Do not overwrite the Model A names (`pooling`,
`within`, `between`, `fd`, `random`, `mundlak`, `mg`, `ccemg`).
[`panel_models()`](https://brassbe1982.github.io/PanelAI/reference/panel_models.md)
lists the registry. `register_panel_model()` is internal; this is
sufficient while Model B lives in the same package.

## Model options

Options passed through `panel_lm(...)` must be named arguments of the
fitter (other than `fs`, `vcov` and `...`); any other name is an error.
Declare every option as a formal argument of `fit`.

## The frame and the fitter

`fit(fs, vcov, ...)` receives

- `fs`: a `panelai_frame` built by
  `panel_frame(formula, data, id, time, multivariate = )`: the sorted
  estimation sample with response `y` (vector; `NULL` for a multivariate
  response), `Y` (n x K matrix, for multivariate models only; a single
  response then gives K = 1), `K`, model matrix `Z`, integer entity
  index `g` in `1..N`, period index `tix` in `1..Tn`, original `ids` and
  `times`, `Ti`, `N`, `n`, `Tn`, `balanced`, `has_int`, `int_col`,
  `tv_cols`, `ti_cols`, `terms`, `xlevels`, `contrasts`, `id`, `time`.
  Rows are sorted by entity, then period.
- Missing values (joint rule): the estimation sample is listwise. A row
  is used only if every outcome of the
  [`cbind()`](https://rdrr.io/r/base/cbind.html) response and every
  regressor is observed; `N`, `Ti`, entity means and cross-sectional
  averages are computed on that common sample. A model that wants
  outcome-specific samples must handle the `NA` itself (for example by
  calling `panel_frame()` once per outcome on its own) and document the
  rule.
- Time-invariant columns follow a scale-invariant rule
  (`time_invariant()` in `R/panel_frame.R`).
- `vcov`: one of the declared types (already checked by the engine).
- `...`: the model options.

It returns a list, preferably built with `finish_fit()`
(`R/models_A.R`), with at least `coefficients` (named), `vcov`,
`vcov_type`, `residuals`, `fitted.values`, `df.residual`, `nobs`, `N`,
`Ti`, `entity_ids`, `balanced`, `model` (the registered name),
`inference` (`"t"` or `"z"`), `formula`, `terms`, `id`, `time`, `notes`
(character, possibly empty) and `resid_index` (data frame of the entity
and period of each residual, or `NULL`). The engine adds `call` and
`label` and sets the class `c("panelai_fit", "panelai_<model>")`.

The `panelai_fit` methods assume a single residual vector:
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`panel_cd()`](https://brassbe1982.github.io/PanelAI/reference/panel_cd.md)
use `residuals`, `fitted.values` and `resid_index` as they are. A
multivariate model must either store them for one outcome (and say
which) or write its own methods for `panelai_<model>` (for example
[`residuals()`](https://rdrr.io/r/stats/residuals.html) returning an n x
K matrix, and a `panel_cd` method).
[`summary()`](https://rdrr.io/r/base/summary.html) works for any model
whose [`vcov()`](https://rdrr.io/r/stats/vcov.html) works.

`vcov(fit, type = )` without `vcov_fun` needs `fit$ls`, a least squares
fit from `ls_fit()` (transformed design `W`, residuals `e`, cluster
index `g`, `XtXi`).

## Compiled code

Model B may add Rcpp code. That needs, in `DESCRIPTION`,
`LinkingTo: Rcpp` and `Rcpp` added to `Imports`; in the package
documentation (`R/PanelAI-package.R`) the roxygen tags
`@useDynLib PanelAI, .registration = TRUE` and
`@importFrom Rcpp sourceCpp`, which write
`useDynLib(PanelAI, .registration = TRUE)` and the import to
`NAMESPACE`; `src/` with the C++ files, `RcppExports` generated by
[`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html),
and `src/*.o`, `src/*.so`, `src/*.dll` in `.gitignore`. All of this is
present for the Model B likelihood: `src/dual.h` (forward-mode dual
numbers), `src/cop_kernel.h`, `src/margins.h`, `src/period.h` and
`src/loglik.cpp`; `src/Makevars` lists the header dependencies of
`loglik.o` (make tracks only the `.cpp` files otherwise). The compiled
code is reached through `.mcop_loglik(..., engine = "cpp")` (the
default; `engine = "R"` is the pure-R reference) and
`.mcop_adapt(..., engine = )`; the R side that packs the model for C++
is `R/mcop_cpp.R`. Threads: for each entity the margins (which use the R
math library, which may call the R API) and the quadrature sum run
serially, and the period contributions run in an OpenMP region
(`control$threads`; at most 2 under `R CMD check`) that uses only the
package’s own thread-safe numerics (`src/mathfn.h`) and never calls the
R API; errors inside the region are recorded and raised after it, with
their message. `src/covdec.cpp` (covariance decomposition) is serial.

The Model A fitters are pure R and must keep reproducing `plm` to 1e-8
(`tests/testthat/test-modelA-plm.R`). A compiled replacement of a shared
helper (`gmean()`, `within_tf()`, `ls_fit()`, `twoway_demean()`) must
pass the Model A tests before it replaces the R version.

## Model D (copula control function inside Model B)

- `register_model_D()` (`R/cfcop_fit.R`) registers `"cfcopula"` with
  `vcov = c("default", "analytic", "bootstrap", "naive")`, a `vcov_fun`,
  `multivariate = TRUE` and `family = "D"`. `"default"` stands for “not
  given” (`panel_lm(vcov = NULL)` selects the first declared type), and
  `fit_cfcop()` resolves it to `"analytic"` for `K = 1`, and for `K = 2`
  when `.cfcop_tpd19_passed` is `TRUE`, otherwise to `"bootstrap"`.
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  is the exported wrapper.
- Reuse of Model B: the control `nu_hat` is an extra outcome of the
  internal Model B object, with a Gaussian margin whose `log_sigma` (0)
  and `log_sd_b` (`-Inf`: removed from the quadrature) are fixed, so
  that `K = 1` is B’s two-outcome model with the endogeneity link as its
  pair copula and `K = 2` is B’s three-outcome D-vine with the control
  as the continuous pivot. The compiled likelihood and analytic
  gradients are B’s; no new compiled code. The control’s density factor
  `phi(nu)` is subtracted from the log-likelihood (a constant). E2 is
  B’s model with the control columns as regressors. `R/cfcop_prepare.R`
  builds the first stage, the ranks by `T_i` group and the designs;
  `R/cfcop_estimate.R` the IFM/ML orchestration with B’s optimiser and
  regular-maximum rule; `R/cfcop_variance.R` the two-step influence
  functions and the entity bootstrap.
- Estimands:
  [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
  [`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md),
  [`joint_pe()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
  and
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  (B’s functions) dispatch on class `panelai_cfcopula` with one line
  each and use `fit$internal`, a `panelai_mcopula` object of the
  internal model at the Model D estimate with the Model D variance and
  influence functions.
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  inherits the intervals of Model B from that object; the node check
  uses Model B’s `control`, so its tolerances are B’s
  (`tol_per_entity = 1e-4`, one rule for Models B, C and D).
- Shared files touched: `R/zzz.R` (one line), `DESCRIPTION` (`splines`
  in Imports), `R/mcop_estimands.R` (four dispatch lines),
  `.Rbuildignore` (`^\.git$`: in a git worktree `.git` is a file, which
  R CMD build would otherwise ship), `NAMESPACE` (roxygen), `NEWS.md`,
  this file.

## Tests

Model B tests go in their own files. The check that Gaussian
random-intercept ML on the Mundlak equation returns the
[`panel_fe()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
slopes to 1e-5 belongs to the Model B test file. The test panels come
from `tests/testthat/helper-panels.R`; `test-modelA-inputs.R` shows a
dummy multivariate model registered with its own variance types.

## Model B as the first plug-in

- `register_model_B()` (`R/mcop_fit.R`) registers `"mcopula"` in
  `.onLoad()` with `vcov = c("sandwich", "hessian")`, a `vcov_fun`,
  `multivariate = TRUE` and `family = "B"`. The fitter is
  `fit_mcopula(fs, vcov, margins, formulas, ...)`;
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  is the exported wrapper. A list of per-outcome formulas is turned into
  one [`cbind()`](https://rdrr.io/r/base/cbind.html) formula over the
  union of the regressors (listwise sample) and passed on as the option
  `formulas`; the per-equation designs are built from `fs$data`, the
  sorted estimation sample that `panel_frame()` stores.
- Model-specific methods: the `panelai_fit` methods `print`, `summary`,
  `coef`, `vcov` and `predict` hand over
  ([`NextMethod()`](https://rdrr.io/r/base/UseMethod.html)) when a
  method for the second class `panelai_<model>` exists
  (`.has_model_method()` in `R/methods.R`). Model B defines them for
  `panelai_mcopula`, plus `logLik`.
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) and
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) return
  `n x K` matrices;
  [`panel_cd()`](https://brassbe1982.github.io/PanelAI/reference/panel_cd.md)
  refuses a matrix of residuals.

## Model C

- `register_model_C()` (`R/dyncop_fit.R`) registers `"dyncopula"` in
  `.onLoad()` after Model B, with `vcov = c("sandwich", "hessian")`,
  `vcov_fun = .dyncop_vcov_fun`, `multivariate = FALSE`, `family = "C"`.
  The fitter is `fit_dyncop(fs, vcov, margin, ...)`;
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  is the exported wrapper. Class
  `c("panelai_fit", "panelai_dyncopula")`; methods in
  `R/dyncop_methods.R`.
- Files: `R/dyncop_model.R` (data rules, designs, layout, links, the
  “total” map), `R/dyncop_loglik.R` (engine inputs, pure-R reference
  `.dyncop_ll_ref()`, adaptation, chain rule), `R/dyncop_gas.R`
  (score-driven recursion, pure R with hand-typed forward-mode
  derivatives), `R/dyncop_optim.R`, `R/dyncop_fit.R`,
  `R/dyncop_estimands.R`, `R/dyncop_sim.R`, `src/dyncop.cpp`.
- The compiled engine reuses Model B’s headers unchanged
  (`src/period.h`, `src/margins.h`, `src/cop_kernel.h`, `src/dual.h`): a
  sequence is cut into pieces of at most three periods, each computed by
  `logl2()`/`logl3()` with local dual seeds. It knows nothing of the
  parametrisation: R passes per-row `xb`, random-effect loadings and
  copula parameters, per-entity `sd_b` and ancillary parameters, and
  chains the returned derivatives (`E`, `F`, `C`, `A`, `NU`) to the link
  scale. Threads: entities run in an OpenMP region only for
  latent-normal margins (no R API); count margins run serially.
- Shared functions:
  [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  and
  [`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md)
  (`R/mcop_estimands.R`) hand a `panelai_dyncopula` fit to
  `.dyncop_ape()`, `.dyncop_dependence()`, `.dyncop_quad_check_fit()`
  (one line each);
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  has `...` for `implied_split`.
- Intervals of
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md):
  one function, `.mcop_dep_ci()` in `R/mcop_estimands.R`, decides for
  Models B, C and D between the transformed interval (a monotone
  function of one free link-scale parameter: the mapped end points of
  its Wald interval) and the delta method. A model declares which of its
  quantities are monotone (`mono`) and their parameter space (`range`);
  the function reads the parameters that move a quantity off its
  numerical gradient. Every table of
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  has the columns `conf.low`, `conf.high`, `ci.method`, and the result
  the attributes `level` and `ci_note`. The scope is the same in the
  three models: a model declares `mono` for every quantity that is
  monotone in each parameter it depends on, taken alone, not only for
  copula measures. A quantity that is not monotone in one of its
  parameters (the measures of the non-pivot pair of a vine) is not
  declared, whatever is fixed. This is a known, documented exception to
  “a fixed parameter does not count”. It has two configurations. Those
  two measures are not monotone in a tree-1 parameter in general, but
  are monotone in the tree-2 parameter alone, so with no tree-1
  parameter estimated they are delta rows of one free parameter. In a
  truncated vine (the tree-2 copula is the independence copula, or its
  parameter is fixed at independence) they are monotone in each tree-1
  parameter, so with one tree-1 parameter fixed by the user and the
  other estimated they are delta rows of one free parameter too. A
  declaration that depends on what is free, as for `re_corr` of the pair
  (B, P) below, would need their null value: in the first configuration
  their value under conditional independence given the pivot, which has
  no closed form outside the Gaussian and t types; in the second 0.
  Model D inherits both (both endogeneity links fixed; the period copula
  given the control at independence, its default, and one link fixed).
  Model C marks the rows that can be structural zeros (`zero`), which
  get standard error 0 and `"constant"` as in Model B, and its result
  has the class `panelai_dependence` (print method). An argument caught
  by `...` is an error for Models B and D; for Model C `...` takes
  `implied_split` only, named in full, `TRUE` or `FALSE`
  (`.dyncop_dots()`). Random-effect correlations: `re_corr` is declared
  `mono` where it is `tanh` of one parameter, with the gradient taken in
  that parameter: the pair of two outcomes, and the pairs (A, B) and
  (A, P) of three outcomes; the pair (B, P) is declared only when the
  other two correlation parameters are not estimated. Model D inherits
  this: the correlation of its two outcomes is the pair (A, B) of the
  internal object. The option `interval = "closed"`: for a Clayton or
  Gumbel copula the transformed intervals are closed at independence
  when the Wald test of tau = 0 does not reject (`.mcop_ci_close()`,
  called by each model on the rows of one pair copula with their
  independence values; `ci.method`
  `"transformed, closed at independence"`). The option
  `interval = "union"`:
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  takes `interval` (`"onesided"`, the default; `"union"`; `"closed"`;
  `"transformed"`; checked by `.mcop_ci_interval()`) and hands it to the
  three models. With `"union"`, `.mcop_dep_ci(union = TRUE)` returns for
  a row that would be transformed the union of the transformed and the
  delta interval, cut to the parameter space `space` that the model
  declares for the quantity (default `range`; for tau and `rho_eps` of a
  pair copula `.mcop_tau_space(family, rotation)`), with `ci.method`
  `"transformed U delta"` and the suffix `", truncated"`. A model then
  calls `.mcop_ci_close_union()` on the rows of the tail dependence and
  `rho_eps` of a Clayton or Gumbel pair copula (suffix
  `", closed at independence"`); tau and the copula parameter of Model C
  need no closure. The note of the result is
  `.mcop_ci_note_of(interval)`. The default, `interval = "onesided"`:
  the one-sided union. A model declares for each monotone quantity, next
  to `range` and `space`, the `side` of its null value (its value when
  the dependence or the heterogeneity it measures is absent): -1 when
  the null value is the lower bound of `space` and the link scale
  reaches it only in the limit, 1 when it is the upper bound, 0
  otherwise. With `side` -1, `.mcop_dep_ci(side = )` returns for a row
  that would be transformed `[max(L, min(T_lo, D_lo)), T_hi]`, with
  `side` 1 `[T_lo, min(U, max(T_hi, D_hi))]` (`.mcop_ci_onesided()`; `T`
  the transformed, `D` the delta interval, `[L, U]` = `space`), with
  `ci.method` `"transformed U delta, one-sided"` and the suffix
  `", truncated"` when the delta end point lay beyond the bound; with
  `side` 0 it returns the transformed interval. The sides in the
  package: `.mcop_null_side(family, rotation, what)` for the measures of
  a pair copula (Clayton and Gumbel: -1, and 1 for tau and `rho_eps` at
  rotation 90 or 270; every other family, the t copula included, 0); -1
  for `sd_b`, for the Clayton or Gumbel parameter of Model C and for its
  share of the heterogeneity (whichever of `log_sd_b`, `log_sigma` alone
  moves it); 0 for `re_corr`, `r1` of the total table and `B`. `r1` of
  the latent table of Model C, `w + (1 - w) rho` with `w` the share and
  `rho` the copula parameter, has the side and the `space` of the one
  free parameter that moves it: -1 and `[rho, 1]` where that is
  `log_sd_b` or `log_sigma` (the copula parameter is fixed by the user;
  `r1` is then an affine function of the share, its null value `rho` is
  reached only in the limit, and its interval is the image of that of
  the share), 0 and `[2 w - 1, 1]` where it is the copula parameter (the
  null value `w` is at the link value 0); `range` stays `[-1, 1]`. `r2`
  of that table, `w + (1 - w) rho^2`, is declared in the first of these
  cases only: `mono`, side -1 and `[rho^2, 1]` where `log_sd_b` or
  `log_sigma` alone is free and the copula parameter is fixed; it is not
  declared, so a delta row, whenever the copula parameter is free (it is
  even in `rho`). So `mono` can depend on what is free. In that first
  case `r1` and `r2` are exact increasing affine functions of the share,
  and `sefun(chain = )` computes them from the share row: the standard
  error is that of the share times the slope, and the end points and the
  label are those of the share row, mapped. That is the rule with the
  declared space and side, without a numerical derivative of
  `rho + (1 - rho) w`, which loses its digits for a share at the
  rounding level of `rho`. The estimate of the two rows is not computed
  through the map, so it is inside the mapped interval up to rounding
  only: where `(1 - rho) w` is at the rounding level of `rho` (a share
  of about 1e-12 or less, or `|rho|` within 1e-15 of 1) the estimate can
  lie 1 or 2 units of the last place outside it. The latent table exists
  for a Gaussian serial copula with a constant link only, where `rho` is
  the correlation of the copula. A new model or family follows the same
  rule: a side other than 0 only where the null value is a bound at link
  infinity, and a `space` that is the set of values the row can take
  given its link and what is fixed, not the space of the family. The
  null value is relative to the family and to its link: the side depends
  on the link scale, not on the family name alone. The Gaussian serial
  copula of Model C with the gap-power link (`rho1^gap`, `rho1` in
  `(0, 1)`) has independence at the limit of its link scale, so `theta`
  and tau have `space` `[0, 1]` and side -1 there, while the Gaussian
  copula with the link `atanh(rho)` has side 0; the t copula has its
  null value at `rho = 0` (side 0). The closure is that of
  `interval = "union"`, `.mcop_ci_close_union()`, whose test of the
  label (`"transformed U delta"` as a prefix) covers both; for the
  gap-power link it is also called on `theta`, and `.mcop_ci_close()` on
  `theta` and tau under `"closed"`.
- Known limits and test adjustments documented in the code comments:
  test designs with four discrete modelled periods are refused, so they
  run with T = 4; the same holds for probit sequences of length 4; a
  test bound for count margins with the Frank family; the Frank family
  has no rotations; the tolerance of the equivalent maxima of rule H4 is
  the quadrature error.
- Rule H3, the identification statements of `initial = "heckman"`:
  `.dyncop_heck_case()` in `R/dyncop_fit.R` puts a model in one of four
  cases, and `.dyncop_rules()` issues the message. The rule does not
  change the estimator; only `fit$warnings` and `fit$notes`. Search for
  the texts below as substrings.
  1.  Probit margin, or an ordered probit with two observed categories
      (`.dyncop_is_probit_like()`), Gaussian serial copula, constant
      parameter: an element of `fit$warnings` that contains “only
      locally identified with three waves: whenever the serial
      correlation is positive”. (b) Gaussian or Tobit margin, or ordered
      probit with three or more observed categories, same copula: no
      identification warning, and one element of `fit$notes` that
      contains either “globally identified with four or more waves;
      kappa is weakly identified when sd_b is small relative to sigma.”
      (the four-wave threshold holds and `fit$n4 >= 1`) or “with
      entities of four or more waves: on sd_b \> 0, kappa, sd_b and rho
      are identified through the restriction that wave 1 shares sigma
      (the thresholds) with the later waves, and may be weakly
      identified.”; both notes say “on sd_b \> 0”.
  2.  A latent-normal margin with the independence copula: no
      identification warning, and one element of `fit$notes` that
      contains “with the independence copula: on sd_b \> 0, kappa and
      sd_b are globally identified with three or more waves”.
  3.  Every other family, link or margin: one message that contains,
      without regard to case, “global identification of” and “under
      initial = ‘heckman’ has not been established”. In `fit$warnings`,
      when the four-wave threshold fails, it begins in lower case,
      “global identification of kappa, sd_b and theta under …”; in
      `fit$notes`, when the threshold holds, it begins with a capital,
      “Global identification of …”. A count margin with the independence
      copula has “kappa and sd_b” in place of “kappa, sd_b and theta”.
      Compare after [`tolower()`](https://rdrr.io/r/base/chartr.html). A
      consumer that looks for “locally identified” in `fit$warnings` of
      a Gaussian, Tobit or ordered-probit heckman fit finds nothing
      there and reads `fit$notes`
      ([`summary()`](https://rdrr.io/r/base/summary.html) prints them).
- An ordered probit with two observed categories under
  `initial = "heckman"` is the probit, the equivalent model.
  `.dyncop_is_probit_like(model)` is `TRUE` for `margin = "probit"` and
  for `margin = "oprobit"` with fewer than three observed categories
  (`fit$dyn$J_obs`; `fit$dyn$J` is `max(y)`). It is the one test behind
  the refusal of `initial = "heckman"` for the probit (unless
  `control$allow_heckman_probit = TRUE`), the equivalent-point restarts
  of rule H4, the withheld boundary refit (`fit$boundary$withheld`) and
  `fit$unreliable`. A consumer that offers `initial = "heckman"` by
  margin (as `PanelAIapp` does) must count the categories of an ordered
  outcome.
- Runs, maxima and data rules (the development record is in
  `NEWS-dev.md`). What a consumer of the fits can meet:
  - **Model C, runs and maxima.** `fit$runs` can hold the runs
    `"mirror"` (from the mirror point of the best start run: lag
    coefficient and serial correlation swapped; Gaussian and Tobit
    margins with a serial copula; switched off by
    `control$mirror_start = FALSE`) and `"<label>+"` (the continuation
    of a run that failed R1 only, when no run was regular), so that the
    number of rows can exceed `fit$n_starts`. `fit$maxima` (`NULL`
    without a regular run) has one row per distinct regular maximum of
    the multistart, the highest first: `loglik`, `below`, `n_runs`,
    `run` and the natural values of the lag coefficients and of the
    dependence parameters. `fit$flags` has `n_maxima`, and
    `multiple_maxima` is `TRUE` when it is two or more, and also, with
    any `n_maxima`, when regular runs reach the same log-likelihood at
    different points (its meaning in Models B and D, which it keeps
    there). The record is made for every margin. With two or more rows,
    one element of `fit$notes` contains “regular local maxima of the
    likelihood were found” (it ends “the multistart selected the
    highest”: a boundary refit or an equivalent point of rule H4 adopted
    afterwards has its own note), and when the second is within 3.0 of
    the first, one element of `fit$warnings` contains “hardly choose
    between them”.
  - **Model C, `initial = "heckman"`**: a regressor that does not vary
    in wave 1 has no coefficient `w1:<name>`; one element of `fit$notes`
    begins “Wave-1 index:”. A formula with period dummies does not stop.
  - **`quad_check(fit, nq = NULL, refit = NULL)`**: for a Model C fit
    the default result has the columns `nq`, `loglik`, `delta`;
    `refit = TRUE` returns the table of Model B (`parameter`,
    `estimate`, `refit`, `change_se`; attributes `max_change`, `nq`,
    `loglik`).
  - **[`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)**:
    `ci.method` can be “delta, truncated” (a delta interval cut to the
    parameter space of its quantity), in the three models. For a Model C
    fit with the independence copula the result is not an empty list:
    `random_effect` (one row, `sd_b`) and, for latent-normal margins,
    `latent`.
  - **[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)**:
    an outcome among the regressors of another equation stops the fit
    under `method = "ifm"` or `cre = "mundlak"`, and under
    `method = "ml"` with `cre = "none"` unless
    `control$allow_recursive = TRUE` (an entry of `control`, default
    `FALSE`); the error message contains “recursive (triangular)
    system”. With the opt-in one element of `fit$warnings` contains
    “recursive (triangular) system” (and “identified by an exclusion
    restriction”; the clause on the functional form names the outcome on
    the right-hand side) and one of `fit$notes` begins “Recursive
    system”. A cyclic system (outcomes that are regressors of each
    other’s equations, directly or through a third equation) stops the
    fit under every method, with or without the opt-in; the message
    contains “simultaneous (cyclic) system”.
  - **[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)**:
    an outcome among the regressors of an outcome equation or among the
    instruments stops the fit, in the list and in the
    [`cbind()`](https://rdrr.io/r/base/cbind.html) form, with no opt-in;
    the message contains “an outcome is on the right-hand side”.
  - **[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md),
    ties**: under `control$allow_ties = TRUE` with more than 1% tied
    rows one element of `fit$warnings` begins “Ties allowed
    (control\$allow_ties)" (it is also in
    \`fit\$notes`) and says whether the first-stage within residuals, which are ranked, are tied.`fit\$first_stage`has`tie_share_within`(the deviations of the regressor from its entity mean; the tie message reads "of the deviations of the regressor from its entity mean"),`tie_share_resid`(first-stage within residuals, within their rank groups; values equal up to rounding error,`1e-10`relative, are tied),`n_distinct_x`and`n_distinct_within`(the distinct values of`x_it -
    min_s
    x_is`, the deviation of the regressor from the smallest value of its entity). The two elements named`\_within\`
    differ in their base: the entity mean for the tie share, the entity
    minimum for the count.
  - **[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md),
    a discrete endogenous regressor.** The rule: the refusal, with the
    threshold of ten distinct values of the regressor or of its
    within-entity variation, counted independently of the length of the
    panel, and the refusal of a deterministic within variation. The
    count uses the statistic `x_it - min_s x_is`, which makes it
    independent of the length of the panel, with a tolerance and a guard
    on ties. A consequence of the statistic: a regressor with more than
    ten values on a grid that is coarse against its within variation
    (integer codes, a count with small changes, a coarsely rounded
    level) is stopped under case (ii), also under the override. A
    discrete regressor stops the fit **with or without
    `control$allow_ties`, and whether or not the tie rule applies**: (i)
    ten or fewer distinct values of the regressor, some of them shared
    (the message contains “is binary” for two values and “is discrete (”
    otherwise); (ii) between two and ten distinct values of
    `x_it - min_s x_is`, fewer than the `n - N + 1` of a regressor
    without ties (“is discrete within entities”). Case (ii) stops, on
    the default path, a regressor that has no tied value at all: an
    entity level plus the calendar (`a_i + t`) in a panel of at most ten
    waves, a level plus a step common to all entities. The message
    contains “control\$allow_ties does not apply” only when more than 1%
    of the rows are tied. The bootstrap samples are not checked.
  - **Contributions at the floor**: `fit$quad$n_floor` of a
    [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
    fit counts the values of period contributions at the floor `1e-300`
    at the estimate at quadrature nodes that carry more than `1e-12` of
    the likelihood of their entity, a
    [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
    fit has the same element, and both fits warn when it is positive:
    one element of `fit$warnings` contains “of period contributions at
    quadrature nodes are at the floor” (for a
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    fit “of pieces of sequence contributions at quadrature nodes are at
    the floor”; one period at the floor counts once for each node with
    weight). `.mcop_loglik()` returns the count with this rule from both
    engines.
  - **The adaptive quadrature**: `.mcop_adapt()` and `.dyncop_adapt()`
    start the mode search of an entity at the best point of a grid when
    one of its contributions is at the floor at zero random effects;
    otherwise at zero. The compiled functions and the R references
    follow the same rule. `.mcop_no_longjmp()` muffles the warnings of
    R’s math library that contain “underflow to -Inf”.
- Mirror runs, boundary refits and the step-1 boundary test. What a
  consumer of the fits can meet:
  - **Model C, runs.** `fit$runs` can hold the runs `"mirror2"` (the
    second run from the mirror point, made when the first has the class
    `"failed"` below), `"interior"` and `"interior2"` (a run with the
    parameters of the fit free, those in `fixed` at their values, from
    the best point found above a boundary refit that is not a maximum)
    and `"boundary2"`, `"boundary3"` (the refits of the later passes; a
    pass is not made when the run of the pass before did not change the
    selection).
  - **Model C, the mirror run.** `fit$mirror` (always a list):
    `attempted`, `outcome` (a character string), `failed`, `runs`
    (`NULL` or a data frame: `run`, `loglik`, `regular`, `at_boundary`,
    `lag`, `reason`, `class`, `same_as`) and, when attempted, `from`.
    `class` is `"regular"`, `"returned"` (the run converged, away from
    the boundary of the random effect, to a point that an earlier run,
    `same_as`, had found, regular or not), `"boundary"` (the selected
    run with a trigger of the boundary refit on it, or a run at the
    boundary of the random effect at the log-likelihood of the selected
    run, itself at that boundary) or `"failed"`. The outcomes are
    `"same maximum"`, `"another maximum, higher"`,
    `"another maximum, lower"`,
    `"regular maximum (the starts had none)"`,
    `"returned to a point of the starts"`,
    `"ended at the boundary of the random effect"`, `"failed"`,
    `"no mirror point"` and `"switched off"`. `fit$flags$mirror_failed`
    (always present, also after a run `"interior"`) is `TRUE` when every
    run from the mirror point has the class `"failed"`; one element of
    `fit$warnings` then contains “the basin of the opposite sign was not
    explored”, and `fit$flags$n_maxima = 1` does not say that the
    likelihood has one maximum. `attr(fit$maxima, "mirror")` is the
    outcome. The mirror run is made from the run selected among the
    starts, before the boundary rule (`fit$mirror$from`).
  - **Model C, the boundary refit.** `fit$boundary` has `maximum`
    (`TRUE`, `FALSE`, or `NA` when the refit was not probed because it
    was not going to be adopted), `slope`, `probe` (`NULL` or a list:
    `gain`, `loglik`, `at`, `kappa`, `reference`, `returned`) and
    `passes`. `maximum` is `FALSE` when the best point of the probe is
    more than 0.01 above `probe$reference`: the log-likelihood of the
    refit under the trigger `"estimate at the boundary"` (or, when the
    run `"interior"` came back into the band `sd_b/s < 0.02`
    (`z_r2 < -15` under `split = "total"`) with a small score (R2),
    `n_floor` 0 and a log-likelihood not below its start, that run;
    **`maximum` is then `TRUE` with `probe$gain` above 0.01**: the
    adopted refit is below a point of the probe and below that run,
    which need not have converged; `probe$returned` is then its label,
    `maximum` is `TRUE` and the refit is adopted with the run
    `"interior"` in `fit$runs`), the higher of the selected run and the
    refit under the other triggers (there `maximum = TRUE` says that no
    point of the probe is above every run made so far; `slope` and
    `probe$gain` can be positive). `kept` is `FALSE` when `maximum` is
    `FALSE`. `fit$flags$boundary_only` is `TRUE` when a refit was
    adopted and no run of the multistart was regular (`fit$regular` is
    `TRUE` and `fit$flags$n_maxima` is 0 there).
  - **Models B and D, the step-1 boundary test.** The elements of
    `fit$re_boundary_test` can have `maximum`, `slope`, `probe_gain`,
    `probe_reference` (as in Model C: the refit under the trigger
    `"sd_b/s < 0.02"`, the higher of the selected run and the refit
    under `"irregular through log_sd_b"`), `returned` (the label of a
    run `i<pass>` that came back to `sd_b/s < 0.02` with a small score
    and `n_floor` 0, when the refit is adopted on that ground; `maximum`
    is then `TRUE` with `probe_gain` above 0.01), `passes` and
    `loglik_boundary`; `accepted` is `FALSE` when `maximum` is `FALSE`.
    [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
    also returns `re_boundary_test`. Step-1 runs can be labelled
    `i<pass>` and `b<pass>.<i>`.
  - Internal functions: `.dyncop_pooled(m0, fixed = NULL)` (fixed
    coefficients as an offset), `.dyncop_boundary_probe()`,
    `.dyncop_mirror_record()`, `.dyncop_mirror_class()`,
    `.mcop_boundary_probe()`, `.mcop_boundary_check()` (the two probes
    take `free` and leave the coordinates that are not free where they
    are).
  - **Model C, `fit$step0`.** `par` (what the starts are built from),
    `loglik` and `end` (the log-likelihood and the end point of the
    preliminary fit; `end` differs from `par` after a second preliminary
    fit at `sd_b = 0`, flag `second`, and when the fit was not used,
    flag `used`).
- The four-wave threshold of Model C. What a consumer of the fits can
  meet:
  - **The default of `control$split_threshold` of
    [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
    is `c(share = 0.10, n = 200)`**: `thr_ok` of `.dyncop_rules()` is
    `n4 >= 200 && n4 >= 0.10 * N`, with `N` the entities left after the
    data rules. A fit stores the threshold it used in
    `fit$control$split_threshold`, and
    `dependence(fit, implied_split = TRUE)` reads it there: a fit made
    with another threshold keeps the threshold it was made with.
  - For a panel with 100 to 199 entities of four or more waves (at least
    10% of the entities) the default call is below the threshold:
    `fit$split` is `"total"` (under `"wooldridge"`; for a latent-normal
    margin the layout then has `cop:z_r1` and `cop:z_r2` and no
    `log_sd_b`, and `fit$family` is `"gaussian"` whatever copula was
    requested; for a count margin `fit$family` is `"independence"` and
    the layout has no `cop` block), `fit$split_rule` begins with “auto
    -\> total”, and a link stops the fit. A requested independence
    copula is the exception to all of this sentence (item “`"auto"` and
    the requested family” below): `fit$split` is `"full"` and
    `fit$family` is `"independence"`.
    [`persistence()`](https://brassbe1982.github.io/PanelAI/reference/persistence.md)
    of a probit or ordered-probit fit made in the total form has the two
    players SD and R (not SD, H and S of the full form), and a `fixed`
    vector that names a parameter of the full form stops (below).
    `split = "full"` adds the warning of rule F4; under
    `initial = "heckman"` the note of rule H3 is the one of a panel
    below the threshold (case (b)) or becomes a warning (case (c)). A
    consumer that needs the split on such a panel passes
    `split = "full"`, or a lower threshold, for example
    `control = list(split_threshold = c(share = 0.10, n = 100))`.
  - The texts that quote the threshold (`fit$split_rule`, the refusal of
    rule F4, the warning of case (c)) read “(threshold: at least 200 and
    10%)”. A user-supplied `split_threshold` is applied as given.
  - **`"auto"` and the requested family.** (a) With
    `copula = "independence"` and an entity of three or more waves
    `.dyncop_rules()` returns `split = "full"` under `"auto"` whatever
    the threshold; `rule` begins with “auto -\> full (independence
    copula: no split to identify)”.
    2.  When `"auto"` resolves to `"total"`, `n4 >= 1` and the family is
        replaced (latent-normal margins) or dropped (count margins), the
        element `warn` of the rules, and so `fit$warnings` and a
        [`warning()`](https://rdrr.io/r/base/warning.html) of the fit,
        has the text of `.dyncop_msg_auto_family` (“split = ‘auto’
        resolved to ‘total’ (…)”); `.dyncop_rules(quiet = FALSE)` does
        not emit the message “split = ‘total’ uses the Gaussian serial
        copula” in that case, and emits it with `n4 = 0` or an explicit
        `"total"`. A consumer that treats warnings of a fit as failures
        meets this one, for latent-normal and for count margins. The
        requested family includes the default `copula = "gaussian"`: a
        default call with a count margin on such a panel has the
        warning. Rules (a) and (b) apply under any `split_threshold`.
  - Rule (a) with `n4 = 0`: under `"auto"` the element `note` of the
    rules, and so `fit$notes`, has one more text, `.dyncop_msg_indep_n4`
    for a latent-normal margin (“split = ‘auto’ with the independence
    copula and no entity of four or more waves: rho = 0 is assumed and
    cannot be tested on this panel. …”) and `.dyncop_msg_indep_n4_count`
    for a count margin (which ends “the split is assumed, not
    estimated.”). No warning, no message, no change of the fit; not
    under an explicit `split`, not under `initial = "heckman"`, not with
    `n4 >= 1`. `rule` of rule (a) reads “auto -\> full (independence
    copula: no split to identify): ” and does not end with “;
    independence copula” (the other full-form rule texts of the
    independence copula keep that ending).
  - The error of a `fixed` vector with names outside the layout ends
    with “These are the parameters of the ‘total’ form: split = ‘auto’
    resolved to ‘total’ ().” when `"auto"` chose `"total"`, followed by
    “Pass split = ‘full’ to fix a parameter of the full form ().” for
    the names found in the full-form layout of the model as requested,
    and by “Not a parameter of either form: .” for the others.
