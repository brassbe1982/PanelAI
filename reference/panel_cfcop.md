# Copula control function in a correlated-random-effects copula panel (Model D)

Fits Model D of PanelAI: Model B
([`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md))
with one continuous endogenous regressor `x` whose correlation with the
period disturbances is controlled by a copula control function. The
first stage is the within regression of `x` on the time-varying
exogenous regressors (and the excluded instruments, if any); the control
is the rank transform of the within residual within groups of entities
with the same number of periods `T_i`, `V = rank / (n_T + 1)` over all
rows of the group, `nu = qnorm(V)`; the outcome disturbances are linked
to the control by the endogeneity link copula (default Gaussian,
`rho_k`). For one outcome the period contribution is Model B's
two-outcome contribution with the control as a continuous outcome of
density one; for two outcomes it is Model B's three-outcome D-vine with
the control as the continuous pivot (tree 1: the two links; tree 2: the
period copula of the outcomes given the control). The Mundlak means
include those of `x` and of the control (`mean.nu`, dropped when
identically zero, as in a balanced two-wave panel).

## Usage

``` r
panel_cfcop(
  formula,
  data,
  id = NULL,
  time = NULL,
  endog,
  instruments = NULL,
  include_instruments = FALSE,
  flexible_control = FALSE,
  margins,
  link = "gaussian",
  copula = "independence",
  rotation = 0,
  cf = "within",
  rank_by = c("Ti", "pooled"),
  cre_ti = c("none", "intercept", "interact"),
  re = c("correlated", "diagonal"),
  method = c("ifm", "ml"),
  vcov = NULL,
  B = 199L,
  nq = NULL,
  adaptive = TRUE,
  n_starts = NULL,
  seed = 1L,
  fixed = NULL,
  e2_knots = 5L,
  threads = NULL,
  control = list()
)
```

## Arguments

- formula:

  A formula (one outcome), a
  [`cbind()`](https://rdrr.io/r/base/cbind.html) formula (two outcomes,
  same regressors) or a list of formulas. The endogenous regressor must
  be a regressor of at least one equation. An outcome must not be among
  the regressors of an equation (its own or another) or among the
  instruments: every regressor other than `endog` is taken as exogenous,
  so the outcome would enter the first stage of the endogenous regressor
  and its entity mean every equation. Such a formula is refused, and
  there is no opt-in (for a triangular system of outcomes see `formula`
  in
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)).

- data:

  A data frame or
  [`panel_data()`](https://brassbe1982.github.io/PanelAI/reference/panel_data.md)
  object.

- id, time:

  Entity and period columns.

- endog:

  Name of the endogenous regressor (continuous; more than 1% tied rows
  stop the fit unless `control$allow_ties = TRUE`). The rule counts the
  rows whose value of the regressor is shared with another row; the
  message also gives the share for the deviations of the regressor from
  its entity mean (`fit$first_stage$tie_share_within`). The control is
  built from the ranks of the first-stage within residual, so a
  regressor with values repeated across entities (a rounded wage, a
  price common to a group) can have many ties and no tied residual.
  Under the override the fit warns, and the warning gives the number of
  distinct values of the regressor (`fit$first_stage$n_distinct_x`),
  that of its deviations from the smallest value of its entity
  (`fit$first_stage$n_distinct_within`; the two elements named `_within`
  differ in their base: the tie share is that of the deviations from the
  entity mean, the count that of the deviations from the entity minimum)
  and the tie share of that residual within its rank groups
  (`fit$first_stage$tie_share_resid`; values equal up to rounding error,
  `1e-10` relative, count as tied). With a tie share of the residual
  above 1% the ranks of the control are tied; otherwise the ranks are
  hardly affected, and the continuity of the regressor remains an
  assumption that its repeated values speak against.

  A discrete regressor is refused, with or without the override and
  whether or not the tie rule applies, because a discrete endogenous
  regressor is not implemented and the copula control is not valid for
  one whatever the ranks. Two cases count as discrete. (i) A regressor
  with ten or fewer distinct values, some of them shared (a binary one
  is the plainest case). (ii) A regressor whose within-entity variation
  takes ten or fewer values: the first stage is a within regression, and
  the count is that of the distinct values of `x_it - min_s x_is`, the
  deviation from the smallest value of the entity, over all rows. It
  does not depend on the number of periods or on the balance of the
  panel. An entity level plus a binary switch has many values and two
  values of these deviations. An entity level plus a trend (`a_i + t`:
  age, experience, tenure without breaks) has as many values of them as
  there are waves, so it is refused in a panel of at most ten waves
  although no two rows share a value of the regressor: its within
  variation is the calendar, not a continuous variable. A regressor
  whose deviations are all different apart from the zero of each entity
  is not concerned, however small the sample. Case (ii) is a sufficient
  sign only: a switch whose size differs across entities is not caught,
  and a within variation on a few unequally spaced values has more
  differences than values (five values give up to eleven). In the other
  direction, a regressor with more than ten values is refused when it
  lies on a grid that is coarse against its within variation, so that
  its differences within entities take ten or fewer values, also under
  the override. Examples: integer codes 1 to 15 observed over three
  waves; a count whose changes within an entity stay within four units
  either way; a level rounded to one decimal with a within standard
  deviation of about 0.2. With a finer grid or more within variation
  (twenty codes, changes of five units, a within standard deviation of
  0.4 in the same examples) the count exceeds ten, and the tie rule and
  its override apply as usual. The refusal is decided on the estimation
  sample; the bootstrap samples of `vcov = "bootstrap"` are not checked
  again.

- instruments:

  Optional character vector of excluded instruments (time-varying).

- include_instruments:

  Logical: E4 (instruments in the outcome).

- flexible_control:

  Logical: E2 (flexible control).

- margins:

  Character vector of length `K` (1 or 2): `"gaussian"`, `"probit"`,
  `"oprobit"`, `"poisson"`, `"negbin"`, `"tobit"`.

- link:

  Endogeneity link family: `"gaussian"` (default), `"frank"`,
  `"clayton"` or `"gumbel"` (sensitivity analysis; identification within
  the family only). The link of the second outcome is the copula of
  `(V, U_2)`. Rotations of Clayton and Gumbel links:
  `control$link_rotation`.

- copula:

  Two outcomes: the period copula given the control (`"independence"`
  default, `"gaussian"`, `"frank"`, `"clayton"`, `"gumbel"`).

- rotation:

  Rotation of `copula` (Clayton and Gumbel).

- cf:

  Control: `"within"` only (the pooled control, which ranks the residual
  with the regressor's entity effect, is not offered).

- rank_by:

  `"Ti"` (ranks within groups of equal `T_i`, default) or `"pooled"`.

- cre_ti, re:

  As in
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  (`re`: `"correlated"` or `"diagonal"`).

- method:

  `"ifm"` (two-step) or `"ml"` (two outcomes; one outcome is always
  fitted by maximum likelihood).

- vcov:

  `NULL` (the default rule above), `"analytic"`, `"bootstrap"` or
  `"naive"`.

- B:

  Bootstrap replications.

- nq:

  Gauss-Hermite nodes per random-effect dimension (default 7).

- adaptive, n_starts, seed, fixed:

  As in
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md);
  `fixed` uses the names of `coef(fit)` (e.g. `cfx1:z_rho`).

- e2_knots:

  Interior knots of the E2 spline.

- threads:

  Threads of the compiled likelihood (default `NULL`: `control$threads`
  if given, otherwise `getOption("PanelAI.threads")`, otherwise 2; under
  `R CMD check` 1 by default and at most 2).

- control:

  List: Model B's entries (see
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md))
  and `allow_ties` (`FALSE`), `link_rotation` (0), `diag_R` (199,
  bootstrap replications of the non-normality p-value computed at fit
  time), `h_nu` (1e-5, step of the derivatives in the control),
  `boot_seed` (seed of the bootstrap draws; default `seed`). The
  quadrature check with `2 nq + 1` nodes uses the rule and the
  tolerances of
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  and
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md):
  it warns above `max(tol_abs, tol_per_entity * N)` with
  `tol_abs = 1e-2` and `tol_per_entity = 1e-4` (one rule for the three
  models). The evidence for `1e-4` comes from fits of
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  (see its help page): the Monte Carlo study has no fit of this model,
  whose entity integral differs (the control is a continuous pivot of a
  vine with one more outcome). For this model the threshold is therefore
  the common rule, not a calibration of its own; compare estimates
  across `nq`
  ([`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md))
  when the check warns or the application is sensitive.
  `fit$quad$n_floor` counts the values of period contributions at
  quadrature nodes that are at the numerical floor `1e-300` at the
  estimate (at nodes that carry weight, so one period at the floor
  counts once for each such node; see
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)),
  and the fit warns when there are any.

## Value

An object of class `c("panelai_fit", "panelai_cfcopula")` with, besides
the common elements, `estimator`, `coefficients` (link scale; names of
the form `<y>:<x>`, `<y>:mean.nu`, `cfx<k>:z_rho`, `cop12:<par>`),
`vcov_all` (`analytic`, `naive`, and `bootstrap` when computed),
`influence` (two-step influence functions, `N x p`), `first_stage`,
`diagnostics` (see
[`cf_diagnostics()`](https://brassbe1982.github.io/PanelAI/reference/cf_diagnostics.md)),
`boot` (the bootstrap estimates), `loglik`, `runs`, `regular`, `quad`,
`re_boundary` (outcomes whose `sd_b` is fixed at 0 by the boundary refit
of step 1), `re_boundary_test` (per outcome, `NULL` or the record of
that refit, as in
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md),
section "Random effects at the boundary": the refit is adopted only if
the boundary is a maximum, `maximum`, `slope`, `probe_gain`,
`probe_reference`) and `internal` (the Model B object used by
[`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md),
[`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
and
[`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)).

## Estimators

- E1 (copula only; `instruments = NULL`): identified by the
  non-normality of the within innovation only; weak at `T = 2, 3`
  (variance inflation of tens to hundreds) and possibly badly biased
  when the endogeneity runs through the raw innovation. It is a
  sensitivity analysis, also allowed on two-wave data, with warnings.

- E2 (`flexible_control = TRUE`): first stage on `(z, q)`; the link term
  is replaced by an additive flexible control
  `a_0 nu + sum_j a_j B_j(xdd)` (a cubic B-spline in the within residual
  with `e2_knots` interior knots, plus its Mundlak means), identified by
  the exclusion of the instruments.

- E3 (default with `instruments`): first stage on `(z, q)`, Gaussian
  link, identified by the exclusion and by non-normality.

- E4 (`include_instruments = TRUE`): the instruments (and their means)
  also enter the outcome; identified by non-normality only.

## Variance

`vcov = "analytic"` is the two-step variance, which accounts for the
estimated first stage and the rank step (influence functions with the
rank and generated-regressor terms); `"bootstrap"` resamples entities
and reruns the first stage, the ranks and the estimation `B` times, from
the full-sample estimate and with the full-sample refit decisions held
(a boundary refit `sd_b = 0`, a correlation fixed at 0, and the user's
`fixed`): it is a bootstrap conditional on those decisions. Replications
that end at an irregular maximum are kept and counted
(`attr(fit$boot, "n_irregular")`, with a warning); failed ones are
omitted. `"naive"` treats the control as data (valid only for the
exogeneity test, and only when the estimated control does not affect its
null distribution; see
[`exog_test()`](https://brassbe1982.github.io/PanelAI/reference/exog_test.md)).
The default (`vcov = NULL`) is the analytic variance for one and for two
outcomes (for two outcomes it has been validated by Monte Carlo: SE /
Monte Carlo SD 0.90-1.14 at `R = 200` with `T = 2`, `T = 3` and `T_i` in
`{2, 3}`). The analytic and naive variances are always computed and
stored in `fit$vcov_all`.

## References

Breitung, J., Mayer, A. and Wied, D. (2024). Asymptotic properties of
endogeneity corrections using nonlinear transformations. The
Econometrics Journal. arXiv:2207.09246.

Haschka, R. E. (2022). Handling endogenous regressors using copulas: a
generalization to linear panel models with fixed effects and correlated
regressors. Journal of Marketing Research, 59, 860-881.
[doi:10.1177/00222437211070820](https://doi.org/10.1177/00222437211070820)

Park, S. and Gupta, S. (2012). Handling endogenous regressors by joint
estimation using copulas. Marketing Science, 31, 567-586.
[doi:10.1287/mksc.1120.0718](https://doi.org/10.1287/mksc.1120.0718)

## See also

[`panel_cfcop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_sim.md),
[`cf_diagnostics()`](https://brassbe1982.github.io/PanelAI/reference/cf_diagnostics.md),
[`exog_test()`](https://brassbe1982.github.io/PanelAI/reference/exog_test.md),
[`cf_test()`](https://brassbe1982.github.io/PanelAI/reference/cf_test.md),
[`first_stage()`](https://brassbe1982.github.io/PanelAI/reference/first_stage.md),
[`cf_ape()`](https://brassbe1982.github.io/PanelAI/reference/cf_ape.md),
[panelai_cfcopula-methods](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md).

## Examples

``` r
d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0.5,
                     e_dist = "exponential", seed = 1)
fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                   instruments = "q", margins = "gaussian",
                   vcov = "naive", n_starts = c(margin = 1),
                   control = list(diag_R = 19))
fit
#> Copula control function in a CRE copula panel (Model D) 
#> Call: panel_cfcop(formula = y1 ~ x + z, data = d, id = "id", time = "time", 
#>     endog = "x", instruments = "q", margins = "gaussian", vcov = "naive", 
#>     n_starts = c(margin = 1), control = list(diag_R = 19))
#> Estimator: E3 (joint: instruments and copula)
#> Outcomes: y1 (gaussian); endogenous regressor: x; instruments: q
#> Endogeneity link: gaussian
#> Control: within residual ranked by T_i group
#> Method: maximum likelihood; N = 60, n = 180, balanced, T = 3
#> Log-likelihood: -272.8324; regular maximum: yes
#> 
#> Coefficients (link scale):
#> y1:(Intercept)           y1:x           y1:z      y1:mean.x      y1:mean.z 
#>        0.97438        0.26417        0.98834        0.48121        0.72896 
#>     y1:mean.nu   y1:log_sigma    y1:log_sd_b     cfx1:z_rho 
#>       -0.12433        0.17433       -0.08452        0.85127 
exog_test(fit, lr = FALSE)
#> T0: exogeneity test, H0: independent link(s) (cfx1:z_rho) 
#>  test statistic df   p.value                     variance
#>  Wald     57.34  1 3.664e-14 naive (valid for this model)
#> Reported test (first row): Wald (default = "wald").
# \donttest{
summary(fit)
#> Copula control function in a CRE copula panel (Model D) 
#> Call: panel_cfcop(formula = y1 ~ x + z, data = d, id = "id", time = "time", 
#>     endog = "x", instruments = "q", margins = "gaussian", vcov = "naive", 
#>     n_starts = c(margin = 1), control = list(diag_R = 19))
#> Estimator: E3 (joint: instruments and copula)
#> Outcomes: y1 (gaussian); endogenous regressor: x; instruments: q
#> Endogeneity link: gaussian
#> Control: within residual ranked by T_i group
#> Method: maximum likelihood; N = 60, n = 180, balanced, T = 3
#> Log-likelihood: -272.8324; regular maximum: yes
#> Variance: naive (control treated as data; valid only for T0, and only in the cases of ?exog_test)
#> First stage: within R^2 = 0.2996; instrument coefficient(s): q = 0.586
#> 
#> Link scale:
#>                Estimate Std. Error z value Pr(>|z|)    
#> y1:(Intercept)  0.97438    0.13986   6.967 3.25e-12 ***
#> y1:x            0.26417    0.12096   2.184   0.0290 *  
#> y1:z            0.98834    0.12622   7.831 4.86e-15 ***
#> y1:mean.x       0.48121    0.21255   2.264   0.0236 *  
#> y1:mean.z       0.72896    0.33850   2.153   0.0313 *  
#> y1:mean.nu     -0.12433    0.86083  -0.144   0.8852    
#> y1:log_sigma    0.17433    0.08147   2.140   0.0324 *  
#> y1:log_sd_b    -0.08452    0.12010  -0.704   0.4816    
#> cfx1:z_rho      0.85127    0.11242   7.572 3.66e-14 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Natural scale (delta-method standard errors):
#>                Estimate Std. Error
#> y1:(Intercept)   0.9744    0.13986
#> y1:x             0.2642    0.12096
#> y1:z             0.9883    0.12622
#> y1:mean.x        0.4812    0.21255
#> y1:mean.z        0.7290    0.33850
#> y1:mean.nu      -0.1243    0.86083
#> y1:sigma         1.1904    0.09698
#> y1:sd_b          0.9190    0.11037
#> cfx1:rho         0.6917    0.05863
cf_diagnostics(fit, R = 49)
#> Non-normality diagnostic of the within residual
#>  group rows  kappa  VIF n_eff  skew exkurt skew_raw exkurt_raw p.value
#>  T = 3  180 0.0277 36.1  4.99 0.875   1.96     2.14       3.92    0.02
#> p.value: parametric bootstrap of kappa under normal innovations (R = 49).
#> skew_raw, exkurt_raw: implied by iid innovations.
#> n_eff = rows x kappa; weak-identification warning below 100.
#> Share of tied values of x: 0
#> Warning: the copula correction is weakly identified: effective rows n_eff = rows x kappa = 5, below 100 (kappa = 0.0277, variance inflation 36 relative to OLS without endogeneity)
ape(fit, "y1", "x")
#>   outcome variable quantity  estimate std.error
#> 1      y1        x     E[y] 0.2641737 0.1209584
# }
```
