# Changelog

## PanelAI 0.2.0

First release on CRAN. The package fits four families of panel data
models with one interface (a formula, a data frame, and the names of the
entity and time variables).

### Models

- **Model A, classical benchmarks.**
  [`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  and its wrappers
  [`panel_pooled()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md),
  [`panel_fe()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md),
  [`panel_between()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md),
  [`panel_fd()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md),
  [`panel_re()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md),
  [`panel_mundlak()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md),
  [`panel_mg()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  and
  [`panel_ccemg()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md);
  conventional and entity-clustered variances; the Hausman test in its
  contrast and regression forms
  ([`panel_hausman()`](https://brassbe1982.github.io/PanelAI/reference/panel_hausman.md))
  and the cross-section dependence test
  ([`panel_cd()`](https://brassbe1982.github.io/PanelAI/reference/panel_cd.md)).
  The estimates agree with those of the plm package in the cases the two
  packages share.
- **Model B, multivariate copula panel regression.**
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  fits two or three outcomes of mixed type (Gaussian, probit, ordered
  probit, Poisson, negative binomial, Tobit) with correlated random
  effects and a copula for the outcomes of one period, in two steps or
  by full maximum likelihood, with sandwich standard errors.
- **Model C, dynamic copula panel.**
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  fits one outcome with a lagged dependent variable, a random effect and
  a copula for the serial dependence, with the initial conditions of
  Wooldridge (2005) or of Heckman type. It separates state dependence
  from heterogeneity and serial dependence.
- **Model D, copula-based endogenous panel regression.**
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  fits a panel regression with one endogenous regressor through a copula
  control function, with or without instruments, alone or together with
  a second outcome.

### After a fit

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) for every model;
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) (and so
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html)) for Models B, C and D.
- Estimands:
  [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md)
  (average partial effects),
  [`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
  and
  [`joint_pe()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
  (probabilities of joint events and their partial effects),
  [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  (dependence measures with intervals),
  [`asd()`](https://brassbe1982.github.io/PanelAI/reference/asd.md),
  [`persistence()`](https://brassbe1982.github.io/PanelAI/reference/persistence.md)
  and
  [`transition()`](https://brassbe1982.github.io/PanelAI/reference/transition.md)
  (Model C),
  [`cf_ape()`](https://brassbe1982.github.io/PanelAI/reference/cf_ape.md)
  (Model D).
- Tests and diagnostics:
  [`exog_test()`](https://brassbe1982.github.io/PanelAI/reference/exog_test.md),
  [`cf_test()`](https://brassbe1982.github.io/PanelAI/reference/cf_test.md),
  [`cf_diagnostics()`](https://brassbe1982.github.io/PanelAI/reference/cf_diagnostics.md)
  and
  [`first_stage()`](https://brassbe1982.github.io/PanelAI/reference/first_stage.md)
  (Model D),
  [`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md)
  (quadrature accuracy) and
  [`profile_nu()`](https://brassbe1982.github.io/PanelAI/reference/profile_nu.md)
  (degrees of freedom of a t copula).

### Simulators

- [`panel_mcopula_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_sim.md),
  [`panel_dyncop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop_truth.md)
  and
  [`panel_cfcop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_sim.md)
  draw panels with known parameter values;
  [`panel_mcopula_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_truth.md),
  [`panel_dyncop_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop_truth.md)
  and
  [`panel_cfcop_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_truth.md)
  return these values in the layout of the fitted coefficients.

### Model D: diagnostic, exogeneity test, simulator

- [`cf_diagnostics()`](https://brassbe1982.github.io/PanelAI/reference/cf_diagnostics.md)
  reports the effective number of rows `n_eff = rows x kappa` (the rows
  divided by the variance inflation `VIF`) and warns that the copula
  correction is weakly identified when `n_eff` is below 100, or below
  200 with a probit or ordered-probit outcome (argument `min_neff`). The
  thresholds were calibrated by simulation: every simulated design in
  which the copula assumption holds and the copula-only estimators
  failed materially (intervals that under-covered, or a bias above 5% of
  the effect) was below its threshold; some designs below it also
  performed well. The warning does not detect a failure of the copula
  assumption itself: in simulated designs that violate it, the
  copula-only estimators also failed above the threshold (see
  [`cf_test()`](https://brassbe1982.github.io/PanelAI/reference/cf_test.md)).
- [`exog_test()`](https://brassbe1982.github.io/PanelAI/reference/exog_test.md)
  returns both the Wald and the likelihood-ratio versions of the
  exogeneity test (components `wald` and `lr`). The likelihood-ratio
  test is computed wherever the likelihood is the full likelihood; where
  it treats the estimated control as data it is labelled “LR (naive)”
  and shown for comparison. The argument `default` (`"wald"`, the
  default, or `"lr"`) chooses the reported test, the first row of the
  table.
- [`panel_cfcop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_sim.md)
  draws the control from the distribution of the within residual,
  tabulated by simulation and continued beyond the table by an
  exponential tail (a power tail for t5 and lognormal innovations);
  simulated outcomes are always finite.

### Notes

- The likelihoods of Models B, C and D are written in C++ (Rcpp), with
  optional OpenMP threads. The number of threads is set by
  `options(PanelAI.threads = )` or the argument `threads` (for
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md),
  `control$threads`). When neither is set,
  [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md),
  [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  and
  [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  use two threads; under `R CMD check` they use one thread unless told
  otherwise, and never more than two. The estimates do not depend on the
  number of threads.
- The fitting functions report what they did to the data and to the
  model (rows dropped, starting values, runs of the optimiser, a
  likelihood with more than one maximum) in messages, warnings and
  components of the fit. The help pages
  [`?panel_mcopula`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md),
  [`?panel_dyncop`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  and
  [`?panel_cfcop`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  describe these rules.
- The record of the development versions (0.0.0.9000 to 0.0.0.9011) is
  kept by the maintainer, in the file `NEWS-dev.md`. It is not part of
  the CRAN package.
