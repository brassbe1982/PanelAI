# PanelAI 0.2.0

First release on CRAN. The package fits four families of panel data models
with one interface (a formula, a data frame, and the names of the entity and
time variables).

## Models

* **Model A, classical benchmarks.** `panel_lm()` and its wrappers
  `panel_pooled()`, `panel_fe()`, `panel_between()`, `panel_fd()`,
  `panel_re()`, `panel_mundlak()`, `panel_mg()` and `panel_ccemg()`;
  conventional and entity-clustered variances; the Hausman test in its
  contrast and regression forms (`panel_hausman()`) and the cross-section
  dependence test (`panel_cd()`). The estimates agree with those of the plm
  package in the cases the two packages share.
* **Model B, multivariate copula panel regression.** `panel_mcopula()` fits
  two or three outcomes of mixed type (Gaussian, probit, ordered probit,
  Poisson, negative binomial, Tobit) with correlated random effects and a
  copula for the outcomes of one period, in two steps or by full maximum
  likelihood, with sandwich standard errors.
* **Model C, dynamic copula panel.** `panel_dyncop()` fits one outcome with a
  lagged dependent variable, a random effect and a copula for the serial
  dependence, with the initial conditions of Wooldridge (2005) or of Heckman
  type. It separates state dependence from heterogeneity and serial
  dependence.
* **Model D, copula-based endogenous panel regression.** `panel_cfcop()` fits
  a panel regression with one endogenous regressor through a copula control
  function, with or without instruments, alone or together with a second
  outcome.

## After a fit

* `print()`, `summary()`, `coef()`, `vcov()` and `predict()` for every model;
  `logLik()` (and so `AIC()` and `BIC()`) for Models B, C and D.
* Estimands: `ape()` (average partial effects), `joint_prob()` and
  `joint_pe()` (probabilities of joint events and their partial effects),
  `dependence()` (dependence measures with intervals), `asd()`,
  `persistence()` and `transition()` (Model C), `cf_ape()` (Model D).
* Tests and diagnostics: `exog_test()`, `cf_test()`, `cf_diagnostics()` and
  `first_stage()` (Model D), `quad_check()` (quadrature accuracy) and
  `profile_nu()` (degrees of freedom of a t copula).

## Simulators

* `panel_mcopula_sim()`, `panel_dyncop_sim()` and `panel_cfcop_sim()` draw
  panels with known parameter values; `panel_mcopula_truth()`,
  `panel_dyncop_truth()` and `panel_cfcop_truth()` return these values in the
  layout of the fitted coefficients.

## Model D: diagnostic, exogeneity test, simulator

* `cf_diagnostics()` reports the effective number of rows
  `n_eff = rows x kappa` (the rows divided by the variance inflation `VIF`)
  and warns that the copula correction is weakly identified when `n_eff` is
  below 100, or below 200 with a probit or ordered-probit outcome (argument
  `min_neff`). The thresholds were calibrated by simulation: every simulated
  design in which the copula assumption holds and the copula-only
  estimators failed materially (intervals that under-covered, or a bias
  above 5% of the effect) was below its threshold; some designs below it
  also performed well. The warning does not detect a failure of the copula
  assumption itself: in simulated designs that violate it, the copula-only
  estimators also failed above the threshold (see `cf_test()`).
* `exog_test()` returns both the Wald and the likelihood-ratio versions of
  the exogeneity test (components `wald` and `lr`). The likelihood-ratio
  test is computed wherever the likelihood is the full likelihood; where it
  treats the estimated control as data it is labelled "LR (naive)" and
  shown for comparison. The argument `default` (`"wald"`, the default, or
  `"lr"`) chooses the reported test, the first row of the table.
* `panel_cfcop_sim()` draws the control from the distribution of the
  within residual, tabulated by simulation and continued beyond the table
  by an exponential tail (a power tail for t5 and lognormal innovations);
  simulated outcomes are always finite.

## Notes

* The likelihoods of Models B, C and D are written in C++ (Rcpp), with
  optional OpenMP threads. The number of threads is set by
  `options(PanelAI.threads = )` or the argument `threads` (for
  `panel_mcopula()`, `control$threads`). When neither is set,
  `panel_mcopula()`, `panel_dyncop()` and `panel_cfcop()` use two threads;
  under `R CMD check` they use one thread unless told otherwise, and never
  more than two. The estimates do not depend on the number of threads.
* The fitting functions report what they did to the data and to the model
  (rows dropped, starting values, runs of the optimiser, a likelihood with
  more than one maximum) in messages, warnings and components of the fit.
  The help pages `?panel_mcopula`, `?panel_dyncop` and `?panel_cfcop`
  describe these rules.
* The record of the development versions (0.0.0.9000 to 0.0.0.9011) is kept
  in the source repository, in the top-level file `NEWS-dev.md`. It is not part of
  the CRAN package.
