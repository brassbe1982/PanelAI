# Package index

## Panel data

Declare, check and transform a panel.

- [`panel_data()`](https://brassbe1982.github.io/PanelAI/reference/panel_data.md)
  [`print(`*`<panel_data>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panel_data.md)
  : Declare a panel data set
- [`is_panel_data()`](https://brassbe1982.github.io/PanelAI/reference/is_panel_data.md)
  : Is an object a panel data set?
- [`panel_transform()`](https://brassbe1982.github.io/PanelAI/reference/panel_transform.md)
  : Panel transformations

## Model A: classical benchmarks

Pooled, within, between, first-difference, random-effects, Mundlak and
mean group estimators, with specification tests.

- [`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_pooled()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_fe()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_fd()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_between()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_re()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_mundlak()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_mg()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  [`panel_ccemg()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
  : Classical linear panel estimators (Model A)
- [`panel_models()`](https://brassbe1982.github.io/PanelAI/reference/panel_models.md)
  : Registered panel models
- [`panel_hausman()`](https://brassbe1982.github.io/PanelAI/reference/panel_hausman.md)
  : Hausman test: contrast and regression (Mundlak) forms
- [`panel_cd()`](https://brassbe1982.github.io/PanelAI/reference/panel_cd.md)
  : Pesaran CD test for cross-sectional dependence

## Model B: multivariate copula panel regression

Two or three outcomes of mixed type with correlated random effects and a
period copula.

- [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
  : Multivariate copula panel regression (Model B)
- [`ape()`](https://brassbe1982.github.io/PanelAI/reference/ape.md) :
  Average partial effects (Model B)
- [`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
  [`joint_pe()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
  : Joint probabilities and joint partial effects (Model B)
- [`ev_eq()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md)
  [`ev_le()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md)
  [`ev_gt()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md)
  [`ev_between()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md)
  [`ev_any()`](https://brassbe1982.github.io/PanelAI/reference/mcop_events.md)
  : Events for joint probabilities
- [`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  [`print(`*`<panelai_dependence>`*`)`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)
  : Dependence measures (Model B)
- [`profile_nu()`](https://brassbe1982.github.io/PanelAI/reference/profile_nu.md)
  : Profile likelihood of the t-copula degrees of freedom (Model B)
- [`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md)
  : Quadrature check (Models B and C)

## Model C: dynamic copula panels

State dependence, heterogeneity and serial dependence.

- [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
  : Dynamic copula panel: state dependence versus heterogeneity (Model
  C)
- [`asd()`](https://brassbe1982.github.io/PanelAI/reference/asd.md) :
  Average state dependence (Model C)
- [`persistence()`](https://brassbe1982.github.io/PanelAI/reference/persistence.md)
  [`print(`*`<dyncop_persistence>`*`)`](https://brassbe1982.github.io/PanelAI/reference/persistence.md)
  : Persistence decomposition (Model C)
- [`transition()`](https://brassbe1982.github.io/PanelAI/reference/transition.md)
  : Transition probabilities (Model C)

## Model D: copula-based endogenous panel regression

One endogenous regressor, handled by a copula control function.

- [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)
  : Copula control function in a correlated-random-effects copula panel
  (Model D)
- [`first_stage()`](https://brassbe1982.github.io/PanelAI/reference/first_stage.md)
  : First stage of a Model D fit
- [`exog_test()`](https://brassbe1982.github.io/PanelAI/reference/exog_test.md)
  : Exogeneity test T0 (Model D)
- [`cf_test()`](https://brassbe1982.github.io/PanelAI/reference/cf_test.md)
  : Over-identification tests T1 and T2 (Model D)
- [`cf_diagnostics()`](https://brassbe1982.github.io/PanelAI/reference/cf_diagnostics.md)
  : Non-normality diagnostic of the within residual (Model D)
- [`cf_ape()`](https://brassbe1982.github.io/PanelAI/reference/cf_ape.md)
  : Average partial effects of a Model D fit

## Simulators

Draw panels with known parameter values.

- [`panel_mcopula_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_sim.md)
  : Simulate panel data from Model B
- [`panel_mcopula_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula_truth.md)
  : True parameter values of the Model B simulator
- [`panel_dyncop_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop_truth.md)
  [`panel_dyncop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop_truth.md)
  : True parameter values and simulation of Model C panels
- [`panel_cfcop_sim()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_sim.md)
  : Simulate panel data from Model D
- [`panel_cfcop_truth()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop_truth.md)
  : True values of the Model D simulator

## Methods for fitted models

- [`print(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`summary(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`print(`*`<summary.panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`coef(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`vcov(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`nobs(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`residuals(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`fitted(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  [`predict(`*`<panelai_fit>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_fit.md)
  : Methods for fitted panel models
- [`print(`*`<panelai_mcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md)
  [`coef(`*`<panelai_mcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md)
  [`vcov(`*`<panelai_mcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md)
  [`logLik(`*`<panelai_mcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md)
  [`summary(`*`<panelai_mcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md)
  [`print(`*`<summary.panelai_mcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md)
  [`predict(`*`<panelai_mcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_mcopula-methods.md)
  : Methods for Model B fits
- [`print(`*`<panelai_dyncopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_dyncopula-methods.md)
  [`coef(`*`<panelai_dyncopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_dyncopula-methods.md)
  [`vcov(`*`<panelai_dyncopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_dyncopula-methods.md)
  [`logLik(`*`<panelai_dyncopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_dyncopula-methods.md)
  [`summary(`*`<panelai_dyncopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_dyncopula-methods.md)
  [`print(`*`<summary.panelai_dyncopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_dyncopula-methods.md)
  [`predict(`*`<panelai_dyncopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_dyncopula-methods.md)
  : Methods for Model C fits
- [`print(`*`<panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  [`coef(`*`<panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  [`vcov(`*`<panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  [`logLik(`*`<panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  [`summary(`*`<panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  [`print(`*`<summary.panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  [`confint(`*`<panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  [`predict(`*`<panelai_cfcopula>`*`)`](https://brassbe1982.github.io/PanelAI/reference/panelai_cfcopula-methods.md)
  : Methods for Model D fits

## Package

- [`PanelAI`](https://brassbe1982.github.io/PanelAI/reference/PanelAI-package.md)
  [`PanelAI-package`](https://brassbe1982.github.io/PanelAI/reference/PanelAI-package.md)
  : PanelAI: generalized panel econometrics
