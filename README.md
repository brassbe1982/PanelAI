# PanelAI

Generalized panel econometrics in R: classical benchmarks, multivariate copula panel regression with
mixed margins and random effects, dynamic copula panels, and copula-based endogenous panel regression.

**Status:** version 0.2.0, the first release prepared for CRAN. Implemented: the panel data infrastructure (`panel_data()`,
`panel_transform()`), Model A, the classical panel benchmarks, Model B, the multivariate copula
panel regression (`panel_mcopula()`, with the simulator `panel_mcopula_sim()`), Model C, the dynamic
copula panel (`panel_dyncop()`, with `panel_dyncop_sim()`), and Model D, the copula-based endogenous
panel regression (`panel_cfcop()`, with `panel_cfcop_sim()`). The sections below describe Models A
and B; Models C and D are described in their help pages (`?panel_dyncop`, `?panel_cfcop`).

## Model A: classical benchmarks

Design: one engine, `panel_lm(formula, data, id, time, model = , vcov = , ...)`, fits every model
in the model registry (`panel_models()` lists them, with the variance types each accepts; unknown
model options are an error). The `panel_*` wrappers fix `model`:

| Function | `model` | Estimator |
|---|---|---|
| `panel_pooled()` | `"pooling"` | pooled OLS |
| `panel_fe()` | `"within"` | within, one-way (`effect = "individual"`) or two-way (`effect = "twoways"`) |
| `panel_between()` | `"between"` | between (unweighted entity means) |
| `panel_fd()` | `"fd"` | first difference (row-wise; intercept unless the formula has `- 1`) |
| `panel_re()` | `"random"` | random effects GLS, Swamy-Arora components (Baltagi-Chang form if unbalanced) |
| `panel_mundlak()` | `"mundlak"` | Mundlak correlated random effects (`theta = "swar"` or `"pooled"`; `time_effects`) |
| `panel_mg()` | `"mg"` | mean group |
| `panel_ccemg()` | `"ccemg"` | common correlated effects mean group |

Tests: `panel_hausman(fe, re)` (contrast form) and
`panel_hausman(formula, data, id, time, method = "regression", vcov = , aux_intercept = )`
(Mundlak regression form; `aux_intercept = "constant"` reproduces `plm::phtest(method = "aux")` in
unbalanced panels); `panel_cd()` (Pesaran CD test, from a fitted model or from a formula).

Every fit is an S3 object of class `panelai_fit` (second class `panelai_<model>`) with `print`,
`summary`, `coef`, `vcov`, `nobs`, `residuals`, `fitted` and `predict` methods.
`vcov = "conventional"` (default) reproduces `plm`; `"cluster"` and `"cluster_ss"` give
entity-clustered variances without and with the Stata small-sample factor, and
`vcov(fit, type = )` or `summary(fit, type = )` switch after fitting. Use a clustered variance for
pooled OLS, first differences, and whenever serial correlation or heteroskedasticity is possible.
In unbalanced panels the conventional between variance is not valid; use `vcov = "cluster"`.

```r
library(PanelAI)
fe <- panel_fe(y ~ x1 + x2, data, id = "firm", time = "year")
re <- panel_re(y ~ x1 + x2, data, id = "firm", time = "year")
panel_hausman(fe, re)
panel_hausman(y ~ x1 + x2, data, id = "firm", time = "year",
              method = "regression", vcov = "cluster")
summary(panel_mundlak(y ~ x1 + x2, data, id = "firm", time = "year"), type = "cluster")
```

All estimators reproduce `plm` 2.6.7 to 1e-8 on the test panels of the specification
(`tests/testthat/test-modelA-plm.R`). Later models plug into the same registry
(`PLUGIN_CONTRACT.md`).

Author and maintainer: Ibrahim Niankara. Funding: BRASS Digital Lab, LLC (Burkina Faso).

## Install (development)

```r
# install.packages("remotes")
remotes::install_github("brassbe1982/PanelAI")   # once the repository is published
```

## Citation

The framework builds on Niankara et al. (2025), GCET 2025, IEEE,
[doi:10.1109/GCET68529.2025.11450624](https://doi.org/10.1109/GCET68529.2025.11450624).
See `citation("PanelAI")`.

## Model B: multivariate copula panel regression

`panel_mcopula(formula, data, id, time, margins, copula, ...)` fits two or three panel outcomes of
mixed type (Gaussian, probit, ordered probit, Poisson, negative binomial, Tobit) with Mundlak
correlated random effects that are jointly normal across outcomes and a copula for the outcomes of
one period (a D-vine on the latent scale with a pivot outcome for three outcomes). For two outcomes
this two-layer structure is that of Gunawan, Carter, Fiebig and Kohn (2017); PanelAI estimates it
by IFM (two-step, Godambe variance) or full maximum likelihood (multistart, regular-maximum rule,
sandwich variance), with the likelihood and its analytic gradient in C++. Estimands: `ape()`,
`joint_prob()`, `joint_pe()`, `dependence()`.

```r
d <- panel_mcopula_sim(N = 300, T = 3, margins = c("gaussian", "probit"), copula = "clayton")
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "probit"), copula = "clayton", method = "ml")
summary(fit)
dependence(fit)
joint_prob(fit, list(y1 = ev_gt(1), y2 = ev_eq(1)))
```
