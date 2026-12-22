# PanelAI

Generalized panel econometrics in R: classical benchmarks, multivariate copula
panel regression with mixed margins and random effects, dynamic copula panels,
and copula-based endogenous panel regression.

One interface serves four families of models: a formula, a data frame, and the
names of the entity and time variables.

| Model | Question it answers | Main function | Guide |
|---|---|---|---|
| **A** Classical benchmarks | What do the standard panel estimators say? | `panel_lm()` | [Classical panel models](articles/classical-panel-models.html) |
| **B** Multivariate copula panel regression | How do two or three outcomes of mixed type move together? | `panel_mcopula()` | [Joint outcomes](articles/copula-panel-regression.html) |
| **C** Dynamic copula panels | Is persistence state dependence, heterogeneity or serial dependence? | `panel_dyncop()` | [Dynamic panels](articles/dynamic-copula-panels.html) |
| **D** Copula-based endogenous regression | What is the effect of an endogenous regressor? | `panel_cfcop()` | [Endogenous regressors](articles/endogenous-regressors.html) |

Start with [Getting started](articles/PanelAI.html), and see the
[changelog](news/index.html) for what version 0.2.0 contains.

## Installation

```r
# install.packages("remotes")
remotes::install_github("brassbe1982/PanelAI")
```

The package has compiled code, so installing from GitHub needs a C++ toolchain
(on Windows, Rtools).

## First steps

```r
library(PanelAI)

# Model A: fixed effects, random effects and the Hausman test
fe <- panel_fe(y ~ x1 + x2, data, id = "firm", time = "year")
re <- panel_re(y ~ x1 + x2, data, id = "firm", time = "year")
panel_hausman(fe, re)

# Model B: a continuous and a binary outcome, estimated jointly
d <- panel_mcopula_sim(N = 300, T = 3, margins = c("gaussian", "probit"),
                       copula = "clayton")
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "probit"), copula = "clayton")
summary(fit)
dependence(fit)
joint_prob(fit, list(y1 = ev_gt(1), y2 = ev_eq(1)))
```

## What comes with every fit

- `print()`, `summary()`, `coef()`, `vcov()` and `predict()` for every model;
  `logLik()`, and so `AIC()` and `BIC()`, for Models B, C and D.
- Quantities on the scale of the question: average partial effects, joint
  probabilities, dependence measures, transition probabilities and a
  decomposition of persistence.
- Entity-clustered, sandwich or two-step variances, according to the model.
- Simulators with known parameter values for Models B, C and D.

## Learn more

The course [Generalized Panel Econometrics with R](https://brassbe1982.github.io/panelai-course/)
teaches these methods with PanelAI.

## Citation

The framework builds on Niankara et al. (2025), GCET 2025, IEEE,
[doi:10.1109/GCET68529.2025.11450624](https://doi.org/10.1109/GCET68529.2025.11450624).
See `citation("PanelAI")`.

Author and maintainer: Ibrahim Niankara. Funding: BRASS Digital Lab, LLC (Burkina Faso).
