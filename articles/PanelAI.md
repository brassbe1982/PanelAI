# Getting started with PanelAI

PanelAI fits four families of panel data models with one interface: a
formula, a data frame, and the names of the entity and time variables.

``` r

library(PanelAI)
```

## Declare a panel

[`panel_data()`](https://brassbe1982.github.io/PanelAI/reference/panel_data.md)
sorts the rows, checks that each entity and period occurs once, and
records the panel structure. You can also skip this step and pass `id`
and `time` to each function.

``` r

set.seed(1)
firms <- expand.grid(year = 2019:2024, firm = 1:100)
effect <- rnorm(100)[firms$firm]
firms$x <- 0.5 * effect + rnorm(nrow(firms))
firms$y <- 1 + 0.5 * firms$x + effect + rnorm(nrow(firms))

p <- panel_data(firms, id = "firm", time = "year")
p
#> <panel_data> id = firm, time = year
#>   N = 100 entities, T = 6 periods, n = 600 rows (balanced)
#>   year firm          x          y
#> 1 2019    1 -0.9335936 -0.8008188
#> 2 2020    1 -0.2711110  2.2095627
#> 3 2021    1 -1.2241486 -0.3285268
#> 4 2022    1 -0.1551981  0.2819299
#> 5 2023    1 -0.9678115 -1.2338165
#> 6 2024    1  1.4540604 -0.2435538
```

The true effect of `x` is 0.5, and `x` is correlated with the firm
effect.

## Fit and compare

Pooled least squares ignores the firm effect. The within estimator
removes it.

``` r

coef(panel_pooled(y ~ x, p))
#> (Intercept)           x 
#>   1.1200060   0.8222456
fe <- panel_fe(y ~ x, p, vcov = "cluster")
summary(fe)
#> Within (fixed effects) 
#> Call: panel_fe(formula = y ~ x, data = p, vcov = "cluster")
#> N = 100, n = 600, balanced; residual df = 499
#> Variance: cluster-robust by entity (c = 1)
#> Variance components: idios = 1.109
#> 
#>   Estimate Std. Error t value Pr(>|t|)    
#> x  0.55793    0.04301   12.97   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Choose a model

| Your problem | Function | Guide |
|----|----|----|
| One continuous outcome, standard estimators | [`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md) and its wrappers | [Classical panel models](https://brassbe1982.github.io/PanelAI/articles/classical-panel-models.md) |
| Two or three related outcomes, possibly of different types | [`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md) | [Joint outcomes](https://brassbe1982.github.io/PanelAI/articles/copula-panel-regression.md) |
| An outcome that depends on its own past | [`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md) | [Dynamic panels](https://brassbe1982.github.io/PanelAI/articles/dynamic-copula-panels.md) |
| A continuous regressor that is endogenous | [`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md) | [Endogenous regressors](https://brassbe1982.github.io/PanelAI/articles/endogenous-regressors.md) |

Models B, C and D come with simulators that draw panels with known
parameter values. The guides use them, so every chunk can be run as is
and compared with the truth.

The course [Generalized Panel Econometrics with
R](https://brassbe1982.github.io/panelai-course/) teaches these methods
week by week.
