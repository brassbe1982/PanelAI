# Classical linear panel estimators (Model A)

`panel_lm()` is the single engine behind the Model A estimators; the
wrappers `panel_pooled()`, `panel_fe()`, `panel_fd()`,
`panel_between()`, `panel_re()`, `panel_mundlak()`, `panel_mg()` and
`panel_ccemg()` call it with a fixed `model`. All return an object of
class `panelai_fit` with methods for `print`, `summary`, `coef`, `vcov`,
`nobs`, `residuals`, `fitted` and `predict`.

## Usage

``` r
panel_lm(
  formula,
  data,
  id = NULL,
  time = NULL,
  model = "pooling",
  vcov = NULL,
  ...
)

panel_pooled(formula, data, id = NULL, time = NULL, vcov = "conventional")

panel_fe(
  formula,
  data,
  id = NULL,
  time = NULL,
  effect = c("individual", "twoways"),
  vcov = "conventional"
)

panel_fd(formula, data, id = NULL, time = NULL, vcov = "conventional")

panel_between(formula, data, id = NULL, time = NULL, vcov = "conventional")

panel_re(formula, data, id = NULL, time = NULL, vcov = "conventional")

panel_mundlak(
  formula,
  data,
  id = NULL,
  time = NULL,
  theta = c("swar", "pooled"),
  time_effects = FALSE,
  vcov = "conventional"
)

panel_mg(formula, data, id = NULL, time = NULL)

panel_ccemg(formula, data, id = NULL, time = NULL)
```

## Arguments

- formula:

  A two-sided formula. An intercept is required for `"random"`,
  `"between"` and `"mundlak"`.

- data:

  A data frame or a
  [`panel_data()`](https://brassbe1982.github.io/PanelAI/reference/panel_data.md)
  object.

- id, time:

  Names of the entity and period columns. Optional when `data` is a
  `panel_data` object.

- model:

  One of the models listed by
  [`panel_models()`](https://brassbe1982.github.io/PanelAI/reference/panel_models.md).

- vcov:

  Variance type: `"conventional"`, `"cluster"` or `"cluster_ss"` for the
  least squares models. In `panel_lm()` the default `NULL` selects the
  first type the model declares (`"conventional"` for Model A, `"mg"`
  for the mean group models);
  [`panel_models()`](https://brassbe1982.github.io/PanelAI/reference/panel_models.md)
  lists the accepted types.

- ...:

  Model options passed to the fitter: `effect` for `"within"`; `theta`
  and `time_effects` for `"mundlak"`. Unknown options are an error.

- effect:

  `"individual"` (one-way) or `"twoways"` (entity and period effects).

- theta:

  `"swar"` (Swamy-Arora quasi-demeaning) or `"pooled"` (`theta_i = 0`).

- time_effects:

  Logical. If `TRUE`, period indicators and their entity means are
  added; the slopes then equal the two-way within estimates.

## Value

An object of class `c("panelai_fit", "panelai_<model>")`: a list with
`coefficients`, `vcov`, `vcov_type`, `residuals` (of the transformed
regression, in sorted estimation-sample order), `fitted.values`,
`df.residual`, `nobs` (`n`), `N`, `Ti`, `balanced`, `model`, `call`,
`formula`, and where relevant `sigma2`, `theta` (scalar if balanced, one
value per row otherwise), `ercomp`, `fixef`, `indcoef` and `aliased`.

## Models

- `"pooling"`: least squares of `y` on `(1, x)` over all rows.

- `"within"`: least squares on entity-demeaned data
  (`effect = "individual"`) or on two-way demeaned data
  (`effect = "twoways"`; exact in balanced panels, alternating
  projections otherwise). Time-invariant regressors are dropped with a
  message. Residual degrees of freedom are `n - N - p` and
  `n - (N + T - c) - p`, with `c` the number of connected components of
  the entity-period graph.

- `"between"`: unweighted least squares on the `N` entity means.

- `"fd"`: least squares on differences of consecutive observed rows of
  an entity (gaps in time are ignored), with an intercept unless the
  formula has `- 1`. With gaps the intercept is not a per-period drift.

- `"random"`: feasible GLS with Swamy-Arora variance components in the
  form of Baltagi and Chang (1994) for unbalanced panels;
  `theta_i = 1 - sqrt(s2e / (Ti * s2a + s2e))`.

- `"mundlak"`: the random effects regression augmented with the entity
  means of the time-varying regressors (correlated random effects). Its
  slopes on the time-varying regressors equal the within estimates, in
  balanced and unbalanced panels.

- `"mg"`, `"ccemg"`: mean group and common correlated effects mean group
  estimators (entity regressions, averaged; variance from the dispersion
  of the entity estimates).

## Data rules

Rows are sorted by `id` then `time`, so results do not depend on the
input row order. The estimation sample is the set of rows with no
missing value in the response or a regressor; `N`, `Ti`, entity means
and cross-sectional averages are computed on that sample. All model
variables must be columns of `data`; `.` and
[`offset()`](https://rdrr.io/r/stats/offset.html) are not supported. The
pattern of observed periods may depend on the regressors and on the
entity effect, not on the idiosyncratic error.

A regressor is time-invariant when its within (entity-demeaned)
variation is below `sqrt(.Machine$double.eps)` times its total variation
(maximum absolute deviation from its mean). The rule does not depend on
the units or the level of the regressor. Time-invariant regressors are
dropped from within and first-difference fits and kept, but left out of
the entity means, in random effects and Mundlak fits.

A model registered with `multivariate = TRUE` accepts a
[`cbind()`](https://rdrr.io/r/base/cbind.html) response (none of the
Model A models does). Its estimation sample is listwise: a row is used
only if all outcomes and all regressors are observed.

## Variance

`vcov = "conventional"` (default) reproduces `plm`. `vcov = "cluster"`
is the cluster-robust (entity clusters) estimator
`(W'W)^-1 (sum_i W_i' e_i e_i' W_i) (W'W)^-1` of the transformed
regression; `vcov = "cluster_ss"` multiplies it by
`G/(G-1) * (n_W-1)/(n_W-k_W)`. Use a cluster-robust variance for pooled
OLS, for first differences, and whenever serial correlation or
heteroskedasticity is possible. The conventional first-difference
variance is valid only if the idiosyncratic error is a random walk. The
conventional between variance is valid in a balanced panel under
homoskedastic error components, but not in an unbalanced panel, where
the error variance of entity `i` depends on `Ti`; use `vcov = "cluster"`
(HC0) or `"cluster_ss"` (HC1) there. Mean group estimators have no
cluster option.

Inference uses the t distribution with `df.residual` for pooling,
within, between and first-difference fits, and the standard normal for
random effects, Mundlak and mean group fits.

## References

Baltagi, B. H. and Chang, Y.-J. (1994). Incomplete panels. Journal of
Econometrics, 62, 67-89.
[doi:10.1016/0304-4076(94)90017-5](https://doi.org/10.1016/0304-4076%2894%2990017-5)

Mundlak, Y. (1978). On the pooling of time series and cross section
data. Econometrica, 46, 69-85.
[doi:10.2307/1913646](https://doi.org/10.2307/1913646)

Pesaran, M. H. (2006). Estimation and inference in large heterogeneous
panels with a multifactor error structure. Econometrica, 74, 967-1012.
[doi:10.1111/j.1468-0262.2006.00692.x](https://doi.org/10.1111/j.1468-0262.2006.00692.x)

## See also

[`panel_hausman()`](https://brassbe1982.github.io/PanelAI/reference/panel_hausman.md),
[`panel_cd()`](https://brassbe1982.github.io/PanelAI/reference/panel_cd.md),
[`panel_models()`](https://brassbe1982.github.io/PanelAI/reference/panel_models.md).

## Examples

``` r
set.seed(1)
d <- expand.grid(t = 1:6, id = 1:20)
a <- rnorm(20)[d$id]
d$x <- 0.5 * a + rnorm(nrow(d))
d$y <- 1 + 0.5 * d$x + a + rnorm(nrow(d))
fe <- panel_fe(y ~ x, d, id = "id", time = "t")
re <- panel_re(y ~ x, d, id = "id", time = "t", vcov = "cluster")
summary(re)
#> Random effects (Swamy-Arora) 
#> Call: panel_re(formula = y ~ x, data = d, id = "id", time = "t", vcov = "cluster")
#> N = 20, n = 120, balanced; residual df = 118
#> Variance: cluster-robust by entity (c = 1)
#> Variance components: idios = 1.1526, id = 0.1861
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   1.1227     0.2277   4.931 8.20e-07 ***
#> x             0.8070     0.1820   4.434 9.25e-06 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
coef(panel_mundlak(y ~ x, d, id = "id", time = "t"))
#> (Intercept)           x      x.mean 
#>   0.9572384   0.3861790   1.6285741 
panel_lm(y ~ x, d, id = "id", time = "t", model = "fd")
#> First difference 
#> Call: panel_lm(formula = y ~ x, data = d, id = "id", time = "t", model = "fd")
#> N = 20, n = 120, balanced, T = 6
#> Variance components: idios = 2.581
#> 
#> Coefficients:
#> (Intercept)           x 
#>     0.02794     0.34879 
```
