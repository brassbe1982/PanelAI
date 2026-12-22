# Average partial effects (Model B)

Average partial effect of a regressor on the marginal mean of one
outcome of a
[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
fit: the sample average over rows of the derivative of `mbar(w'gamma)`
in the regressor, where `mbar` is the conditional mean integrated over
the random effect (closed forms: Gaussian `eta`; probit `pnorm(eta/s)`;
ordered probit category probabilities; counts `exp(eta + sd_b^2/2)`;
Tobit `E[y]` and `P(y > 0)`), with `s^2 = sigma^2 + sd_b^2`. For a
regressor that enters only its own column this is `beta * mbar'(eta)`;
for a regressor that also enters interactions or transformed columns
(`x1:x2`, `I(x1^2)`, `log(x1)`) every such column is differentiated
numerically, by central differences with a relative step for each row
(at most `1e-4 |x|`, so that [`log()`](https://rdrr.io/r/base/Log.html),
[`sqrt()`](https://rdrr.io/r/base/MathFun.html) and `1/x` of a positive
regressor stay in their domain; a one-sided difference where a central
one cannot). The derivative holds the Mundlak means fixed.

## Usage

``` r
ape(
  fit,
  outcome,
  variable,
  population = FALSE,
  newdata = NULL,
  type = c("auto", "continuous", "discrete"),
  lag_value = NULL,
  hold = NULL
)
```

## Arguments

- fit:

  A `panelai_mcopula` fit, or a Model C fit
  ([`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)),
  for which the call is `ape(fit, variable, population)`: the average
  partial effect over the modelled rows with the observed lag.

- outcome:

  Outcome name or position.

- variable:

  Name of a regressor of that outcome's equation: a column (as in
  `coef(fit)` without the outcome prefix; for a factor, a level column
  such as `f3b`) or a numeric variable that enters columns of the
  equation (e.g. `x1` when the formula has `log(x1)`).

- population:

  Logical; see Details.

- newdata:

  Optional data frame of rows to average over (must contain the entity
  column when the equation has Mundlak means); rows with a missing
  regressor are dropped.

- type:

  `"auto"` (difference for 0/1 regressors and factor levels, derivative
  otherwise), `"continuous"` or `"discrete"` (difference of the values 1
  and 0). Model C fits refuse `newdata` and any `type` other than
  `"auto"`.

- lag_value:

  Model C only: the APE with the lagged outcome set to this value in
  every modelled row, instead of the observed lag.

- hold:

  Model D only: `"none"` (structural APE, default) or `"control"`
  (conditional on the control; see
  [`cf_ape()`](https://brassbe1982.github.io/PanelAI/reference/cf_ape.md)).

## Value

A data frame with columns `outcome`, `variable`, `quantity`, `estimate`,
`std.error`, with attribute `type`.

## Details

Discrete effects: for a 0/1 regressor (`type = "auto"` detects the
values 0 and 1 in the data) the effect is the difference of `mbar` at
the two values; for a level column of a factor (e.g. `f3b`) it is the
contrast of that level against the base level, with every other level
column of the factor at 0 in both counterfactuals. In both cases every
design column that depends on the variable (interactions,
transformations) is recomputed from the counterfactual value, and the
other columns, including the Mundlak means, keep their observed values.
A column that is itself an interaction or a transformation is not a
variable and is refused; so are variables whose columns cannot be
recomputed from the data (e.g.
[`poly()`](https://rdrr.io/r/stats/poly.html) in a per-equation
formula).

Identification status: the model value of an average partial effect is a
parametric estimate of a quantity that is identified without the margin
family, normality or the copula family, under strict exogeneity and the
restriction that the heterogeneity depends on the regressors only
through their entity means.

Standard errors: delta method with the variance of the fit, regressors
fixed, with a numerical gradient whose steps are taken on the internal
scaled parameters (so the standard errors do not depend on the units of
the regressors); `population = TRUE` adds the sampling variation of the
regressors and of `Ti` through the influence function, for the ratio
estimand `E[sum_t g_it]/E[Ti]`. Standard errors are `NA` when those of
the fit are.

## See also

[`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md),
[`dependence()`](https://brassbe1982.github.io/PanelAI/reference/dependence.md)

## Examples

``` r
d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "probit"),
                       seed = 2)
fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "probit"),
                     n_starts = c(margin = 1, dep = 1))
ape(fit, "y2", "x1")
#>   outcome variable quantity estimate  std.error
#> 1      y2       x1 P(y = 1) 0.131848 0.04319215
ape(fit, "y2", "x2")
#>   outcome variable quantity   estimate  std.error
#> 1      y2       x2 P(y = 1) 0.01978198 0.07589534
```
