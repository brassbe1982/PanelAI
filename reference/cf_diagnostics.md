# Non-normality diagnostic of the within residual (Model D)

For each group of entities with the same number of periods `T_i` and
over all rows, `kappa = 1 - cor(xdd, nu - nubar)^2` (the share of the
variance of the demeaned control that the within residual does not
explain linearly; 0 under normality) and the variance inflation
`VIF = 1/kappa` of the copula-only estimator relative to least squares
without endogeneity; the skewness and excess kurtosis of the within
residual, with the values for the innovation that they imply if the
innovations are iid (`skew_raw`, `T >= 3`; `exkurt_raw`); the share of
tied values of `x`; and a p-value of `H0: e normal` from a parametric
bootstrap of `kappa` (`R` replications: normal innovations with the
observed `T_i` pattern, within transform, the first-stage regression
rerun, ranks by group). `1 - kappa` is a Shapiro-Francia-type statistic
(scores `qnorm(rank/(n + 1))`, not expected normal order statistics);
for `T = 2` the Shapiro-Francia test on one row per entity is given for
reference.

## Usage

``` r
cf_diagnostics(fit, R = 999L, seed = 1L, min_neff = NULL)
```

## Arguments

- fit:

  A `panelai_cfcopula` fit.

- R:

  Bootstrap replications of the p-value.

- seed:

  Seed of the bootstrap.

- min_neff:

  Threshold of the weak-identification warning on `n_eff`; `NULL`
  (default): 100, or 200 with a probit or ordered-probit outcome.

## Value

An object of class `cf_diagnostics`: `table` (one row per group; columns
`group`, `rows`, `kappa`, `VIF`, `n_eff`, `skew`, `exkurt`, `skew_raw`,
`exkurt_raw`, `p.value`), `tie_share`, `shapiro_francia_T2`, `R`,
`boot`, `min_neff`, `weak` (logical: the weak-identification warning
fires) and `warnings`.

## Details

Weak identification. The column `n_eff = rows x kappa = rows / VIF` is
the effective number of rows: the number of rows of a regression without
endogeneity that would carry the information on the coefficient of `x`
that the copula correction leaves. The warning "the copula correction is
weakly identified" is given when `n_eff` of the last row of the table is
below `min_neff`: by default 100, and 200 when an outcome is binary or
ordered (probit, ordered probit). The thresholds were calibrated in a
simulation study of Model D (balanced panels, `N = 500` to 8000, `T = 2`
to 5, six innovation laws, Gaussian, probit, Poisson and Tobit
outcomes). In every design of that study in which the copula assumption
holds and the copula-only estimators E1 and E4 failed (coverage below
the Monte Carlo window, a significant bias larger than 5% of the effect,
standard errors off by more than the Monte Carlo window, or no
identification under normal innovations) the median `n_eff` was below
the threshold and the warning fired in at least 71% of the samples; in
every design in which the copula assumption holds and the median `n_eff`
was above the threshold they performed as designed by that definition
and the warning fired in at most 19% of the samples. The rule is
conservative: some designs below the threshold also performed well. A
rule on the variance inflation alone (`VIF > 10`) fired in nearly every
simulated sample. A second warning is given when `p > 0.05` (normality
of the within residual not rejected). Both are printed by
[`summary()`](https://rdrr.io/r/base/summary.html) of E1 and E4 fits.
The rule does not see a failure of the copula assumption itself (a link
to the raw innovation, an omitted shifter of `x`): use
[`cf_test()`](https://brassbe1982.github.io/PanelAI/reference/cf_test.md)
for that.

## See also

[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)

## Examples

``` r
d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian",
                     e_dist = "exponential", seed = 2)
fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                   instruments = "q", margins = "gaussian",
                   vcov = "naive", n_starts = c(margin = 1),
                   control = list(diag_R = 0))
cf_diagnostics(fit, R = 19)
#> Non-normality diagnostic of the within residual
#>  group rows  kappa  VIF n_eff  skew exkurt skew_raw exkurt_raw p.value
#>  T = 3  180 0.0121 82.6  2.18 0.691  0.664     1.69       1.33     0.1
#> p.value: parametric bootstrap of kappa under normal innovations (R = 19).
#> skew_raw, exkurt_raw: implied by iid innovations.
#> n_eff = rows x kappa; weak-identification warning below 100.
#> Share of tied values of x: 0
#> Warning: the copula correction is weakly identified: effective rows n_eff = rows x kappa = 2, below 100 (kappa = 0.0121, variance inflation 83 relative to OLS without endogeneity)
#> Warning: normality of the within residual is not rejected (bootstrap p = 0.100); the copula-only estimator is not identified under normality
```
