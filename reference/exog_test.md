# Exogeneity test T0 (Model D)

Tests `H0`: every endogeneity link is the independence copula
(`rho_k = 0` for the Gaussian link), with `K` degrees of freedom. Under
`H0` the estimated control does not affect the asymptotic null
distribution of the test when the model has no `mean.nu` column (as in a
balanced two-wave panel) or has one Gaussian outcome with the Gaussian
link; the naive variance, which treats the control as data, is then
valid. The Wald statistic uses the naive variance in these cases, and
otherwise the analytic two-step variance. The naive Wald statistic is
printed in every case, labelled. The likelihood-ratio test (refit with
the links at independence) is computed whenever the likelihood is the
full likelihood (one outcome, or `method = "ml"`) and `lr = TRUE`: as
the row "LR" when the naive variance is valid, and otherwise as the row
"LR (naive)", which treats the estimated control as data like the naive
Wald test and is printed for comparison. With two outcomes and
`method = "ifm"` there is no likelihood-ratio test.

## Usage

``` r
exog_test(fit, lr = TRUE, default = c("wald", "lr"))
```

## Arguments

- fit:

  A `panelai_cfcopula` fit of E1, E3 or E4.

- lr:

  Logical: compute the likelihood-ratio test when it applies.

- default:

  The reported version of T0, the first row of the table: `"wald"`
  (default) or `"lr"` (see Reported test).

## Value

An object of class `cf_test`: `table` (columns `test`, `statistic`,
`df`, `p.value`, `variance`; the reported test first), `title`, `notes`,
`reported` (the name of the reported row), `default`, `wald` (the row of
the Wald test of the rule, or `NULL`) and `lr` (the row "LR" or "LR
(naive)", or `NULL`).

## Details

Reported test. The first row of the table is the reported test
(`$reported`): with `default = "wald"` (the default) the Wald test of
the variance rule above; with `default = "lr"` the likelihood-ratio test
where it is valid (row "LR"), and the Wald test of the rule otherwise,
with a note. Both versions are returned (`$wald`, `$lr`) whatever the
default. The likelihood-ratio rows cost one refit of the model with the
links at independence; `lr = FALSE` skips them. If the refit of the row
"LR (naive)" fails, the row is left out with a note and the Wald rows
are returned. In a simulation study of Model D (balanced panels,
`N = 500` to 8000, `T = 2` to 5) the LR version was the better sized of
the two for the copula-only estimators with one Gaussian outcome (for
example 0.040 against 0.110 at the 5% level with t5 innovations,
`N = 500`, `T = 3`; 0.055 to 0.080 against 0.160 to 0.215 under normal
innovations), and the two agreed within 0.01 for E3. The default is
`"wald"`.

For Clayton and Gumbel links independence is on the boundary: only the
likelihood-ratio test is given, with the 50:50 chi-bar-square null of
Self and Liang (1987) for one outcome. Consequently a fit with a Clayton
or Gumbel link has no exogeneity test whenever the `mean.nu` column is
present, which is the typical case (`T >= 3`, or unbalanced panels);
`exog_test()` then stops. A link fixed by the user has no test either.

Finite-sample note on the Wald statistics. In a simulation with a probit
outcome, `N = 1000` entities, `T = 3`, exponential first-stage errors
and a true `xi_nu = 0` (so that the naive variance is valid in the
population), both Wald tests rejected a true `H0` a little too often at
the nominal 5%. In 2000 replications the naive test rejected in 7.25%
(Monte Carlo standard error 0.58 points; 3.9 standard errors above 5%).
The test of the rule above, which is the first row of the table and uses
the analytic two-step variance in that design, rejected in 6.8% (0.56;
3.2 standard errors above 5%). Most of the excess is therefore common to
the two tests and is not an effect of the naive variance; its cause was
not established (a single sample size was simulated). The naive test
rejected in 9 more of the 2000 samples and never in fewer. That part,
0.45 points, is consistent with the naive variance treating the
estimated control as data, which is valid only asymptotically; the
simulation does not show more than that. Of the Wald tests use the row
"Wald" (the first row with `default = "wald"`); the row "Wald (naive)"
is printed for comparison only. Where that row is itself the naive test
(the naive variance is valid by the form of the model), its validity is
asymptotic too; that case was not simulated.

## See also

[`cf_test()`](https://brassbe1982.github.io/PanelAI/reference/cf_test.md),
[`panel_cfcop()`](https://brassbe1982.github.io/PanelAI/reference/panel_cfcop.md)

## Examples

``` r
d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0,
                     e_dist = "exponential", seed = 3)
fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                   instruments = "q", margins = "gaussian",
                   vcov = "naive", n_starts = c(margin = 1),
                   control = list(diag_R = 0))
exog_test(fit, lr = FALSE)
#> T0: exogeneity test, H0: independent link(s) (cfx1:z_rho) 
#>  test statistic df p.value                     variance
#>  Wald    0.1371  1  0.7112 naive (valid for this model)
#> Reported test (first row): Wald (default = "wald").
```
