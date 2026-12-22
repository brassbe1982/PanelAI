# Joint outcomes of mixed type (Model B)

[`panel_mcopula()`](https://brassbe1982.github.io/PanelAI/reference/panel_mcopula.md)
fits two or three panel outcomes together. Each can be Gaussian, probit,
ordered probit, Poisson, negative binomial or Tobit. The outcomes are
linked in two layers:

- **across periods**, by entity random effects that are correlated
  between outcomes;
- **within a period**, by a copula.

``` r

library(PanelAI)
d <- panel_mcopula_sim(N = 200, T = 3, margins = c("gaussian", "probit"),
                       copula = "clayton", seed = 1)
head(d)
#>   id time       y1 y2          x1 x2
#> 1  1    1 3.092983  1  0.04132549  0
#> 2  1    2 2.577054  1  0.61726626  1
#> 3  1    3 2.440342  1 -0.60859957  0
#> 4  2    1 2.796099  1  1.55442883  0
#> 5  2    2 2.863368  1  1.73350685  1
#> 6  2    3 3.416519  1  1.39295948  1
```

Here `y1` is continuous and `y2` is binary.

## Fit

The default method, `"ifm"`, estimates each margin first and the
dependence second. `method = "ml"` maximises the full likelihood and
takes longer.

``` r

fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                     margins = c("gaussian", "probit"), copula = "clayton",
                     n_starts = c(margin = 1, dep = 2))
summary(fit)
#> Multivariate copula panel regression (Model B) 
#> Call: panel_mcopula(formula = cbind(y1, y2) ~ x1 + x2, data = d, id = "id", 
#>     time = "time", margins = c("gaussian", "probit"), copula = "clayton", 
#>     n_starts = c(margin = 1, dep = 2))
#> Outcomes: y1 (gaussian), y2 (probit)
#> Copula: clayton
#> Random effects: correlated; CRE: mundlak
#> Method: IFM (two-step); N = 200, n = 600, balanced, T = 3
#> Log-likelihood: -1230.8288; regular maximum: yes
#> Variance: Godambe (IFM sandwich, stacked entity scores)
#> AIC = 2491.6577, BIC = 2541.1324 (15 free parameters; BIC with N entities)
#> Diagnostics of the reported run: code 0 (optim), max|score|/N = 3.1e-08, Newton decrement = 6.1e-13, min eigenvalue (scaled -H) = 0.73, max link SE = 0.2
#> Runs: 2, regular: 2; runs reaching the best value (within 1e-4): 2
#> Quadrature: nq = 7 (adaptive); delta_loglik = -0.012 (threshold 0.02; largest entity change 0.00741); delta_pivot = NA; fallbacks = 0
#> 
#> Link scale:
#>                 Estimate Std. Error z value Pr(>|z|)    
#> y1:(Intercept)   0.93828    0.13449   6.977 3.02e-12 ***
#> y1:x1            0.87214    0.05768  15.119  < 2e-16 ***
#> y1:x2           -0.38895    0.11737  -3.314 0.000920 ***
#> y1:mean.x1       0.60694    0.11110   5.463 4.68e-08 ***
#> y1:mean.x2       0.30994    0.26539   1.168 0.242856    
#> y1:log_sigma     0.06098    0.03214   1.897 0.057788 .  
#> y1:log_sd_b     -0.17640    0.08612  -2.048 0.040526 *  
#> y2:(Intercept)  -0.27192    0.20672  -1.315 0.188379    
#> y2:x1            0.62423    0.09954   6.271 3.58e-10 ***
#> y2:x2           -0.33526    0.18967  -1.768 0.077132 .  
#> y2:mean.x1       0.73119    0.20071   3.643 0.000269 ***
#> y2:mean.x2      -0.63191    0.39650  -1.594 0.110993    
#> y2:log_sd_b      0.09166    0.14796   0.620 0.535574    
#> re:z_12          0.59289    0.12980   4.568 4.93e-06 ***
#> cop12:log_theta  0.58335    0.20834   2.800 0.005111 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Natural scale (delta-method standard errors):
#>                Estimate Std. Error
#> y1:(Intercept)   0.9383    0.13449
#> y1:x1            0.8721    0.05768
#> y1:x2           -0.3890    0.11737
#> y1:mean.x1       0.6069    0.11110
#> y1:mean.x2       0.3099    0.26539
#> y1:sigma         1.0629    0.03416
#> y1:sd_b          0.8383    0.07219
#> y2:(Intercept)  -0.2719    0.20672
#> y2:x1            0.6242    0.09954
#> y2:x2           -0.3353    0.18967
#> y2:mean.x1       0.7312    0.20071
#> y2:mean.x2      -0.6319    0.39650
#> y2:sd_b          1.0960    0.16216
#> re:r_12          0.5320    0.09307
#> cop12:theta      1.7920    0.37336
#> Note: tau and tail dependence describe the latent copula; they are not the Kendall's tau of the observed outcomes.
```

The example uses few starting points to run quickly. Keep the defaults
for research. The `mean.` rows are the entity means of the regressors
(the Mundlak terms).

The simulator’s true values, for comparison:

``` r

truth <- panel_mcopula_truth(c("gaussian", "probit"), copula = "clayton")
round(cbind(truth = truth$natural, estimate = coef(fit, scale = "natural")), 2)
#>                truth estimate
#> y1:(Intercept)   1.0     0.94
#> y1:x1            0.8     0.87
#> y1:x2           -0.5    -0.39
#> y1:mean.x1       0.5     0.61
#> y1:mean.x2       0.3     0.31
#> y1:sigma         1.0     1.06
#> y1:sd_b          0.8     0.84
#> y2:(Intercept)  -0.3    -0.27
#> y2:x1            0.6     0.62
#> y2:x2           -0.4    -0.34
#> y2:mean.x1       0.4     0.73
#> y2:mean.x2      -0.2    -0.63
#> y2:sd_b          0.9     1.10
#> re:r_12          0.5     0.53
#> cop12:theta      1.5     1.79
```

## How strongly do the outcomes move together?

``` r

dependence(fit)
#>           measure  pair   estimate  std.error   conf.low conf.high
#> 1            sd_b    y1 0.83827885 0.07219299 0.69678318 0.9924175
#> 2            sd_b    y2 1.09599372 0.16215865 0.77816861 1.4646987
#> 3         re_corr y1-y2 0.53197188 0.09307019 0.32611996 0.6896575
#> 4             tau y1-y2 0.47257888 0.05192902 0.37079988 0.5740879
#> 5        lambda_L y1-y2 0.67923164 0.05473623 0.55885658 0.7732749
#> 6        lambda_U y1-y2 0.00000000 0.00000000 0.00000000 0.0000000
#> 7         rho_eps y1-y2 0.65660005 0.05325275 0.54696436 0.7529568
#> 8           rho_W y1-y2 0.59084593 0.04440271 0.50381822 0.6778737
#> 9           rho_A y1-y2 0.24335705 0.05743853 0.13077959 0.3559345
#> 10    rho_A/rho_W y1-y2 0.41187902 0.08181650 0.25152162 0.5722364
#> 11 cov_persistent y1-y2 0.09867389 0.02577796 0.04815002 0.1491978
#> 12     cov_period y1-y2 0.13256595 0.01788643 0.09750918 0.1676227
#> 13      cov_total y1-y2 0.23123984 0.02508739 0.18206947 0.2804102
#>                         ci.method
#> 1  transformed U delta, one-sided
#> 2  transformed U delta, one-sided
#> 3                     transformed
#> 4  transformed U delta, one-sided
#> 5  transformed U delta, one-sided
#> 6                        constant
#> 7  transformed U delta, one-sided
#> 8                           delta
#> 9                           delta
#> 10                          delta
#> 11                          delta
#> 12                          delta
#> 13                          delta
```

`re_corr` is the correlation of the random effects. `tau`, `lambda_L`
and `lambda_U` describe the period copula: Kendall’s tau, and dependence
in the lower and upper tails. They refer to the latent copula, not to
the Kendall’s tau of the observed outcomes.

## Effects and joint probabilities

``` r

ape(fit, outcome = "y2", variable = "x1")
#>   outcome variable quantity  estimate  std.error
#> 1      y2       x1 P(y = 1) 0.1260269 0.01768752
joint_prob(fit, list(y1 = ev_gt(1), y2 = ev_eq(1)))
#>    estimate std.error
#> 1 0.2732855  0.017883
joint_prob(fit, list(y1 = ev_gt(1)), given = list(y2 = ev_eq(1)), se = FALSE)
#>    estimate std.error
#> 1 0.6941166        NA
```

The last two lines give the average probability that `y1` exceeds 1 and
`y2` equals 1, and the average probability that `y1` exceeds 1 given
that `y2` equals 1.
[`joint_pe()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
gives the partial effect of a regressor on such a probability.

## Choosing the copula

`copula` can be `"independence"`, `"gaussian"`, `"t"`, `"clayton"`,
`"gumbel"` or `"frank"`, and Clayton and Gumbel copulas can be rotated.
Fits of the same data can be compared with
[`AIC()`](https://rdrr.io/r/stats/AIC.html).
[`quad_check()`](https://brassbe1982.github.io/PanelAI/reference/quad_check.md)
checks that the numerical integration is accurate enough.
