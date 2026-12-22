# Dynamic panels and persistence (Model C)

People who were employed last year tend to be employed this year. There
are three possible reasons:

- **state dependence**: being employed changes the chance of employment
  later;
- **heterogeneity**: some people are always more likely to be employed;
- **serial dependence**: shocks last for more than one period.

[`panel_dyncop()`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
models all three: a lagged outcome, a correlated random effect, and a
copula that links the shocks of consecutive periods.

``` r

library(PanelAI)
d <- panel_dyncop_sim(N = 300, T = 3, margin = "probit", seed = 1)
head(d)
#>   id time y          x
#> 1  1    1 1  0.4607172
#> 2  1    2 0 -0.6085996
#> 3  1    3 0 -1.6481207
#> 4  2    1 0 -0.8151651
#> 5  2    2 1  1.3929595
#> 6  2    3 1  0.2601086
```

## Fit

``` r

fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                    n_starts = 1)
summary(fit)
#> Dynamic copula panel (Model C) 
#> Call: panel_dyncop(formula = y ~ x, data = d, id = "id", time = "time", 
#>     margin = "probit", n_starts = 1)
#> Outcome: y (probit); lag function: y
#> Serial copula: gaussian; initial conditions: wooldridge
#> split: total (rule: auto -> total: 0 of 300 entities have four or more waves (threshold: at least 200 and 10%))
#> Entities by modelled periods M_i: 2: 300; n4 = 0
#> Source of identification of the split: total residual persistence r1; the split between heterogeneity and serial dependence is not reported (use dependence(fit, implied_split = TRUE))
#> N = 300, modelled rows = 600; log-likelihood: -270.70453; regular maximum: yes
#> Variance: sandwich clustered by entity
#> AIC = 555.40905, BIC = 581.33553 (7 free parameters; BIC with N entities)
#> Quadrature: nq = 11; delta_loglik with 2 nq + 1 nodes = 0
#> 
#> Link scale:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.08305    0.11478  -0.724 0.469336    
#> x            0.23775    0.07207   3.299 0.000970 ***
#> lag.y        0.56062    0.27508   2.038 0.041545 *  
#> ic.y         0.24726    0.24305   1.017 0.309005    
#> mean.x       0.37445    0.11532   3.247 0.001166 ** 
#> init.x       0.13066    0.08003   1.633 0.102551    
#> cop:z_r1     0.87650    0.23717   3.696 0.000219 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Natural scale (delta-method standard errors):
#>    Estimate Std. Error
#> r1   0.7047     0.1194
#> Note: tau and tail dependence describe the latent serial copula, not the observed outcomes.
```

The example uses one starting point to run quickly. Keep the default for
research. The first wave enters through the initial conditions of
Wooldridge (2005), the default; `initial = "heckman"` is available for
other margins.

## Three waves or four?

With three waves, heterogeneity and serial dependence cannot be told
apart in this model. Only their total is identified. The function then
reports that total (`split = "total"`), and it separates the two
(`split = "full"`) only when enough entities have four or more waves.
The section “Identification and split” of
[`?panel_dyncop`](https://brassbe1982.github.io/PanelAI/reference/panel_dyncop.md)
gives the rule.

## State dependence

[`asd()`](https://brassbe1982.github.io/PanelAI/reference/asd.md)
returns the average state dependence: for a binary outcome, the average
change in the probability when the previous outcome moves from 0 to 1.

``` r

asd(fit)
#>   quantity from to estimate  std.error
#> 1 P(y = 1)    0  1 0.182292 0.09023478
```

## Where does persistence come from?

[`persistence()`](https://brassbe1982.github.io/PanelAI/reference/persistence.md)
divides the observed persistence between state dependence and the rest.
[`transition()`](https://brassbe1982.github.io/PanelAI/reference/transition.md)
compares the structural transition probabilities with the observed ones,
which also contain heterogeneity and serial dependence.

``` r

persistence(fit, se = FALSE)
#> Observed persistence at wave 3 (300 entities): OP = 0.6686
#> Shapley decomposition (SD, R):
#>  component  share std.error fraction
#>         SD 0.1794        NA   0.2684
#>          R 0.4892        NA   0.7316
#> R = heterogeneity and serial dependence merged (split = 'total').
transition(fit)
#>   from to structural  observed
#> 1    0  0  0.4926551 0.7922109
#> 2    0  1  0.5073449 0.2077891
#> 3    1  0  0.3103631 0.1235738
#> 4    1  1  0.6896369 0.8764262
```
