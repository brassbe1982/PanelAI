# Registered panel models

Lists the models that
[`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md)
can fit. Model A (classical benchmarks) is registered when the package
is loaded; later models add entries to the same registry.

## Usage

``` r
panel_models()
```

## Value

A data frame with columns `model` (the value to pass as
`panel_lm(model = )`), `label`, `family` (the model family it belongs
to, e.g. `"A"`), `inference` (`"t"` or `"z"`), `vcov` (accepted variance
types, comma separated; the first is the default) and `multivariate`
(whether a [`cbind()`](https://rdrr.io/r/base/cbind.html) response is
accepted).

## Examples

``` r
panel_models()
#>        model                                                   label family
#> 1    between                                                 Between      A
#> 2      ccemg                                          CCE mean group      A
#> 3   cfcopula Copula control function in a CRE copula panel (Model D)      D
#> 4  dyncopula                          Dynamic copula panel (Model C)      C
#> 5         fd                                        First difference      A
#> 6    mcopula          Multivariate copula panel regression (Model B)      B
#> 7         mg                                              Mean group      A
#> 8    mundlak                       Mundlak correlated random effects      A
#> 9    pooling                                              Pooled OLS      A
#> 10    random                            Random effects (Swamy-Arora)      A
#> 11    within                                  Within (fixed effects)      A
#>    inference                                vcov multivariate
#> 1          t   conventional, cluster, cluster_ss        FALSE
#> 2          z                                  mg        FALSE
#> 3          z default, analytic, bootstrap, naive         TRUE
#> 4          z                   sandwich, hessian        FALSE
#> 5          t   conventional, cluster, cluster_ss        FALSE
#> 6          z                   sandwich, hessian         TRUE
#> 7          z                                  mg        FALSE
#> 8          z   conventional, cluster, cluster_ss        FALSE
#> 9          t   conventional, cluster, cluster_ss        FALSE
#> 10         z   conventional, cluster, cluster_ss        FALSE
#> 11         t   conventional, cluster, cluster_ss        FALSE
```
