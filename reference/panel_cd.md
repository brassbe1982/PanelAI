# Pesaran CD test for cross-sectional dependence

`CD = sum_pairs sqrt(T_ij) rho_ij / sqrt(P)`, where `rho_ij` is the
correlation of the residuals of entities `i` and `j` over their common
periods (each series centred over those periods), `T_ij` the number of
common periods and `P` the number of pairs used. Pairs with fewer than
two common periods, or with an undefined correlation, are omitted with a
warning. The statistic is compared with the standard normal, two-sided.

## Usage

``` r
panel_cd(x, ...)

# S3 method for class 'panelai_fit'
panel_cd(x, ...)

# S3 method for class 'formula'
panel_cd(x, data, id = NULL, time = NULL, ...)
```

## Arguments

- x:

  A `panelai_fit` (its residuals are used; for first differences the
  indices are those of the differenced rows; between fits are not
  allowed), or a formula. With a formula the residuals are those of the
  entity-by-entity least squares regressions, as in
  [`plm::pcdtest()`](https://rdrr.io/pkg/plm/man/pcdtest.html); if some
  entity has `Ti < k + 1` (`k` coefficients) the within residuals are
  used instead, with a warning.

- ...:

  Not used.

- data, id, time:

  Data and panel identifiers, as in
  [`panel_lm()`](https://brassbe1982.github.io/PanelAI/reference/panel_lm.md).

## Value

An object of class `htest` with `statistic` (`z`), `p.value`, `method`,
`data.name`, `alternative`, and `pairs` (number of pairs used) and
`pairs_omitted`.

## References

Pesaran, M. H. (2015). Testing weak cross-sectional dependence in large
panels. Econometric Reviews, 34, 1089-1117.
[doi:10.1080/07474938.2014.956623](https://doi.org/10.1080/07474938.2014.956623)

## Examples

``` r
set.seed(3)
d <- expand.grid(t = 1:15, id = 1:10)
f <- rnorm(15)[d$t]
d$x <- rnorm(nrow(d))
d$y <- 1 + d$x + f + rnorm(nrow(d))
panel_cd(y ~ x, d, id = "id", time = "t")
#> 
#>  Pesaran CD test for cross-sectional dependence
#> 
#> data:  y ~ x
#> z = 8.6442, p-value < 2.2e-16
#> alternative hypothesis: cross-sectional dependence
#> 
panel_cd(panel_fe(y ~ x, d, id = "id", time = "t"))
#> 
#>  Pesaran CD test for cross-sectional dependence
#> 
#> data:  y ~ x
#> z = 8.2585, p-value < 2.2e-16
#> alternative hypothesis: cross-sectional dependence
#> 
```
