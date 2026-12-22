# Panel transformations

Within (entity-demeaned), between (entity means), first-difference,
time-demeaned and two-way demeaned versions of numeric columns. The
two-way transformation is exact for balanced panels; for unbalanced
panels it is computed by alternating projections to tolerance `tol`.

## Usage

``` r
panel_transform(
  x,
  vars,
  type = c("within", "between", "fd", "time_demean", "twoway"),
  tol = 1e-10
)
```

## Arguments

- x:

  A `panel_data` object.

- vars:

  Character vector of numeric columns to transform.

- type:

  One of `"within"`, `"between"`, `"fd"`, `"time_demean"`, `"twoway"`.

- tol:

  Convergence tolerance for the unbalanced two-way case.

## Value

A numeric matrix with one row per row of `x` and one column per element
of `vars`. For `"fd"` the first period of each entity is `NA`.

## Examples

``` r
d <- data.frame(id = rep(1:2, each = 3), t = rep(1:3, 2), y = c(1, 2, 4, 3, 3, 6))
p <- panel_data(d, "id", "t")
panel_transform(p, "y", "within")
#>               y
#> [1,] -1.3333333
#> [2,] -0.3333333
#> [3,]  1.6666667
#> [4,] -1.0000000
#> [5,] -1.0000000
#> [6,]  2.0000000
panel_transform(p, "y", "fd")
#>       y
#> [1,] NA
#> [2,]  1
#> [3,]  2
#> [4,] NA
#> [5,]  0
#> [6,]  3
```
