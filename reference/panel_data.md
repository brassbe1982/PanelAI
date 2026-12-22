# Declare a panel data set

Sorts a data frame by entity and period, checks that each (entity,
period) pair occurs once, and records the panel structure. All PanelAI
estimators take a `panel_data` object (or build one from `id` and
`time`).

## Usage

``` r
panel_data(data, id, time)

# S3 method for class 'panel_data'
print(x, ...)
```

## Arguments

- data:

  A data frame.

- id:

  Name of the entity identifier column.

- time:

  Name of the period column (numeric, integer or sortable). Periods are
  ordered by [`order()`](https://rdrr.io/r/base/order.html): a character
  column is sorted lexically (`"10"` before `"2"`) and a factor by its
  levels. A warning is given when a character or factor period column
  holds numbers whose numeric order differs from that order; convert it
  with [`as.numeric()`](https://rdrr.io/r/base/numeric.html).

- x:

  A `panel_data` object.

- ...:

  Ignored.

## Value

A data frame of class `panel_data` sorted by `id` then `time`, with
attribute `"panel"`: a list with `id`, `time`, `N` (entities), `T`
(distinct periods), `n` (rows), `Ti` (periods per entity) and
`balanced`.

## Examples

``` r
d <- data.frame(firm = rep(1:3, each = 2), year = rep(2019:2020, 3), y = 1:6)
p <- panel_data(d, id = "firm", time = "year")
p
#> <panel_data> id = firm, time = year
#>   N = 3 entities, T = 2 periods, n = 6 rows (balanced)
#>   firm year y
#> 1    1 2019 1
#> 2    1 2020 2
#> 3    2 2019 3
#> 4    2 2020 4
#> 5    3 2019 5
#> 6    3 2020 6
```
