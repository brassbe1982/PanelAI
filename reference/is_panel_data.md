# Is an object a panel data set?

Is an object a panel data set?

## Usage

``` r
is_panel_data(x)
```

## Arguments

- x:

  Any object.

## Value

`TRUE` if `x` inherits from `panel_data`, otherwise `FALSE`.

## Examples

``` r
is_panel_data(data.frame(a = 1))
#> [1] FALSE
```
