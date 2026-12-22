# Events for joint probabilities

Constructors of the events of
[`joint_prob()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md)
and
[`joint_pe()`](https://brassbe1982.github.io/PanelAI/reference/joint_prob.md):
`ev_eq(v)` (`y = v`, discrete outcomes and the censoring point 0 of a
Tobit outcome), `ev_le(c)` (`y <= c`), `ev_gt(c)` (`y > c`),
`ev_between(lo, hi)` (`lo < y <= hi`) and `ev_any()` (no restriction).
Values of ordered outcomes are given in their original coding.

## Usage

``` r
ev_eq(v)

ev_le(c)

ev_gt(c)

ev_between(lo, hi)

ev_any()
```

## Arguments

- v, c, lo, hi:

  Numeric values.

## Value

An object of class `mcop_event`.

## Examples

``` r
list(y1 = ev_eq(1), y2 = ev_gt(0))
#> $y1
#> y = 1 
#> 
#> $y2
#> y > 0 
#> 
```
