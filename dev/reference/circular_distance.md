# Circular distance between timepoints

The shortest way around the clock from `y` to `x`. Positive values mean
that `x` is later than `y`, negative values that it is earlier. For
example, 1 and 23 are two hours apart on a 24h clock, not 22.

## Usage

``` r
circular_distance(x, y, period = 24, absolute = FALSE)
```

## Arguments

- x, y:

  Numeric vectors of the same length, or one of them a single value.

- period:

  The period, default 24.

- absolute:

  Logical, whether to return the distance without direction.

## Value

A numeric vector with values between `-period / 2` and `period / 2`.
`NA` in, `NA` out.

## How it works

`(x - y) %% period` is the number of hours one has to walk clockwise
from `y` to `x`, so always a value from 0 to 24. If this is more than
half of the clock it is shorter to walk in the other direction. Then the
period is subtracted, which gives the shorter way with a negative sign.
For `x = 23` and `y = 1` these are 22h clockwise, or `22 - 24 = -2`h.

Values may lie outside of 0 to `period`, for example when a time course
covers several days. Two values exactly half a period apart are equally
far in both directions, and the distance is then reported as positive.

## Examples

``` r
# x is 2h later than y
circular_distance(x = 1, y = 23)
#> [1] 2

# x is 5h earlier than y
circular_distance(x = 15, y = 20)
#> [1] -5

# Many values against one reference, without direction
circular_distance(x = c(22, 1, 5, 13), y = 23, absolute = TRUE)
#> [1]  1  2  6 10
```
