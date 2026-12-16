# Circular variance

Measures how spread out periodic values are, from 0 (all values
identical) to 1 (no common direction).

## Usage

``` r
circular_variance(x, period = 24, weights = NULL, na.rm = FALSE)
```

## Arguments

- x:

  Numeric vector.

- period:

  The period, default 24.

- weights:

  Optional non-negative weights parallel to `x`, for example amplitudes.

- na.rm:

  Logical, whether to remove missing values.

## Value

A single number between 0 and 1.

## Details

It is one minus the mean resultant length, so one minus the length of
the average arrow when every value is drawn as an arrow of length one on
the clock. A value close to 1 does not prove that the data are uniform:
two equally large groups at opposite times, such as a morning and an
evening group, also cancel each other out.

## Examples

``` r
# The same spread around midnight and around noon
circular_variance(c(22, 23, 1, 2))
#> [1] 0.08402438
circular_variance(c(10, 11, 13, 14))
#> [1] 0.08402438

# The ordinary variance is fooled by midnight
var(c(22, 23, 1, 2))
#> [1] 147.3333
var(c(10, 11, 13, 14))
#> [1] 3.333333
```
