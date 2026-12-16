# Convert radians to time

Functions such as [`atan2()`](https://rdrr.io/r/base/Trig.html) return
the acrophase as an angle. This converts it to hours, or whatever unit
the period has.

## Usage

``` r
rad2period(x, period = 24)
```

## Arguments

- x:

  Numeric vector of angles in radians. Negative angles and angles beyond
  one full circle are allowed.

- period:

  The period, default 24.

## Value

Numeric vector with values from 0 (included) to `period` (excluded).

## Examples

``` r
# Half a circle is 12h
rad2period(pi)
#> [1] 12

# atan2() returns negative angles for the second half of the day
angle <- atan2(-1, 0)
angle
#> [1] -1.570796
rad2period(angle)
#> [1] 18
```
