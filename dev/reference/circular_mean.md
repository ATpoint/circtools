# Circular mean

The mean of periodic values such as acrophases. The ordinary mean of 23
and 1 is 12, which is the opposite side of the clock. The circular mean
is 0.

## Usage

``` r
circular_mean(x, period = 24, weights = NULL, na.rm = FALSE)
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

A single number from 0 to `period`.

## How it works

Every value is turned into an arrow of length one that points from the
center of the clock to this time. The end of the arrow has the
coordinates sine and cosine of the angle. These coordinates are
averaged, which is safe because they do not jump at midnight, and gives
an average arrow. Its direction, calculated with
[`atan2()`](https://rdrr.io/r/base/Trig.html), is the circular mean. Its
length tells how well the values agree, see
[`circular_variance`](https://atpoint.github.io/circtools/reference/circular_variance.md).
With weights some arrows count more than others.

If the arrows cancel each other out, for example with 0 and 12, then
there is no mean direction and `NA` is returned.

## See also

[`circular_variance`](https://atpoint.github.io/circtools/reference/circular_variance.md)
for the spread around the mean.

## Examples

``` r
acrophases <- c(22, 23, 1, 3)
mean(acrophases)
#> [1] 12.25
circular_mean(acrophases)
#> [1] 0.2254421

# Genes with large amplitudes count more
circular_mean(acrophases, weights = c(0.2, 0.2, 1, 2))
#> [1] 1.932102
```
