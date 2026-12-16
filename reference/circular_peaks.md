# Find peaks of a periodic curve

Finds the local maxima of a curve that covers one period, such as the
output of
[`circular_density`](https://atpoint.github.io/circtools/reference/circular_density.md),
including a peak that sits exactly at midnight. Optionally it adds a
window around every peak, for example to define morning and evening
genes based on the data rather than by hand.

## Usage

``` r
circular_peaks(time, value, n = Inf, width = NULL, period = 24)
```

## Arguments

- time:

  Numeric vector with the timepoints of the curve, covering one period.

- value:

  Numeric vector with the values of the curve.

- n:

  The number of peaks to return, highest first. Default is all peaks.

- width:

  Optional width of a window centered on each peak.

- period:

  The period, default 24.

## Value

A data.frame with one row per peak, sorted from high to low, and the
columns `time` and `value`. With `width` also `start` and `end`, to be
used with
[`circular_intersect`](https://atpoint.github.io/circtools/reference/circular_intersect.md)
or
[`circular_rect`](https://atpoint.github.io/circtools/reference/circular_rect.md).

## How it works

A point is a peak if it is higher than the point before and not lower
than the point after it. The curve is treated as a ring: the point
before the first one is the last one, so a peak at midnight is found
like any other. There is no test whether a peak is meaningful. Every
small bump counts, so make sure that the curve is smooth enough, or use
`n` to only get the highest peaks.

## Examples

``` r
set.seed(1)
acrophases <- c(rnorm(500, 0, 1.5), rnorm(300, 13, 1.5)) %% 24
d <- circular_density(acrophases, density_args = list(bw = 1))

# The two main peaks with a 6h window around each
peaks <- circular_peaks(d$time, d$density, n = 2, width = 6)
peaks
#>       time      value     start      end
#> 1  0.00000 0.13965581 21.000000  3.00000
#> 2 12.82192 0.07722952  9.821918 15.82192

# A small bandwidth gives many small peaks
d2 <- circular_density(acrophases, density_args = list(bw = 0.1))
nrow(circular_peaks(d2$time, d2$density))
#> [1] 36

# Number of acrophases in the highest peak
sum(circular_intersect(acrophases, c(peaks$start[1], peaks$end[1])))
#> [1] 474
```
