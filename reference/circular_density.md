# Circular density estimation

Kernel density for periodic values such as acrophases. An ordinary
density does not know that 23.9 and 0.1 are neighbours and therefore
drops at both ends of the day even if most of the data are there.

## Usage

``` r
circular_density(x, from = 0, to = 24, weights = NULL, density_args = list())
```

## Arguments

- x:

  Numeric vector.

- from, to:

  Start and end of the period, default 0 and 24. The period is
  `to - from`. Use for example -12 and 12 to have midnight in the
  middle.

- weights:

  Optional non-negative weights parallel to `x`, for example amplitudes.

- density_args:

  A list with further arguments for
  [`stats::density()`](https://rdrr.io/r/stats/density.html), for
  example `list(bw = 1)`. The default bandwidth is 0.5. Automatic
  bandwidths such as `list(bw = "SJ")` are calculated on the original
  data before copying. They assume one main peak and tend to oversmooth
  data with a morning and an evening peak.

## Value

A data.frame with the columns `time` and `density`.

## How it works

A density puts a small bell curve on every value and adds them up. Close
to midnight a part of the bell reaches over the edge of the day and
would be lost. Therefore:

1.  The data are copied twice, once shifted by one period to the front
    and once to the rear. A value of 23.9 then also exists at -0.1,
    right next to a value of 0.1.

2.  [`stats::density()`](https://rdrr.io/r/stats/density.html) is run on
    all three copies.

3.  Only the original period is returned. What the bells lose on one
    side comes back from the copy on the other.

4.  As only a third of the copied data is in this range, the result is
    multiplied by three. The area under the curve over one period is
    then 1, as for any density.

## Options

The bandwidth `bw` is the width of the bells in hours, and has the
largest influence on the result. A small one shows every detail but also
noise, a large one is smooth but may merge two groups into one. Set it
with `density_args = list(bw = 1)`. Other useful options are `adjust` to
multiply the bandwidth, `n` for the number of points, and `kernel` for
the shape of the bells.

## See also

[`circular_peaks`](https://atpoint.github.io/circtools/reference/circular_peaks.md)
to find the maxima of the density.

## Examples

``` r
set.seed(1)
acrophases <- rnorm(500, mean = 0, sd = 2) %% 24

# The ordinary density drops at midnight, the circular one does not
plot(circular_density(acrophases), type = "l")
lines(density(acrophases, bw = 0.5, from = 0, to = 24), lty = 2)


# Weighted by amplitude
amplitudes <- runif(500)
d <- circular_density(acrophases, weights = amplitudes, density_args = list(bw = 1))
head(d)
#>         time   density
#> 1 0.00000000 0.1832381
#> 2 0.04696673 0.1833991
#> 3 0.09393346 0.1834762
#> 4 0.14090020 0.1834697
#> 5 0.18786693 0.1833594
#> 6 0.23483366 0.1831465

# The bandwidth decides on the level of detail
plot(circular_density(acrophases, density_args = list(bw = 0.2)), type = "l")
lines(circular_density(acrophases, density_args = list(bw = 2)), lty = 2)


# Midnight in the center
plot(circular_density(acrophases, from = -12, to = 12), type = "l")

```
