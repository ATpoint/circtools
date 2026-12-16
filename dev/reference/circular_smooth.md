# Smooth curves through periodic data

Fits a curve through time course data that closes at the end of the
period, so that the value at 24h continues smoothly at 0h. The methods
range from fully flexible to the strict shape of the cosinor model.

## Usage

``` r
circular_smooth(
  time,
  value,
  method = c("gam", "loess", "cosinor"),
  period = 24,
  weights = NULL,
  span = 0.75,
  k = NULL,
  bs = "cc",
  n = 200,
  level = 0.95,
  se = TRUE,
  ...
)
```

## Arguments

- time:

  Numeric vector with timepoints. Several days are folded into one
  period.

- value:

  Numeric vector with the measured values.

- method:

  One of `"gam"`, `"loess"` or `"cosinor"`.

- period:

  The period, default 24.

- weights:

  Optional non-negative weights parallel to `time`.

- span:

  For loess: the fraction of one period of data used for each local fit,
  larger than 0 and at most 1. Larger is smoother.

- k:

  For GAM: the number of basis functions per period, so the maximum
  flexibility. The default is the number of different timepoints, at
  most 10.

- bs:

  For GAM: the type of spline, see
  [`mgcv::smooth.terms`](https://rdrr.io/pkg/mgcv/man/smooth.terms.html).

- n:

  Number of points at which the curve is returned.

- level:

  Level of the confidence interval.

- se:

  Logical, whether to calculate the confidence interval. For loess with
  many thousand values this takes most of the time, so use `se = FALSE`
  if it is not necessary.

- ...:

  Further arguments for
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html),
  [`stats::loess()`](https://rdrr.io/r/stats/loess.html) or
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html), for example
  `family = "symmetric"` for a loess that is robust against outliers.

## Value

A data.frame with the columns `time`, `value` (the curve), and `lower`
and `upper` (the pointwise confidence interval, `NA` with `se = FALSE`).

## How it works

An ordinary smoother has no data before the first and after the last
timepoint, so it is free to go anywhere at the edges, and both ends do
not meet. There are two solutions:

- Copy the data once to the front and once to the rear, fit the curve
  through all three copies, and keep only the one in the middle. The
  edges of the day are then in the middle of the data. Used for loess,
  and for GAM with non-cyclic splines.

- Use a function that is periodic by itself. Used for GAM with cyclic
  splines, and for the cosinor.

## Methods

- `"gam"`:

  A generalized additive model from
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html). The curve is
  composed of `k` simple pieces, and the model itself finds out how
  wiggly it has to be. By default it uses a cyclic spline (`bs = "cc"`)
  for which value and slope at 0 and at 24h are the same by definition.
  The function tells `mgcv` to close the circle at 0 and at the period,
  as it would otherwise do so at the first and last sampled timepoint.
  For any other spline, such as `"cs"` or `"tp"`, the data are copied as
  described above, and the ends meet approximately. A good default.

- `"loess"`:

  Local regression from
  [`stats::loess()`](https://rdrr.io/r/stats/loess.html). For each point
  of the curve a small parabola is fitted to the data close by, where
  `span` defines what is close. The data are copied as described above.
  A good choice for many data points, and if outliers are a problem.
  With few timepoints it needs a large `span`, otherwise there are too
  few data for the local fit and
  [`loess()`](https://rdrr.io/r/stats/loess.html) gives warnings.

- `"cosinor"`:

  The cosinor model, so a symmetric cosine wave with one peak. Use
  [`cosinor_curve`](https://atpoint.github.io/circtools/reference/cosinor_curve.md)
  if you have the coefficients already.

## Options

|  |  |  |
|----|----|----|
| **Method** | **Option** | **Effect** |
| gam | `k` | Upper limit for the flexibility. Smaller forces a simpler curve. |
| gam | `bs` | Type of spline. |
| gam | `gamma = 1.4` | Smoother curve, default is 1. |
| loess | `span` | Larger is smoother. |
| loess | `degree = 1` | Local lines rather than parabolas, flatter peaks. |
| loess | `family = "symmetric"` | Robust against outliers. May need a larger `span`. |
| all | `level`, `se` | Confidence interval. |

`gamma`, `degree` and `family` are examples for arguments of
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) and
[`stats::loess()`](https://rdrr.io/r/stats/loess.html). Any of their
arguments can be used via `...`.

The curves are for visualization. To test for rhythmicity use
[`run_cosinor`](https://atpoint.github.io/circtools/reference/run_cosinor.md).

## See also

[`geom_circular_smooth`](https://atpoint.github.io/circtools/reference/geom_circular_smooth.md)
to add the curve directly to a ggplot.

## Examples

``` r
set.seed(1)
time <- rep(c(1, 5, 9, 13, 17, 21), each = 5)
value <- make_data(time, amplitude = 1, acrophase = 23, error_sd = 0.4)$value

fit_gam <- circular_smooth(time, value, method = "gam")
fit_loess <- circular_smooth(time, value, method = "loess", span = 0.8)
fit_cosinor <- circular_smooth(time, value, method = "cosinor")

plot(time, value, xlim = c(0, 24), pch = 20)
lines(fit_gam$time, fit_gam$value)
lines(fit_loess$time, fit_loess$value, lty = 2)
lines(fit_cosinor$time, fit_cosinor$value, lty = 3)


# Options: span changes how smooth loess is
time <- rep(seq(0, 22, by = 2), each = 4)
value <- 3 * exp(-circular_distance(time, 23)^2 / 8) + rnorm(48, sd = 0.3)
wiggly <- circular_smooth(time, value, method = "loess", span = 0.4)
smooth <- circular_smooth(time, value, method = "loess", span = 1)
plot(time, value, xlim = c(0, 24), pch = 20)
lines(wiggly$time, wiggly$value)
lines(smooth$time, smooth$value, lty = 2)


# Options: loess that ignores an outlier
value[20] <- 10
robust <- circular_smooth(time, value, method = "loess", span = 0.5, family = "symmetric")

# Options: k limits the flexibility of the GAM
simple <- circular_smooth(time, value, method = "gam", k = 4)
```
