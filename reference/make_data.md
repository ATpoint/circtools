# Simulate data from a cosinor model

Returns a cosine wave with the given parameters plus normally
distributed noise.

## Usage

``` r
make_data(
  time,
  amplitude = 1,
  acrophase = 1,
  period = 24,
  mesor = 0,
  error_sd = 0.1,
  use_seed = NULL
)
```

## Arguments

- time:

  A numeric vector with timepoints.

- amplitude:

  The amplitude, so half of the difference between peak and trough.

- acrophase:

  The time of the peak.

- period:

  The period, default 24.

- mesor:

  The midline of the curve.

- error_sd:

  The standard deviation of the noise.

- use_seed:

  Optional seed to make the noise of this call reproducible. The random
  numbers of the session are not affected. The default `NULL` gives new
  noise with every call, so use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) once at the top of
  a script that calls this function several times.

## Value

A data.frame with the columns `time` and `value`.

## Examples

``` r
set.seed(1)
d <- make_data(time = seq(0, 23.9, by = 0.1), acrophase = 5)
plot(d$time, d$value, pch = 20)
abline(v = 5)

```
