# Power of a cosinor analysis

Calculates the probability to detect a rhythm of given amplitude with
the F-test of the cosinor model, depending on the number of replicates.

## Usage

``` r
cosinor_power(
  time,
  n,
  amplitude,
  sd,
  alpha = 0.05,
  acrophase = NULL,
  period = 24
)
```

## Arguments

- time:

  The different timepoints that are sampled.

- n:

  Number of replicates per timepoint. Can be a vector to compare sample
  sizes.

- amplitude:

  The amplitude to detect. For log2 data and a fold change between peak
  and trough this is `log2(fold_change) / 2`.

- sd:

  The standard deviation between replicates, on the same scale as the
  amplitude.

- alpha:

  The significance level.

- acrophase:

  Optional acrophase. The default `NULL` uses the least favourable one.

- period:

  The period, default 24.

## Value

A data.frame with the columns `n` (replicates per timepoint), `n_total`
(all samples) and `power`.

## How it works

Without a rhythm, the F-statistic of the cosinor model follows an
F-distribution, and a rhythm is called significant if the statistic is
above the `1 - alpha` quantile. With a true rhythm the distribution
moves to the right. How far depends on three things: the amplitude
relative to the standard deviation, the number of samples, and how well
the timepoints cover the curve. The power is the part of this moved
distribution that is above the cutoff.

If the timepoints are equally spaced over the period the power does not
depend on the acrophase. Otherwise some acrophases are easier to detect
than others. By default the result is for the least favourable
acrophase, so the power is at least as high as reported.

The calculation is for a single test. If many genes are tested use a
smaller `alpha` to account for multiple testing. The moderation of
variances in limma is not considered, which makes the result slightly
conservative for
[`run_cosinor`](https://atpoint.github.io/circtools/reference/run_cosinor.md).

## Examples

``` r
# Replicates necessary to detect a 1.5-fold change between peak and trough with 80\% power
p <- cosinor_power(time = seq(1, 21, 4), n = 1:15, amplitude = log2(1.5) / 2, sd = 0.4)
p[p$power >= 0.8, ][1, ]
#>   n n_total     power
#> 7 7      42 0.8306176

# The same number of samples, but only taken during the day
cosinor_power(time = seq(1, 21, 4), n = 5, amplitude = 0.3, sd = 0.4)
#>   n n_total     power
#> 1 5      30 0.6901042
cosinor_power(time = seq(1, 11, 2), n = 5, amplitude = 0.3, sd = 0.4)
#>   n n_total     power
#> 1 5      30 0.1589321

# A stricter alpha, as for many genes, needs more samples
cosinor_power(time = seq(1, 21, 4), n = 5, amplitude = 0.3, sd = 0.4, alpha = 0.001)
#>   n n_total     power
#> 1 5      30 0.1588782
```
