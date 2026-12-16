# Detect rhythmicity with circacompare

Runs
[`circacompare::circa_single()`](https://rwparsons.github.io/circacompare/reference/circa_single.html)
on every row of a matrix, typically genes, and collects the results in
one data.frame. It fits a cosinor curve by nonlinear regression.

## Usage

``` r
run_circa_single(
  x,
  time,
  period = 24,
  weights = NULL,
  level = 0.95,
  timeout_n = 10000,
  BPPARAM = NULL
)
```

## Arguments

- x:

  A numeric matrix or data.frame with observations such as genes in rows
  and samples in columns. Data should be normalized and on log2 scale.

- time:

  A numeric vector with the timepoint of each column of `x`.

- period:

  The period, default 24.

- weights:

  Optional vector with one weight per sample, for example from
  [`limma::arrayWeights()`](https://rdrr.io/pkg/limma/man/arrayWeights.html).

- level:

  Level of the confidence intervals.

- timeout_n:

  Maximum number of attempts to fit a row, see
  [`circacompare::circa_single()`](https://rwparsons.github.io/circacompare/reference/circa_single.html).

- BPPARAM:

  Optional BiocParallel parameter object to use several cores, see
  below. The default `NULL` uses one core and does not need
  BiocParallel.

## Value

A data.frame with one row per row of `x`. Columns that are also in the
output of
[`run_cosinor`](https://atpoint.github.io/circtools/reference/run_cosinor.md)
have the same names:

- id:

  Row name of `x`.

- P.Value:

  P-value of `circa_single()` for the presence of a rhythm.

- adj.P.Val:

  FDR by the method of Benjamini and Hochberg across all rows.

- acrophase, amplitude, mesor:

  Time of the peak, half of the difference between peak and trough, and
  the midline.

- acrophase_lower, acrophase_upper:

  Confidence interval of the acrophase. The lower limit is larger than
  the upper one if the interval crosses midnight, for example 23 to 1.
  Both are `NA` if the interval covers the entire period, so if the
  acrophase is unknown.

- amplitude_lower, amplitude_upper, mesor_lower, mesor_upper:

  Confidence intervals.

- sinphase, cosphase:

  Sine and cosine coefficients that belong to amplitude and acrophase.

## How it works

For every row `circa_single()` fits
`mesor + amplitude * cos(angle - acrophase)` with
[`stats::nls()`](https://rdrr.io/r/stats/nls.html). This method needs
starting values. `circa_single()` chooses them at random, and tries
again until the fit succeeds with a positive amplitude, or until
`timeout_n` attempts are reached. The estimates can therefore differ in
the last digits between two runs. The wrapper then takes the estimates
and standard errors from the fit, converts the acrophase from radians to
hours, calculates confidence intervals as estimate plus and minus the
standard error times the quantile of the t-distribution, and finally the
FDR across all rows.

The circacompare package is not installed together with circtools. Get
it with `install.packages("circacompare")`.

Rows that cannot be fitted, for example because all values are
identical, return `NA` and do not count for the FDR. Missing values in
`x` are ignored.

## Parallelization

Every row is fitted separately, which takes several minutes for an
entire transcriptome. To use several cores install BiocParallel with
`BiocManager::install("BiocParallel")` and provide one of its parameter
objects. Rows are then processed with
[`BiocParallel::bplapply()`](https://rdrr.io/pkg/BiocParallel/man/bplapply.html)
rather than [`lapply()`](https://rdrr.io/r/base/lapply.html):

- Linux and macOS: `BPPARAM = BiocParallel::MulticoreParam(workers = 4)`

- Windows: `BPPARAM = BiocParallel::SnowParam(workers = 4)`

## See also

[`run_cosinor`](https://atpoint.github.io/circtools/reference/run_cosinor.md),
[`cosinor_curve`](https://atpoint.github.io/circtools/reference/cosinor_curve.md)

## Examples

``` r
set.seed(1)
time <- rep(seq(1, 21, by = 4), each = 4)
acrophases <- c(1, 10, 23)
x <- t(sapply(acrophases, function(a) make_data(time, acrophase = a, error_sd = 0.4)$value))
rownames(x) <- paste0("acrophase_", acrophases)
run_circa_single(x, time)
#>                        id      P.Value    adj.P.Val acrophase acrophase_lower
#> acrophase_1   acrophase_1 2.534805e-08 3.802208e-08  1.085524       0.1618437
#> acrophase_10 acrophase_10 6.254302e-11 1.876291e-10 10.212618       9.5560873
#> acrophase_23 acrophase_23 1.041516e-07 1.041516e-07 23.090539      22.0828933
#>              acrophase_upper amplitude amplitude_lower amplitude_upper
#> acrophase_1       2.00920533  1.002783       0.7602910        1.245275
#> acrophase_10     10.86914838  1.024491       0.8484018        1.200579
#> acrophase_23      0.09818366  1.015956       0.7479458        1.283966
#>                   mesor mesor_lower mesor_upper   sinphase   cosphase
#> acrophase_1  0.05994674 -0.11152106   0.2314145  0.2811600  0.9625606
#> acrophase_10 0.01094747 -0.11356606   0.1354610  0.4620910 -0.9143592
#> acrophase_23 0.10801655 -0.08149517   0.2975283 -0.2396165  0.9872944

# Options: wider confidence intervals
run_circa_single(x, time, level = 0.99)
#>                        id      P.Value    adj.P.Val acrophase acrophase_lower
#> acrophase_1   acrophase_1 2.534804e-08 3.802207e-08  1.085524       23.827948
#> acrophase_10 acrophase_10 6.254376e-11 1.876313e-10 10.212617        9.318761
#> acrophase_23 acrophase_23 1.041517e-07 1.041517e-07 23.090538       21.718646
#>              acrophase_upper amplitude amplitude_lower amplitude_upper
#> acrophase_1          2.34310  1.002783       0.6726342        1.332932
#> acrophase_10        11.10647  1.024490       0.7847480        1.264232
#> acrophase_23         0.46243  1.015956       0.6510646        1.380847
#>                   mesor mesor_lower mesor_upper   sinphase   cosphase
#> acrophase_1  0.05994674  -0.1735038   0.2933973  0.2811600  0.9625606
#> acrophase_10 0.01094748  -0.1585756   0.1804705  0.4620911 -0.9143584
#> acrophase_23 0.10801655  -0.1500005   0.3660336 -0.2396166  0.9872944

# With two cores
if (FALSE) { # \dontrun{
run_circa_single(x, time, BPPARAM = BiocParallel::MulticoreParam(workers = 2))
} # }
```
