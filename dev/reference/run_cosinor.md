# Detect rhythmicity with a cosinor model in limma

Tests every row of a matrix, typically genes, for a rhythm with a given
period. The cosinor model as described in the [limma design matrix
guide](https://bioconductor.org/packages/release/workflows/vignettes/RNAseq123/inst/doc/designmatrices.html#cyclical-models)
is fitted with
[`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html), and
moderated p-values are obtained with
[`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html).

## Usage

``` r
run_cosinor(
  x,
  time,
  period = 24,
  lmFit_args = list(),
  eBayes_args = list(),
  batch = NULL
)
```

## Arguments

- x:

  A numeric matrix or data.frame with observations such as genes in rows
  and samples in columns, or an `EList`.

- time:

  A numeric vector with the timepoint of each column of `x`.

- period:

  The period, default 24.

- lmFit_args:

  A list with further arguments for
  [`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html).

- eBayes_args:

  A list with further arguments for
  [`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html).

- batch:

  Optional vector with the batch of each column of `x`, to adjust for
  differences in the baseline.

## Value

A data.frame with one row per row of `x` and these columns:

- id:

  Row name of `x`.

- P.Value, adj.P.Val, F:

  Moderated p-value, FDR and F-statistic of the test for rhythmicity.

- amplitude:

  Half of the difference between peak and trough.

- acrophase:

  Time of the peak.

- mesor:

  Midline of the curve. With `batch`, the midline averaged over the
  batches of all samples.

- AveExpr:

  Average of the data. It differs from the mesor if the timepoints are
  not balanced.

- sinphase, cosphase:

  Coefficients of the model.

- amplitude_se, acrophase_se:

  Standard errors, see the section below.

## How it works

The cosinor model describes a rhythm as
`mesor + amplitude * cos(2 * pi / period * (time - acrophase))`. This is
difficult to fit directly, because the acrophase is inside of the
cosine. The same curve can be written as
`mesor + a * sin(2 * pi * time / period) + b * cos(2 * pi * time / period)`.
Now sine and cosine of the timepoints are ordinary columns of a design
matrix, and the model is a linear regression that limma can fit for all
genes at once. The steps are:

1.  Make the design with
    [`make_design`](https://atpoint.github.io/circtools/reference/make_design.md)
    and fit it with
    [`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html).

2.  Moderate the variances with
    [`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html), so
    genes borrow information from each other.

3.  Test with an F-test whether `a` and `b` are both zero, so whether
    there is no rhythm.

4.  Translate back: `a` and `b` are the two sides of a right triangle,
    so the amplitude is its long side `sqrt(a^2 + b^2)`, and the
    acrophase is its angle `atan2(a, b)`, converted to hours.

## Input

The data must be ready to use, so normalized, filtered and on log2
scale. The input decides on the type of analysis:

- limma: a matrix with normalized log2 data.

- limma-trend: a matrix with logCPMs from RNA-seq, together with
  `eBayes_args = list(trend = TRUE)`.

- limma-voom: the output of
  [`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html) or
  [`limma::voomWithQualityWeights()`](https://rdrr.io/pkg/limma/man/voomWithQualityWeights.html).

Weights stored in an `EList` are used automatically. Sample weights can
be estimated with
[`limma::arrayWeights()`](https://rdrr.io/pkg/limma/man/arrayWeights.html)
based on the design from
[`make_design`](https://atpoint.github.io/circtools/reference/make_design.md).

## Standard errors

The standard errors of amplitude and acrophase are derived from those of
the sine and cosine coefficients by the delta method, using the
moderated variance from
[`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html). They are
approximations that are good for clearly rhythmic rows, but not
meaningful if the amplitude is close to zero, as then no acrophase
exists. With weights that differ between rows, such as from voom, the
correlation between the two coefficients is approximated by that of the
unweighted design, as
[`limma::contrasts.fit()`](https://rdrr.io/pkg/limma/man/contrasts.fit.html)
does.

## See also

[`run_circa_single`](https://atpoint.github.io/circtools/reference/run_circa_single.md)
to use circacompare,
[`cosinor_curve`](https://atpoint.github.io/circtools/reference/cosinor_curve.md)
to draw the fitted curves,
[`cosinor_power`](https://atpoint.github.io/circtools/reference/cosinor_power.md)
to plan the sample size.

## Examples

``` r
set.seed(1)
time <- rep(seq(0, 20, by = 4), each = 3)
acrophases <- c(1, 10, 21)
x <- t(sapply(acrophases, function(a) make_data(time, acrophase = a, error_sd = 0.3)$value))
rownames(x) <- paste0("acrophase_", acrophases)
run_cosinor(x, time)
#>                        id      P.Value    adj.P.Val amplitude acrophase
#> acrophase_1   acrophase_1 3.824381e-21 6.134014e-21 0.9733912  1.475033
#> acrophase_10 acrophase_10 1.561018e-20 1.561018e-20 0.9535325  9.962184
#> acrophase_21 acrophase_21 4.089343e-21 6.134014e-21 0.9490294 20.982715
#>                     mesor      AveExpr   sinphase   cosphase        F
#> acrophase_1   0.039922583  0.039922583  0.3666147  0.9017118 61.25002
#> acrophase_10 -0.002065094 -0.002065094  0.4849181 -0.8210230 58.93089
#> acrophase_21  0.029146678  0.029146678 -0.6740949  0.6680216 61.13877
#>              amplitude_se acrophase_se
#> acrophase_1    0.08794665    0.3451145
#> acrophase_10   0.08783124    0.3518397
#> acrophase_21   0.08582352    0.3454284

# Downweight an outlier sample
outlier <- x
outlier[, 5] <- outlier[, 5] + 10
weights <- rep(1, ncol(x))
weights[5] <- 0.01
run_cosinor(outlier, time)
#>                        id    P.Value adj.P.Val amplitude acrophase     mesor
#> acrophase_1   acrophase_1 0.04366463 0.1309939  1.972184 2.8240883 0.5954781
#> acrophase_10 acrophase_10 0.17504204 0.2625631  1.471316 6.6929816 0.5534905
#> acrophase_21 acrophase_21 0.28024085 0.2802409  1.257050 0.8834556 0.5847022
#>                AveExpr  sinphase   cosphase        F amplitude_se acrophase_se
#> acrophase_1  0.5954781 1.3288652  1.4572673 3.131217    0.7880902      1.52637
#> acrophase_10 0.5534905 1.4471685 -0.2654674 1.742729    0.7880902      2.04598
#> acrophase_21 0.5847022 0.2881555  1.2235771 1.272106    0.7880902      2.39472
run_cosinor(outlier, time, lmFit_args = list(weights = weights))
#>                        id      P.Value    adj.P.Val amplitude acrophase
#> acrophase_1   acrophase_1 7.161916e-14 1.074287e-13 0.9841714  1.507468
#> acrophase_10 acrophase_10 4.762146e-14 1.074287e-13 0.9537120  9.916802
#> acrophase_21 acrophase_21 1.165624e-13 1.165624e-13 0.9427964 21.079817
#>                    mesor   AveExpr   sinphase   cosphase        F amplitude_se
#> acrophase_1  0.046728563 0.5954781  0.3784030  0.9085178 30.26741    0.1267190
#> acrophase_10 0.003600592 0.5534905  0.4947313 -0.8153573 30.67549    0.1217610
#> acrophase_21 0.041566821 0.5847022 -0.6525826  0.6804417 29.78035    0.1222128
#>              acrophase_se
#> acrophase_1     0.4838984
#> acrophase_10    0.5187634
#> acrophase_21    0.5230426

# Adjust for a baseline difference between batches
x2 <- cbind(x, x + 5)
time2 <- c(time, time)
batch <- rep(c("a", "b"), each = ncol(x))
run_cosinor(x2, time2)
#>                        id   P.Value adj.P.Val amplitude acrophase    mesor
#> acrophase_1   acrophase_1 0.2895196 0.3078129 0.9733912  1.475033 2.539923
#> acrophase_10 acrophase_10 0.3043821 0.3078129 0.9535325  9.962184 2.497935
#> acrophase_21 acrophase_21 0.3078129 0.3078129 0.9490294 20.982715 2.529147
#>               AveExpr   sinphase   cosphase        F amplitude_se acrophase_se
#> acrophase_1  2.539923  0.3666147  0.9017118 1.239532    0.6182207     2.425981
#> acrophase_10 2.497935  0.4849181 -0.8210230 1.189471    0.6182207     2.476506
#> acrophase_21 2.529147 -0.6740949  0.6680216 1.178263    0.6182207     2.488257
run_cosinor(x2, time2, batch = batch)
#>                        id      P.Value    adj.P.Val amplitude acrophase
#> acrophase_1   acrophase_1 4.926320e-21 7.389479e-21 0.9733912  1.475033
#> acrophase_10 acrophase_10 8.349768e-21 8.349768e-21 0.9535325  9.962184
#> acrophase_21 acrophase_21 2.083083e-24 6.249250e-24 0.9490294 20.982715
#>                 mesor  AveExpr   sinphase   cosphase        F amplitude_se
#> acrophase_1  2.539923 2.539923  0.3666147  0.9017118 122.5540   0.06217399
#> acrophase_10 2.497935 2.497935  0.4849181 -0.8210230 119.7116   0.06162436
#> acrophase_21 2.529147 2.529147 -0.6740949  0.6680216 171.3464   0.05126574
#>              acrophase_se
#> acrophase_1     0.2439791
#> acrophase_10    0.2468586
#> acrophase_21    0.2063379

# Options for limma, here limma-trend, robust against genes with unusual variance
genes <- matrix(rnorm(100 * length(time), mean = 8), nrow = 100)
r <- run_cosinor(genes, time, eBayes_args = list(trend = TRUE, robust = TRUE))
head(r, 2)
#>          id     P.Value adj.P.Val amplitude  acrophase    mesor  AveExpr
#> row_1 row_1 0.533590734 0.9656656  0.389846  0.7441764 8.050646 8.050646
#> row_2 row_2 0.004469463 0.1489821  1.121107 21.5661089 7.758782 7.758782
#>          sinphase  cosphase         F amplitude_se acrophase_se
#> row_1  0.07547215 0.3824707 0.6281262    0.3478201     3.407948
#> row_2 -0.66699178 0.9011125 5.4104871    0.3408113     1.161176
```
