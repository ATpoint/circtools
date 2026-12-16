# Make a design matrix for the cosinor model

The matrix has an intercept, a sine and a cosine column, and optionally
the batches. It is used internally by
[`run_cosinor`](https://atpoint.github.io/circtools/reference/run_cosinor.md)
and is useful for other functions that need a design, such as
[`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html),
[`limma::arrayWeights()`](https://rdrr.io/pkg/limma/man/arrayWeights.html)
or `edgeR::filterByExpr()`.

## Usage

``` r
make_design(time, batch = NULL, period = 24)
```

## Arguments

- time:

  A numeric vector with timepoints.

- batch:

  Optional vector with batch information, parallel to `time`.

- period:

  The period, default 24.

## Value

A design matrix with one row per timepoint.

## Examples

``` r
make_design(time = c(0, 6, 12, 18))
#>   (Intercept)      sinphase      cosphase
#> 1           1  0.000000e+00  1.000000e+00
#> 2           1  1.000000e+00  6.123234e-17
#> 3           1  1.224647e-16 -1.000000e+00
#> 4           1 -1.000000e+00 -1.836970e-16
#> attr(,"assign")
#> [1] 0 1 2

# With two batches
make_design(time = rep(c(0, 6, 12, 18), 2), batch = rep(c("a", "b"), each = 4))
#>   (Intercept)      sinphase      cosphase batchb
#> 1           1  0.000000e+00  1.000000e+00      0
#> 2           1  1.000000e+00  6.123234e-17      0
#> 3           1  1.224647e-16 -1.000000e+00      0
#> 4           1 -1.000000e+00 -1.836970e-16      0
#> 5           1  0.000000e+00  1.000000e+00      1
#> 6           1  1.000000e+00  6.123234e-17      1
#> 7           1  1.224647e-16 -1.000000e+00      1
#> 8           1 -1.000000e+00 -1.836970e-16      1
#> attr(,"assign")
#> [1] 0 1 2 3
#> attr(,"contrasts")
#> attr(,"contrasts")$batch
#> [1] "contr.treatment"
#> 
```
