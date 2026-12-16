
<!-- README.md is generated from README.Rmd. Edit README.Rmd and run rmarkdown::render("README.Rmd") -->

# circtools

![CI](https://github.com/ATpoint/circtools/actions/workflows/tests.yml/badge.svg)
![Website](https://github.com/ATpoint/circtools/actions/workflows/website.yml/badge.svg)

**Analysis and visualization of circadian and other circular data in
R.**

### 📖 [Read the vignette with examples and plots for every function](https://atpoint.github.io/circtools/articles/circtools.html)

[Website](https://atpoint.github.io/circtools/) · [All
functions](https://atpoint.github.io/circtools/reference/) · [What is
new](https://atpoint.github.io/circtools/news/)

## Why?

What is the average of 23:00 and 01:00? Midnight, of course. R
disagrees:

``` r
mean(c(23, 1))
#> [1] 12

library(circtools)
circular_mean(c(23, 1))
#> [1] 0
```

A clock has no beginning and no end, but most functions treat time as a
straight line that is cut at midnight. Results are then wrong for
everything that happens close to this cut. The functions in this package
know that 24 is followed by 0.

|  |  |
|:--:|:--:|
| [![Curve that closes at midnight](man/figures/README-curves-1.png)](https://atpoint.github.io/circtools/articles/circtools.html#curves) | [![Density that does not drop at midnight](man/figures/README-density-1.png)](https://atpoint.github.io/circtools/articles/circtools.html#summarize-acrophases) |
| [![Two peaks with a window around each](man/figures/README-peaks-1.png)](https://atpoint.github.io/circtools/articles/circtools.html#summarize-acrophases) | [![Day that starts at noon with shaded night](man/figures/README-shift-1.png)](https://atpoint.github.io/circtools/articles/circtools.html#plots-that-do-not-cut-through-the-night) |

*Simulated data. Click on a plot to get to the explanation and the code
in the vignette.*

## Example

Find rhythmic genes, and draw the most significant one:

``` r
library(circtools)
library(ggplot2)

# 100 genes, sampled every 4h with four replicates. The first ten are rhythmic.
set.seed(1)
time <- rep(seq(1, 21, by = 4), each = 4)
expression <- matrix(rnorm(100 * length(time), mean = 8, sd = 0.4), nrow = 100)
for (i in 1:10) expression[i, ] <- make_data(time, acrophase = 2 * i, mesor = 8, error_sd = 0.4)$value
rownames(expression) <- paste0("gene", 1:100)

result <- run_cosinor(expression, time)
result <- result[order(result$P.Value), ]
head(result[, c("adj.P.Val", "amplitude", "acrophase", "mesor")], 3)
#>          adj.P.Val amplitude acrophase    mesor
#> gene4 3.863129e-21  1.201282  8.246268 8.116221
#> gene1 1.857039e-18  1.118491  2.109085 8.103303
#> gene8 3.207119e-17  1.077042 15.800372 7.933234

d <- data.frame(time = time, expression = expression[result$id[1], ])
ggplot(d, aes(x = time, y = expression)) +
  geom_point() +
  geom_circular_smooth()
```

<img src="man/figures/README-example-1.png" alt="The most rhythmic gene with a smooth curve"  />

## Installation

``` r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("atpoint/circtools")
```

The package is lightweight. Its only direct dependency that does not
come with R is limma. Everything else is optional:

| Package      | Necessary for                                          |
|:-------------|:-------------------------------------------------------|
| ggplot2      | `geom_circular_smooth()` and the plots in the examples |
| circacompare | `run_circa_single()`                                   |
| BiocParallel | using several cores in `run_circa_single()`            |

To get all of these, and the vignette inside of R with
`vignette("circtools")`:

``` r
BiocManager::install("atpoint/circtools", build_vignettes = TRUE, dependencies = TRUE)
```

## Functions

| I want to … | Function |
|:---|:---|
| test genes for rhythmicity | `run_cosinor()`, `run_circa_single()`, `make_design()` |
| plan the number of replicates | `cosinor_power()` |
| draw a curve through time course data | `geom_circular_smooth()`, `circular_smooth()`, `cosinor_curve()` |
| compare two timepoints | `circular_distance()`, `circular_distance_reference()` |
| select everything inside of a time window | `circular_intersect()`, `circular_windows()` |
| summarize many acrophases | `circular_mean()`, `circular_variance()`, `circular_density()`, `circular_peaks()` |
| make a plot that does not cut through the night | `circular_shift()`, `circular_rect()` |
| simulate data, convert units | `make_data()`, `rad2period()` |
