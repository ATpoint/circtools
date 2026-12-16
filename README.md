# circtools

![CI](https://github.com/ATpoint/circtools/actions/workflows/tests.yml/badge.svg)

Analysis and visualization of circadian and other circular data in R.

A clock has no beginning and no end: 23:00 and 01:00 are two hours apart, not 22. Most standard functions do not know this.
This package detects rhythmicity with cosinor models, and provides versions of basic operations such as distance, mean, density
and smoothing that respect the periodic nature of the data.

The vignette has examples with plots for every function: `vignette("circtools")`

## Installation

```r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("atpoint/circtools")
```

This installs limma as the only dependency that is not already part of R. Everything else is optional:

| Package | Necessary for |
|:--|:--|
| ggplot2 | `geom_circular_smooth()` and the plots in the examples |
| circacompare | `run_circa_single()` |
| BiocParallel | using several cores in `run_circa_single()` |

To install these as well, together with the vignette:

```r
BiocManager::install("atpoint/circtools", build_vignettes = TRUE, dependencies = TRUE)
```

## Functions

**Rhythmicity**

- `run_cosinor()` detects rhythmicity with a cosinor model via [limma](https://bioconductor.org/packages/release/bioc/html/limma.html)
- `run_circa_single()` detects rhythmicity with [circacompare](https://cran.r-project.org/package=circacompare)
- `make_design()` creates the design matrix of the cosinor model
- `cosinor_power()` calculates the power depending on timepoints and replicates

**Curves**

- `geom_circular_smooth()` adds a periodic GAM, loess or cosinor curve to a ggplot
- `circular_smooth()` returns the same curve as a data.frame
- `cosinor_curve()` returns the theoretical curve for given amplitude and acrophase, or for sine and cosine coefficients

**Circular versions of basic operations**

- `circular_distance()` and `circular_distance_reference()` calculate the distance between timepoints
- `circular_intersect()` tests whether timepoints are inside of a time window
- `circular_windows()` creates sliding windows around the clock
- `circular_mean()` and `circular_variance()` summarize timepoints
- `circular_density()` calculates densities, optionally weighted
- `circular_peaks()` finds the peaks of a periodic curve

**Plotting and helpers**

- `circular_shift()` starts the day at another time
- `circular_rect()` returns rectangles to shade time windows
- `make_data()` simulates data from a cosinor model
- `rad2period()` converts radians to hours
