# circtools 0.2.0

## New functions

- `circular_smooth()` and `geom_circular_smooth()` draw periodic curves with a GAM, loess or cosinor
- `cosinor_curve()` returns the theoretical curve from amplitude and acrophase, or from sine and cosine coefficients
- `run_circa_single()` runs `circacompare::circa_single()` on every row of a matrix, optionally on several cores with
  BiocParallel
- `cosinor_power()` calculates the power for a given design
- `circular_mean()` and `circular_variance()`
- `circular_peaks()` finds peaks of a periodic curve and puts windows around them
- `circular_windows()` creates sliding windows
- `circular_shift()` and `circular_rect()` help with plots that do not start at midnight
- A vignette with examples for every function, how they work, and how their options change the result

## Changes that can affect existing code

- `run_model_selection()` was removed
- `circular_density()`: values are three times higher than before, as the area under the curve is now 1
- `make_data()` gives new noise with every call. Before, every call returned the same noise and reset the random seed of the
  session. Set `use_seed` to have the same noise again
- `rad2period()` returns 0 rather than `period` for `2 * pi`
- `circular_distance()`, `circular_distance_reference()` and `circular_intersect()` return `NA` for missing values rather than
  an error, and accept negative values
- mgcv, which is part of every R installation, is now required. ggplot2, circacompare and BiocParallel are optional

## Bug fixes

- `circular_density()`: automatic bandwidths were calculated on the copied data and far too large, and the result was wrong
  if `from` was not 0
- `circular_distance()` and `circular_distance_reference()` were wrong for values beyond one period
- `circular_intersect()` did not recognize that 24 is the same as 0
- `circular_intersect()`, `circular_distance()` and `rad2period()` work with vectors, `rad2period()` also with negative angles
- `run_cosinor()` returns the mesor, which was documented but missing, and the standard errors of amplitude and acrophase
- `run_cosinor()`: gene annotations in an `EList` could overwrite columns of the result
- `period = 0` is an error
