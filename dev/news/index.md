# Changelog

## circtools 0.2.0

### New functions

- [`circular_smooth()`](https://atpoint.github.io/circtools/reference/circular_smooth.md)
  and
  [`geom_circular_smooth()`](https://atpoint.github.io/circtools/reference/geom_circular_smooth.md)
  draw periodic curves with a GAM, loess or cosinor
- [`cosinor_curve()`](https://atpoint.github.io/circtools/reference/cosinor_curve.md)
  returns the theoretical curve from amplitude and acrophase, or from
  sine and cosine coefficients
- [`run_circa_single()`](https://atpoint.github.io/circtools/reference/run_circa_single.md)
  runs
  [`circacompare::circa_single()`](https://rwparsons.github.io/circacompare/reference/circa_single.html)
  on every row of a matrix, optionally on several cores with
  BiocParallel
- [`cosinor_power()`](https://atpoint.github.io/circtools/reference/cosinor_power.md)
  calculates the power for a given design
- [`circular_mean()`](https://atpoint.github.io/circtools/reference/circular_mean.md)
  and
  [`circular_variance()`](https://atpoint.github.io/circtools/reference/circular_variance.md)
- [`circular_peaks()`](https://atpoint.github.io/circtools/reference/circular_peaks.md)
  finds peaks of a periodic curve and puts windows around them
- [`circular_windows()`](https://atpoint.github.io/circtools/reference/circular_windows.md)
  creates sliding windows
- [`circular_shift()`](https://atpoint.github.io/circtools/reference/circular_shift.md)
  and
  [`circular_rect()`](https://atpoint.github.io/circtools/reference/circular_rect.md)
  help with plots that do not start at midnight
- A vignette with examples for every function, how they work, and how
  their options change the result

### Changes that can affect existing code

- `run_model_selection()` was removed
- [`circular_density()`](https://atpoint.github.io/circtools/reference/circular_density.md):
  values are three times higher than before, as the area under the curve
  is now 1
- [`make_data()`](https://atpoint.github.io/circtools/reference/make_data.md)
  gives new noise with every call. Before, every call returned the same
  noise and reset the random seed of the session. Set `use_seed` to have
  the same noise again
- [`rad2period()`](https://atpoint.github.io/circtools/reference/rad2period.md)
  returns 0 rather than `period` for `2 * pi`
- [`circular_distance()`](https://atpoint.github.io/circtools/reference/circular_distance.md),
  [`circular_distance_reference()`](https://atpoint.github.io/circtools/reference/circular_distance_reference.md)
  and
  [`circular_intersect()`](https://atpoint.github.io/circtools/reference/circular_intersect.md)
  return `NA` for missing values rather than an error, and accept
  negative values
- mgcv, which is part of every R installation, is now required. ggplot2,
  circacompare and BiocParallel are optional

### Bug fixes

- [`circular_density()`](https://atpoint.github.io/circtools/reference/circular_density.md):
  automatic bandwidths were calculated on the copied data and far too
  large, and the result was wrong if `from` was not 0
- [`circular_distance()`](https://atpoint.github.io/circtools/reference/circular_distance.md)
  and
  [`circular_distance_reference()`](https://atpoint.github.io/circtools/reference/circular_distance_reference.md)
  were wrong for values beyond one period
- [`circular_intersect()`](https://atpoint.github.io/circtools/reference/circular_intersect.md)
  did not recognize that 24 is the same as 0
- [`circular_intersect()`](https://atpoint.github.io/circtools/reference/circular_intersect.md),
  [`circular_distance()`](https://atpoint.github.io/circtools/reference/circular_distance.md)
  and
  [`rad2period()`](https://atpoint.github.io/circtools/reference/rad2period.md)
  work with vectors,
  [`rad2period()`](https://atpoint.github.io/circtools/reference/rad2period.md)
  also with negative angles
- [`run_cosinor()`](https://atpoint.github.io/circtools/reference/run_cosinor.md)
  returns the mesor, which was documented but missing, and the standard
  errors of amplitude and acrophase
- [`run_cosinor()`](https://atpoint.github.io/circtools/reference/run_cosinor.md):
  gene annotations in an `EList` could overwrite columns of the result
- `period = 0` is an error
