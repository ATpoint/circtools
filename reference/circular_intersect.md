# Test whether timepoints fall into a time window

The window may cross midnight. Its lower limit is included, its upper
limit is not, so that neighbouring windows such as 23-5 and 5-11 never
share a value.

## Usage

``` r
circular_intersect(query, window, period = 24)
```

## Arguments

- query:

  Numeric vector, for example acrophases.

- window:

  Two numbers, the start and the end of the window.

- period:

  The period, default 24.

## Value

A logical vector parallel to `query`. `NA` in, `NA` out.

## How it works

The clock is turned so that the window opens at 0. A value is inside if
the time since opening is smaller than the width of the window. For the
window 23 to 5 the width is 6h. An acrophase of 1 is 2h after opening,
so inside. An acrophase of 22 is 23h after opening, so outside. In this
way midnight needs no special treatment.

## Examples

``` r
# An acrophase of 1 is inside of the window from 23 to 5
circular_intersect(query = 1, window = c(23, 5))
#> [1] TRUE

# Many values at once. The start is included, the end is not.
circular_intersect(query = c(22, 23, 1, 5, 12), window = c(23, 5))
#> [1] FALSE  TRUE  TRUE FALSE FALSE
```
