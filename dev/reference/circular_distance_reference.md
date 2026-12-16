# Absolute circular distance of one value to many references

A shorthand for `circular_distance(reference, query, absolute = TRUE)`.

## Usage

``` r
circular_distance_reference(query, reference, period = 24)
```

## Arguments

- query:

  A single numeric value.

- reference:

  A numeric vector.

- period:

  The period, default 24.

## Value

A numeric vector parallel to `reference`.

## Examples

``` r
# Which of the sampled timepoints is closest to an acrophase of 23.5?
timepoints <- c(1, 5, 9, 13, 17, 21)
d <- circular_distance_reference(query = 23.5, reference = timepoints)
d
#> [1]  1.5  5.5  9.5 10.5  6.5  2.5
timepoints[which.min(d)]
#> [1] 1
```
