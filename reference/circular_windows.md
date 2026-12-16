# Sliding windows around the clock

Creates equally spaced, optionally overlapping windows that cover the
entire period, including those that cross midnight. A typical use is to
test genes for enriched pathways window by window.

## Usage

``` r
circular_windows(width, step = width, start = 0, period = 24)
```

## Arguments

- width:

  Width of each window.

- step:

  Distance between the starts of two neighbouring windows. Must divide
  the period without remainder. Windows overlap if `step` is smaller
  than `width`.

- start:

  Start of the first window.

- period:

  The period, default 24.

## Value

A data.frame with the columns `window` (a label), `start`, `end` and
`center`.

## Details

The number of windows is `period / step`. With `step = width`, the
default, every timepoint is in exactly one window. With a smaller `step`
the windows overlap and every timepoint is in `width / step` windows,
which gives a smoother picture but means that neighbouring windows are
not independent. With a larger `step` there are gaps.

## See also

[`circular_intersect`](https://atpoint.github.io/circtools/reference/circular_intersect.md)
to assign values to the windows.

## Examples

``` r
windows <- circular_windows(width = 6, step = 6, start = 23)
windows
#>   window start end center
#> 1   23-5    23   5      2
#> 2   5-11     5  11      8
#> 3  11-17    11  17     14
#> 4  17-23    17  23     20

# Overlapping windows
circular_windows(width = 6, step = 3, start = 23)
#>   window start end center
#> 1   23-5    23   5      2
#> 2    2-8     2   8      5
#> 3   5-11     5  11      8
#> 4   8-14     8  14     11
#> 5  11-17    11  17     14
#> 6  14-20    14  20     17
#> 7  17-23    17  23     20
#> 8   20-2    20   2     23

# Split acrophases by window
acrophases <- c(a = 0.5, b = 4, c = 12, d = 23.5)
sapply(split(windows, windows$window), function(w) {
  names(acrophases)[circular_intersect(acrophases, c(w$start, w$end))]
}, simplify = FALSE)
#> $`11-17`
#> [1] "c"
#> 
#> $`17-23`
#> character(0)
#> 
#> $`23-5`
#> [1] "a" "b" "d"
#> 
#> $`5-11`
#> character(0)
#> 
```
