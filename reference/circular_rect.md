# Rectangles for highlighting time windows in plots

Returns the coordinates to shade a time window, for example the night or
a morning window. If the window runs over the edge of the plot it is
split into two rectangles.

## Usage

``` r
circular_rect(from, to, origin = 0, period = 24)
```

## Arguments

- from, to:

  Start and end of the window. Can be vectors for several windows. A
  window must not be longer than the period, and 0 to 24 is the entire
  day.

- origin:

  The origin of the plot if it was moved with
  [`circular_shift`](https://atpoint.github.io/circtools/reference/circular_shift.md).

- period:

  The period, default 24.

## Value

A data.frame with the columns `window` (number of the input window),
`xmin` and `xmax`, to be used with
[`ggplot2::geom_rect()`](https://ggplot2.tidyverse.org/reference/geom_tile.html).

## How it works

A rectangle in ggplot2 needs `xmin` to be smaller than `xmax`, which is
not the case for a window from 23 to 5. The function first calculates
where the window starts in the plot, depending on `origin`, and how long
it is. If start plus length is still inside of the plot, then one
rectangle is sufficient. If not, the first rectangle goes from the start
to the right edge, and the second one continues at the left edge with
the remaining length. For 23 to 5 these are 23 to 24 and 0 to 5. The
column `window` tells which rectangles belong together, so they can have
the same colour.

## Examples

``` r
# 23 to 5 crosses midnight, so two rectangles are necessary
circular_rect(from = 23, to = 5)
#>   window xmin xmax
#> 1      1   23   24
#> 2      1    0    5

# One is sufficient if the plot starts at 18
circular_rect(from = 23, to = 5, origin = 18)
#>   window xmin xmax
#> 1      1    5   11

# Several windows at once
circular_rect(from = c(23, 11), to = c(5, 17))
#>   window xmin xmax
#> 1      1   23   24
#> 2      1    0    5
#> 3      2   11   17

# Shade the night behind a curve
library(ggplot2)
curve <- cosinor_curve(amplitude = 1, acrophase = 20)
ggplot(curve, aes(x = time, y = value)) +
  geom_rect(
    data = circular_rect(from = 12, to = 24), inherit.aes = FALSE, alpha = 0.2,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf)
  ) +
  geom_line()
```
