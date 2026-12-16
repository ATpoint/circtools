# Move the origin of the clock

Plots of the day usually start at 0, which cuts through everything that
happens around midnight. This function moves the cut to another time:
`origin` becomes 0 and all other values follow.

## Usage

``` r
circular_shift(x, origin, period = 24)
```

## Arguments

- x:

  Numeric vector.

- origin:

  The time that becomes 0.

- period:

  The period, default 24.

## Value

Numeric vector with values from 0 (included) to `period` (excluded).

## How it works

The new value is the time that has passed since `origin`, so
`(x - origin) %% period`. With an origin of 18, a value of 23 becomes 5,
and a value of 1 becomes 7. The order around the clock and all distances
stay the same.

As ggplot2 then sees the shifted values, the axis has to be translated
back: shift the breaks in the same way and label them with the original
times, see the examples. `circular_shift(x, -origin)` reverses the
shift.

## Examples

``` r
# Start the day at 18
shifted <- circular_shift(c(18, 23, 1, 5), origin = 18)
shifted
#> [1]  0  5  7 11
circular_shift(shifted, origin = -18)
#> [1] 18 23  1  5

# In a plot, shift data and breaks, and label the breaks with the original times
library(ggplot2)
d <- data.frame(acrophase = c(21, 22, 23, 0, 1, 2, 3), amplitude = c(1, 2, 3, 4, 3, 2, 1))
breaks <- seq(0, 20, 4)
ggplot(d, aes(x = circular_shift(acrophase, 12), y = amplitude)) +
  geom_point() +
  scale_x_continuous(limits = c(0, 24), breaks = circular_shift(breaks, 12), labels = breaks)
```
