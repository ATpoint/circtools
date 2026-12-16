# Add a smooth periodic curve to a ggplot

Works like
[`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
but the curve is closed at the end of the period, see
[`circular_smooth`](https://atpoint.github.io/circtools/reference/circular_smooth.md)
for the methods. Colours, groups and facets are handled as usual.

## Usage

``` r
geom_circular_smooth(
  mapping = NULL,
  data = NULL,
  method = c("gam", "loess", "cosinor"),
  period = 24,
  span = 0.75,
  k = NULL,
  bs = "cc",
  method.args = list(),
  n = 200,
  level = 0.95,
  se = TRUE,
  position = "identity",
  na.rm = FALSE,
  show.legend = NA,
  inherit.aes = TRUE,
  ...
)
```

## Arguments

- mapping, data, position, na.rm, show.legend, inherit.aes:

  See
  [`ggplot2::layer()`](https://ggplot2.tidyverse.org/reference/layer.html).

- method, period, span, k, bs, n, level:

  See
  [`circular_smooth`](https://atpoint.github.io/circtools/reference/circular_smooth.md).

- method.args:

  A list with further arguments for the method, see the section on
  options.

- se:

  Logical, whether to draw the confidence interval.

- ...:

  Further arguments for the layer, for example `linewidth = 1`.

## Value

A ggplot2 layer.

## Details

This function needs the ggplot2 package, which is not installed together
with circtools.

For every group and panel of the plot the data are handed over to
[`circular_smooth`](https://atpoint.github.io/circtools/reference/circular_smooth.md),
which returns the curve and its confidence interval. Both are then drawn
by the same geom that
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
uses.

## Options

The most common options `span`, `k` and `bs` are arguments of this
function. Everything else for
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html),
[`stats::loess()`](https://rdrr.io/r/stats/loess.html) or
[`stats::lm()`](https://rdrr.io/r/stats/lm.html) goes into
`method.args`, as in
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html).
For example `method = "loess", method.args = list(family = "symmetric")`
is a curve that is robust against outliers, and
`method = "gam", method.args = list(gamma = 1.4)` is a smoother GAM.
Arguments that change the look of the curve, such as `linewidth`, are
given directly.

The curve always covers the full period from 0 to `period`. It can be
combined with
[`circular_shift`](https://atpoint.github.io/circtools/reference/circular_shift.md)
to start the day at another time.

## Examples

``` r
library(ggplot2)
set.seed(1)
time <- rep(c(1, 5, 9, 13, 17, 21), each = 5)
d <- rbind(
  data.frame(gene = "a", make_data(time, acrophase = 23, error_sd = 0.4)),
  data.frame(gene = "b", make_data(time, acrophase = 9, error_sd = 0.4))
)

ggplot(d, aes(x = time, y = value, colour = gene)) +
  geom_point() +
  geom_circular_smooth()


# Loess with larger span, without confidence interval
ggplot(d, aes(x = time, y = value, colour = gene)) +
  geom_point() +
  geom_circular_smooth(method = "loess", span = 0.9, se = FALSE)


# An outlier pulls the ordinary loess up, but not the robust one
d$value[c(2, 32)] <- 5
ggplot(d, aes(x = time, y = value)) +
  geom_point() +
  geom_circular_smooth(aes(linetype = "ordinary"), method = "loess", span = 0.9, se = FALSE) +
  geom_circular_smooth(
    aes(linetype = "robust"), method = "loess", span = 0.9, se = FALSE,
    method.args = list(family = "symmetric")
  ) +
  facet_wrap(~gene)
```
