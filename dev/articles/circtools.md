# Working with circular and circadian data

A clock has no beginning and no end: 23:00 and 01:00 are two hours
apart, not 22. Most standard functions in R do not know this. They treat
time as a straight line that is cut at midnight, and results are wrong
for everything that happens close to this cut. The functions in this
package respect that the data are circular.

All times are in hours with a period of 24 by default, and every
function has a `period` argument for other rhythms. All data in this
document are simulated, so we know the correct answer.

For the more complicated functions there is a part on *how it works*,
and one on *options* that shows how they change the result. The help
pages, for example
[`?circular_smooth`](https://atpoint.github.io/circtools/reference/circular_smooth.md),
have all details.

``` r

library(circtools)
library(ggplot2)
set.seed(1)

# Plots that compare two approaches: first the usual one in orange, then the better one in blue
colours_compare <- scale_colour_manual(values = c("#f47230", "#257de0"))
```

| I want to … | Function |
|:---|:---|
| test genes for rhythmicity | [`run_cosinor()`](https://atpoint.github.io/circtools/reference/run_cosinor.md), [`run_circa_single()`](https://atpoint.github.io/circtools/reference/run_circa_single.md), [`make_design()`](https://atpoint.github.io/circtools/reference/make_design.md) |
| plan the number of replicates | [`cosinor_power()`](https://atpoint.github.io/circtools/reference/cosinor_power.md) |
| draw a curve through time course data | [`geom_circular_smooth()`](https://atpoint.github.io/circtools/reference/geom_circular_smooth.md), [`circular_smooth()`](https://atpoint.github.io/circtools/reference/circular_smooth.md), [`cosinor_curve()`](https://atpoint.github.io/circtools/reference/cosinor_curve.md) |
| compare two timepoints | [`circular_distance()`](https://atpoint.github.io/circtools/reference/circular_distance.md), [`circular_distance_reference()`](https://atpoint.github.io/circtools/reference/circular_distance_reference.md) |
| select everything inside of a time window | [`circular_intersect()`](https://atpoint.github.io/circtools/reference/circular_intersect.md), [`circular_windows()`](https://atpoint.github.io/circtools/reference/circular_windows.md) |
| summarize many acrophases | [`circular_mean()`](https://atpoint.github.io/circtools/reference/circular_mean.md), [`circular_variance()`](https://atpoint.github.io/circtools/reference/circular_variance.md), [`circular_density()`](https://atpoint.github.io/circtools/reference/circular_density.md), [`circular_peaks()`](https://atpoint.github.io/circtools/reference/circular_peaks.md) |
| make a plot that does not cut through the night | [`circular_shift()`](https://atpoint.github.io/circtools/reference/circular_shift.md), [`circular_rect()`](https://atpoint.github.io/circtools/reference/circular_rect.md) |
| simulate data, convert units | [`make_data()`](https://atpoint.github.io/circtools/reference/make_data.md), [`rad2period()`](https://atpoint.github.io/circtools/reference/rad2period.md) |

## Rhythmicity

Three terms describe a rhythm in the cosinor model: the **mesor** is the
midline of the curve, the **amplitude** is the distance from the midline
to the peak, and the **acrophase** is the time of the peak.

### `run_cosinor()`: find rhythmic genes

**How it works.** A rhythm with any amplitude and any acrophase is the
sum of one sine and one cosine wave. They always peak at the same times,
6h and 0h, and only differ in height. This is the trick of the cosinor
model: instead of searching for the acrophase, which is difficult, only
two heights have to be estimated. This is an ordinary linear regression
that limma can do for thousands of genes at once.

``` r

hours <- seq(0, 24, by = 0.1)
sine <- 0.8 * sin(2 * pi * hours / 24)
cosine <- -0.6 * cos(2 * pi * hours / 24)

waves <- c("0.8 * sine", "-0.6 * cosine", "sum")
parts <- data.frame(
  time = hours, value = c(sine, cosine, sine + cosine),
  wave = factor(rep(waves, each = length(hours)), waves)
)

ggplot(parts, aes(x = time, y = value, colour = wave)) +
  geom_line(linewidth = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  scale_colour_manual(values = c("grey60", "grey80", "#257de0")) +
  labs(x = "time [h]", colour = NULL)
```

![A cosinor curve is the sum of a sine and a cosine
wave](circtools_files/figure-html/unnamed-chunk-2-1.png)

The two heights, called `sinphase` and `cosphase` in the output, are
then translated to amplitude and acrophase:

``` r

c(amplitude = sqrt(0.8^2 + (-0.6)^2), acrophase = rad2period(atan2(0.8, -0.6)))
#> amplitude acrophase 
#>  1.000000  8.457993
```

A gene is rhythmic if the two heights are not both zero, which is what
the F-test of limma tests.

**Example.** We simulate 1000 genes that were measured every 4h with
four replicates. The first 200 are rhythmic.

``` r

time <- rep(seq(1, 21, by = 4), each = 4)
true_acrophase <- runif(200, 0, 24)

rhythmic <- t(sapply(true_acrophase, function(a) {
  make_data(time, amplitude = 1, acrophase = a, mesor = 8, error_sd = 0.5)$value
}))
flat <- matrix(rnorm(800 * length(time), mean = 8, sd = 0.5), nrow = 800)

expression <- rbind(rhythmic, flat)
rownames(expression) <- paste0("gene", 1:1000)

result <- run_cosinor(expression, time)
head(result, 3)
#>          id      P.Value    adj.P.Val amplitude acrophase    mesor  AveExpr
#> gene1 gene1 6.731797e-14 1.346359e-12 1.1249435  6.480283 8.056657 8.056657
#> gene2 gene2 4.840676e-09 2.969740e-08 0.8938005  8.400457 7.845482 7.845482
#> gene3 gene3 1.029922e-17 1.471318e-15 1.2775204 14.175755 7.980706 7.980706
#>         sinphase   cosphase        F amplitude_se acrophase_se
#> gene1  1.1160626 -0.1410754 30.32935    0.1444389    0.4904388
#> gene2  0.7230369 -0.5254493 19.14621    0.1444389    0.6172697
#> gene3 -0.6889730 -1.0758135 39.11446    0.1444389    0.4318647

# How many of the genes are significant?
truth <- factor(rep(c("rhythmic", "flat"), c(200, 800)), c("rhythmic", "flat"))
called <- factor(result$adj.P.Val < 0.05, c(TRUE, FALSE), c("significant", "not significant"))
table(truth, called)
#>           called
#> truth      significant not significant
#>   rhythmic         200               0
#>   flat               8             792
```

The estimated acrophases agree with the true ones. The points in the
corners are not errors, as 0 and 24 are the same time.

``` r

d <- data.frame(true = true_acrophase, estimated = result$acrophase[1:200])
ggplot(d, aes(x = true, y = estimated)) +
  geom_abline(colour = "grey70") +
  geom_point(size = 1) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  scale_y_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "true acrophase [h]", y = "estimated acrophase [h]")
```

![Estimated against true acrophase, points follow the
diagonal](circtools_files/figure-html/unnamed-chunk-5-1.png)

**Batches.** A difference in the baseline between two batches can hide a
perfect rhythm. Adding the batch to the model solves this.

``` r

two_batches <- data.frame(time = rep(time, 2), batch = rep(c("A", "B"), each = length(time)))
two_batches$value <- make_data(two_batches$time, acrophase = 8, error_sd = 0.3)$value
two_batches$value <- two_batches$value + ifelse(two_batches$batch == "B", 6, 0)

y <- matrix(two_batches$value, nrow = 1)
c(
  without_batch = run_cosinor(y, two_batches$time)$P.Value,
  with_batch = run_cosinor(y, two_batches$time, batch = two_batches$batch)$P.Value
)
#> without_batch    with_batch 
#>  2.754269e-01  6.289626e-19

ggplot(two_batches, aes(x = time, y = value, colour = batch)) +
  geom_point() +
  scale_x_continuous(breaks = unique(time)) +
  labs(x = "time [h]")
```

![Two batches with the same rhythm but different
baseline](circtools_files/figure-html/unnamed-chunk-6-1.png)

**RNA-seq.** For logCPMs use the limma-trend method, optionally with
sample weights. As
[`run_cosinor()`](https://atpoint.github.io/circtools/reference/run_cosinor.md)
is based on limma, all options of `lmFit()` and `eBayes()` are
available.

``` r

weights <- limma::arrayWeights(expression, design = make_design(time))
result <- run_cosinor(
  expression, time,
  lmFit_args = list(weights = weights), eBayes_args = list(trend = TRUE)
)
```

### `run_circa_single()`: rhythmic genes with circacompare

The [circacompare](https://cran.r-project.org/package=circacompare)
package fits the cosinor curve by nonlinear regression, one gene at a
time.
[`run_circa_single()`](https://atpoint.github.io/circtools/reference/run_circa_single.md)
runs its function `circa_single()` on all genes and returns one table,
including confidence intervals. circacompare is optional and must be
installed separately.

``` r

circa <- run_circa_single(expression[1:20, ], time)
head(circa, 3)
#>          id      P.Value    adj.P.Val acrophase acrophase_lower acrophase_upper
#> gene1 gene1 4.074976e-09 8.149952e-08  6.480280        5.651218        7.309342
#> gene2 gene2 1.192775e-06 1.777116e-06  8.400457        7.218527        9.582387
#> gene3 gene3 9.221239e-08 4.610620e-07 14.175755       13.175773       15.175738
#>       amplitude amplitude_lower amplitude_upper    mesor mesor_lower
#> gene1 1.1249433       0.8807768        1.369110 8.056657    7.884005
#> gene2 0.8938005       0.6172332        1.170368 7.845482    7.649919
#> gene3 1.2775204       0.9430722        1.611969 7.980706    7.744215
#>       mesor_upper   sinphase   cosphase
#> gene1    8.229308  1.1160624 -0.1410746
#> gene2    8.041044  0.7230369 -0.5254492
#> gene3    8.217196 -0.6889730 -1.0758135
```

Fitting every gene on its own is slow. With BiocParallel, which is
optional as well, it runs on several cores:

``` r

# On Windows use SnowParam() rather than MulticoreParam()
circa <- run_circa_single(expression, time, BPPARAM = BiocParallel::MulticoreParam(workers = 4))
```

### `make_design()`: use the cosinor model in other functions

The design matrix is necessary if another function asks for it, as
`arrayWeights()` above, or
[`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html) and
`edgeR::filterByExpr()`.

``` r

make_design(time = c(1, 7, 13, 19))
#>   (Intercept)   sinphase   cosphase
#> 1           1  0.2588190  0.9659258
#> 2           1  0.9659258 -0.2588190
#> 3           1 -0.2588190 -0.9659258
#> 4           1 -0.9659258  0.2588190
#> attr(,"assign")
#> [1] 0 1 2

# With batches
colnames(make_design(time = rep(c(1, 7, 13, 19), 2), batch = rep(c("A", "B"), each = 4)))
#> [1] "(Intercept)" "sinphase"    "cosphase"    "batchB"
```

It also detects experiments that cannot be analyzed. Two timepoints 12h
apart do not define a rhythm:

``` r

make_design(time = c(1, 1, 13, 13))
#> Error in `make_design()`:
#> ! design is not full rank, either there are too few different timepoints or batch and time are confounded
```

### `cosinor_power()`: how many replicates are necessary?

For log2 data, a 1.5-fold change between peak and trough is an amplitude
of `log2(1.5) / 2`. How many replicates per timepoint detect this with
80% power, if the standard deviation is 0.4?

``` r

p <- cosinor_power(time = seq(1, 21, by = 4), n = 1:15, amplitude = log2(1.5) / 2, sd = 0.4)
p[p$power >= 0.8, ][1, ]
#>   n n_total     power
#> 7 7      42 0.8306176
```

The amplitude has a strong influence. This is the same calculation for
several fold changes:

``` r

power <- lapply(c(1.25, 1.5, 2), function(fc) {
  p <- cosinor_power(time = seq(1, 21, by = 4), n = 1:20, amplitude = log2(fc) / 2, sd = 0.4)
  data.frame(p, fold_change = paste0(fc, "-fold"))
})
power <- do.call(rbind, power)

ggplot(power, aes(x = n, y = power, colour = fold_change)) +
  geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.8) +
  labs(x = "replicates per timepoint", colour = "peak vs trough")
```

![Power against replicates for three fold
changes](circtools_files/figure-html/unnamed-chunk-13-1.png)

**Options.** If many genes are tested, the cutoff for each gene must be
stricter, which costs power:

``` r

alphas <- c("0.05" = 0.05, "0.01" = 0.01, "0.001" = 0.001)
sapply(alphas, function(a) {
  cosinor_power(seq(1, 21, by = 4), n = 7, amplitude = log2(1.5) / 2, sd = 0.4, alpha = a)$power
})
#>      0.05      0.01     0.001 
#> 0.8306176 0.6124026 0.3073227
```

The choice of timepoints matters as well. Sampling only during the first
half of the day wastes most of the samples, because rhythms with certain
acrophases are then almost invisible:

``` r

designs <- list(around_the_clock = seq(1, 21, by = 4), first_half_only = seq(1, 11, by = 2))
t(sapply(designs, cosinor_power, n = 5, amplitude = 0.5, sd = 0.4))
#>                  n n_total power    
#> around_the_clock 5 30      0.9884347
#> first_half_only  5 30      0.3764199
```

## Curves

### `geom_circular_smooth()`: the right curve in a ggplot

Curves from
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
do not know that 24h continues at 0h. Even a cyclic spline (`bs = "cc"`)
has a trap: without further settings it closes the circle at the *first
and last sampled timepoint*. If samples were taken from 1h to 21h it
forces both to have the same value.
[`geom_circular_smooth()`](https://atpoint.github.io/circtools/reference/geom_circular_smooth.md)
closes the circle at 24h.

``` r

d <- make_data(time, amplitude = 1, acrophase = 3, error_sd = 0.15)

methods <- c("geom_smooth()", "geom_circular_smooth()")
methods <- factor(methods, methods)

ggplot(d, aes(x = time, y = value)) +
  geom_point(colour = "grey50") +
  geom_smooth(
    aes(colour = methods[1]), method = "gam", formula = y ~ s(x, bs = "cc", k = 6), se = FALSE
  ) +
  geom_circular_smooth(aes(colour = methods[2]), se = FALSE) +
  colours_compare +
  scale_x_continuous(limits = c(0, 24), breaks = unique(time)) +
  labs(x = "time [h]", colour = NULL)
```

![Cyclic spline from geom_smooth misses the data, geom_circular_smooth
follows them](circtools_files/figure-html/unnamed-chunk-16-1.png)

There are three methods. The cosinor is always a symmetric wave. GAM and
loess adapt to the data, which is the better choice if the purpose of
the plot is to show what the data look like. Here is a gene with a
short, sharp peak:

``` r

time_2h <- rep(seq(0, 22, by = 2), each = 4)
sharp <- data.frame(time = time_2h)
sharp$value <- 3 * exp(-circular_distance(sharp$time, 23)^2 / 8) + rnorm(nrow(sharp), sd = 0.3)

methods <- c("gam", "loess", "cosinor")
curves <- lapply(methods, function(m) {
  data.frame(circular_smooth(sharp$time, sharp$value, method = m, span = 0.4), method = m)
})
curves <- do.call(rbind, curves)
curves$method <- factor(curves$method, methods)

ggplot(sharp, aes(x = time, y = value)) +
  geom_point(size = 0.8, colour = "grey50") +
  geom_ribbon(data = curves, aes(ymin = lower, ymax = upper), alpha = 0.2) +
  geom_line(data = curves, colour = "#257de0", linewidth = 0.8) +
  facet_wrap(~method) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "time [h]")
```

![Three panels with the same data and GAM, loess and cosinor
curves](circtools_files/figure-html/unnamed-chunk-17-1.png)

Colours, groups and facets work as usual. Note the factor: without it
the groups are sorted by alphabet and the evening comes before the
morning.

``` r

genes <- rbind(
  data.frame(gene = "morning gene", make_data(time, acrophase = 1, error_sd = 0.3)),
  data.frame(gene = "evening gene", make_data(time, acrophase = 13, error_sd = 0.3))
)
genes$gene <- factor(genes$gene, c("morning gene", "evening gene"))

ggplot(genes, aes(x = time, y = value, colour = gene)) +
  geom_point() +
  geom_circular_smooth() +
  scale_colour_manual(values = c("morning gene" = "orange", "evening gene" = "dodgerblue3")) +
  scale_x_continuous(limits = c(0, 24), breaks = unique(time)) +
  labs(x = "time [h]", colour = NULL)
```

![Two genes with opposite rhythm and a curve for
each](circtools_files/figure-html/unnamed-chunk-18-1.png)

**Options.** `span`, `k`, `bs` and `level` are arguments of the
function. Everything else that `gam()` or
[`loess()`](https://rdrr.io/r/stats/loess.html) understand goes into
`method.args`, as in
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html).
Here `family = "symmetric"` makes loess robust, so that it ignores the
two outlier samples:

``` r

d <- make_data(rep(seq(0, 22, by = 2), each = 4), acrophase = 6, error_sd = 0.2)
d$value[c(37, 38)] <- 5
type <- factor(c("ordinary", "robust"))

ggplot(d, aes(x = time, y = value)) +
  geom_point(size = 0.8, colour = "grey50") +
  geom_circular_smooth(aes(colour = type[1]), method = "loess", span = 0.5, se = FALSE) +
  geom_circular_smooth(
    aes(colour = type[2]), method = "loess", span = 0.5, se = FALSE,
    method.args = list(family = "symmetric")
  ) +
  colours_compare +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "time [h]", colour = "loess")
```

![Ordinary loess is pulled up by outliers, robust loess is
not](circtools_files/figure-html/unnamed-chunk-19-1.png)

### `circular_smooth()`: the numbers behind the curve

This is the function that does the work for
[`geom_circular_smooth()`](https://atpoint.github.io/circtools/reference/geom_circular_smooth.md).
Use it to calculate with the curve, for example to find the peak and
trough without assuming a cosine shape, or for a custom plot as in the
three panels above.

``` r

fit <- circular_smooth(sharp$time, sharp$value, method = "gam")
head(fit, 3)
#>       time    value    lower    upper
#> 1 0.000000 2.587148 2.287438 2.886857
#> 2 0.120603 2.527750 2.228975 2.826524
#> 3 0.241206 2.461418 2.165271 2.757566

c(peak = fit$time[which.max(fit$value)], trough = fit$time[which.min(fit$value)])
#>      peak    trough 
#> 23.035176  5.065327
```

**How it works.** An ordinary smoother has no data before 0h and after
22h, so nothing guides the curve at the edges. The solution is to copy
the data to the front and to the rear. The edges of the day are then in
the middle of the data. The curve is fitted through all three copies,
and only the part between the dashed lines is returned:

``` r

copies <- rbind(
  data.frame(time = sharp$time - 24, value = sharp$value, data = "copy"),
  data.frame(time = sharp$time, value = sharp$value, data = "original"),
  data.frame(time = sharp$time + 24, value = sharp$value, data = "copy")
)
copies$data <- factor(copies$data, c("original", "copy"))

ggplot(copies, aes(x = time, y = value)) +
  geom_vline(xintercept = c(0, 24), linetype = "dashed") +
  geom_point(aes(colour = data), size = 0.8) +
  geom_smooth(
    method = "loess", formula = y ~ x, span = 0.4 / 3, n = 400, se = FALSE, colour = "black"
  ) +
  scale_colour_manual(values = c("#257de0", "grey70")) +
  scale_x_continuous(breaks = seq(-24, 48, 12)) +
  labs(x = "time [h]")
```

![Data and their copies before and after, with a smooth curve through
all of them](circtools_files/figure-html/unnamed-chunk-21-1.png)

This is done for loess. The default GAM uses a cyclic spline, which is
periodic by itself and needs no copies.

**Options for loess.** `span` is the fraction of the day that is used
for the fit at each point of the curve. A small value follows every
detail and also the noise, a large one is smooth but flattens the peak:

``` r

spans <- lapply(c(0.3, 0.6, 1), function(s) {
  fit <- circular_smooth(sharp$time, sharp$value, method = "loess", span = s)
  data.frame(fit, span = factor(s))
})
spans <- do.call(rbind, spans)

ggplot(sharp, aes(x = time, y = value)) +
  geom_point(size = 0.8, colour = "grey50") +
  geom_line(data = spans, aes(colour = span), linewidth = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "time [h]")
```

![Loess with three different
spans](circtools_files/figure-html/unnamed-chunk-22-1.png)

**Options for GAM.** `k` is the upper limit for the flexibility. Below
this limit the GAM finds out by itself how wiggly the curve has to be.
So a `k` that is too small makes the curve wrong, while a larger one
changes little. `gamma` is an option of
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) that asks for a
smoother curve:

``` r

fits <- list(
  "k = 4" = circular_smooth(sharp$time, sharp$value, k = 4),
  "k = 10 (default)" = circular_smooth(sharp$time, sharp$value, k = 10),
  "k = 10, gamma = 5" = circular_smooth(sharp$time, sharp$value, k = 10, gamma = 5)
)
options_gam <- do.call(rbind, fits)
options_gam$option <- factor(rep(names(fits), each = 200), names(fits))

ggplot(sharp, aes(x = time, y = value)) +
  geom_point(size = 0.8, colour = "grey50") +
  geom_line(data = options_gam, aes(colour = option), linewidth = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "time [h]", colour = NULL)
```

![GAM with different k and
gamma](circtools_files/figure-html/unnamed-chunk-23-1.png)

### `cosinor_curve()`: the theoretical curve from the parameters

If amplitude, acrophase and mesor are known, no data are necessary to
draw the curve. A typical use is a table with results where the original
data are not at hand.

``` r

rhythm <- c("reference", "larger amplitude", "later acrophase and higher mesor")

theory <- cosinor_curve(
  amplitude = c(1, 2, 1), acrophase = c(6, 6, 18), mesor = c(5, 5, 8), id = factor(rhythm, rhythm)
)

ggplot(theory, aes(x = time, y = value, colour = id)) +
  geom_line(linewidth = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "time [h]", colour = NULL)
```

![Three theoretical cosinor
curves](circtools_files/figure-html/unnamed-chunk-24-1.png)

It also takes the sine and cosine coefficients, so the output of
[`run_cosinor()`](https://atpoint.github.io/circtools/reference/run_cosinor.md)
can be used directly. We sort the genes by acrophase, so that the peak
moves from left to right:

``` r

top <- head(result[order(result$P.Value), ], 3)
top <- top[order(top$acrophase), ]
label <- paste0(top$id, ", peak at ", round(top$acrophase, 1), "h")
label <- factor(label, label)

fitted <- cosinor_curve(
  sinphase = top$sinphase, cosphase = top$cosphase, mesor = top$mesor, id = label
)
points <- data.frame(
  id = rep(label, each = length(time)), time = time, value = c(t(expression[top$id, ]))
)

ggplot(points, aes(x = time, y = value)) +
  geom_point(size = 0.8, colour = "grey50") +
  geom_line(data = fitted, colour = "#257de0", linewidth = 0.8) +
  facet_wrap(~id) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "time [h]")
```

![Data and fitted cosinor curves for the three most significant
genes](circtools_files/figure-html/unnamed-chunk-25-1.png)

## Compare and select timepoints

### `circular_distance()`: how far apart, and in which direction?

``` r

# 1h is two hours later than 23h. Simple subtraction gives -22.
1 - 23
#> [1] -22
circular_distance(x = 1, y = 23)
#> [1] 2

# 15h is five hours earlier than 20h
circular_distance(x = 15, y = 20)
#> [1] -5
```

It is vectorized, so it can be used to compare the acrophases of many
genes between two conditions. In this example all genes shift by 3h.
Simple subtraction makes it look as if some genes shifted by 21h in the
other direction.

``` r

control <- runif(300, 0, 24)
treated <- (control + 3 + rnorm(300, sd = 0.5)) %% 24

differences <- rbind(
  data.frame(method = "subtraction", difference = treated - control),
  data.frame(method = "circular_distance()", difference = circular_distance(treated, control))
)
differences$method <- factor(differences$method, c("subtraction", "circular_distance()"))

ggplot(differences, aes(x = difference)) +
  geom_histogram(binwidth = 1, fill = "#257de0") +
  facet_wrap(~method) +
  scale_x_continuous(breaks = seq(-24, 24, 6)) +
  labs(x = "acrophase difference [h]", y = "genes")
```

![Histogram of phase differences, by subtraction and by
circular_distance](circtools_files/figure-html/unnamed-chunk-27-1.png)

### `circular_distance_reference()`: the closest reference

The distance without direction from one value to many others. For
example, at which sampled timepoint should a gene with an acrophase of
23.5 have its highest expression?

``` r

timepoints <- c(1, 5, 9, 13, 17, 21)
d <- circular_distance_reference(query = 23.5, reference = timepoints)
d
#> [1]  1.5  5.5  9.5 10.5  6.5  2.5
timepoints[which.min(d)]
#> [1] 1

# Without respecting the circle we would have picked 21
timepoints[which.min(abs(timepoints - 23.5))]
#> [1] 21
```

### `circular_intersect()`: is it inside of the window?

We define “morning” as 23h to 5h. Is a gene with an acrophase of 1h a
morning gene?

``` r

circular_intersect(query = 1, window = c(23, 5))
#> [1] TRUE
```

The usual comparison fails, because no number is larger than 23 and
smaller than 5 at the same time:

``` r

1 >= 23 & 1 < 5
#> [1] FALSE
```

The start of the window is included and the end is not, so neighbouring
windows never share a gene. Like all functions here it takes many values
at once:

``` r

acrophases <- c(geneA = 22, geneB = 23, geneC = 1, geneD = 5, geneE = 12)
is_morning <- circular_intersect(acrophases, window = c(23, 5))
names(acrophases)[is_morning]
#> [1] "geneB" "geneC"
```

**How it works.** The clock is turned so that the window opens at 0.
What remains is a simple question: is the time since opening smaller
than the width of the window? For 23 to 5 the width is 6h:

``` r

since_opening <- circular_shift(acrophases, origin = 23)
since_opening
#> geneA geneB geneC geneD geneE 
#>    23     0     2     6    13
since_opening < 6
#> geneA geneB geneC geneD geneE 
#> FALSE  TRUE  TRUE FALSE FALSE
```

### `circular_windows()`: sliding windows around the clock

Creates windows that cover the day, including those that cross midnight.

``` r

circular_windows(width = 6, start = 23)
#>   window start end center
#> 1   23-5    23   5      2
#> 2   5-11     5  11      8
#> 3  11-17    11  17     14
#> 4  17-23    17  23     20
```

**Options.** `step` is the distance between two windows, `start` is
where the first one begins. With a `step` smaller than the width the
windows overlap and the result is smoother, but each gene is counted
several times:

``` r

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
```

Together with
[`circular_intersect()`](https://atpoint.github.io/circtools/reference/circular_intersect.md)
we can then walk around the clock, for example to run an enrichment
analysis per window. Here we simply count significant genes:

``` r

significant <- result[result$adj.P.Val < 0.05, ]
windows <- circular_windows(width = 4, step = 2, start = 18)

windows$genes <- sapply(seq_len(nrow(windows)), function(i) {
  sum(circular_intersect(significant$acrophase, c(windows$start[i], windows$end[i])))
})
windows$window <- factor(windows$window, windows$window)

ggplot(windows, aes(x = window, y = genes)) +
  geom_col(width = 0.7, fill = "#257de0") +
  labs(x = "4h window, moved by 2h")
```

![Number of genes per sliding
window](circtools_files/figure-html/unnamed-chunk-35-1.png)

## Summarize acrophases

For this section we use a typical situation: a large group of genes that
peaks around midnight, and a smaller one in the early afternoon.

``` r

acrophases <- c(rnorm(600, mean = 0, sd = 2), rnorm(300, mean = 14, sd = 2)) %% 24
group <- factor(rep(c("midnight", "afternoon"), c(600, 300)), c("midnight", "afternoon"))
```

### `circular_mean()`: the average time

``` r

# The average of 23h and 1h is midnight, not noon
mean(c(23, 1))
#> [1] 12
circular_mean(c(23, 1))
#> [1] 0
```

**How it works.** Every gene is an arrow from the center of a clock to
its acrophase. The arrows are averaged, and the direction of the average
arrow is the circular mean. The ordinary mean of the group around
midnight is far away from every single gene. Each point is one gene, and
the distance to the center has no meaning.

``` r

midnight_group <- acrophases[group == "midnight"]
means <- data.frame(
  time = c(mean(midnight_group), circular_mean(midnight_group)),
  mean = factor(c("mean()", "circular_mean()"), c("mean()", "circular_mean()"))
)

ggplot(data.frame(time = midnight_group), aes(x = time)) +
  geom_point(aes(y = runif(600, 0.8, 1)), size = 0.3, colour = "grey60") +
  geom_segment(data = means, aes(xend = time, y = 0, yend = 0.75, colour = mean), linewidth = 1) +
  colours_compare +
  coord_polar() +
  scale_x_continuous(limits = c(0, 24), breaks = seq(0, 21, 3)) +
  scale_y_continuous(limits = c(0, 1), breaks = NULL) +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme(axis.line = element_blank())
```

![Clock plot with genes around midnight, the ordinary mean points to
noon](circtools_files/figure-html/unnamed-chunk-38-1.png)

Weights give more influence to some values, for example to genes with a
large amplitude:

``` r

circular_mean(c(22, 23, 1, 3), weights = c(0.2, 0.2, 1, 2))
#> [1] 1.932102
```

If there is no common direction the result is `NA` rather than a
meaningless number:

``` r

circular_mean(c(0, 12))
#> [1] NA
```

### `circular_variance()`: do the genes agree on a time?

The value is between 0 (all the same) and 1 (no common direction). The
ordinary variance would report a huge spread for the group around
midnight, just because it is cut in two.

``` r

# The same spread, once around midnight and once around noon
noon_group <- (midnight_group + 12) %% 24

c(midnight = var(midnight_group), noon = var(noon_group))
#>   midnight       noon 
#> 109.360732   4.014658
c(midnight = circular_variance(midnight_group), noon = circular_variance(noon_group))
#>  midnight      noon 
#> 0.1284685 0.1284685
```

**How it works.** It is one minus the length of the average arrow from
above. If all genes agree, the average arrow has the full length of 1
and the variance is 0. If the genes point in all directions, the arrows
cancel each other out, the average arrow is short, and the variance is
close to 1. So it can be used to rank groups by how synchronous they
are:

``` r

groups <- list(
  synchronous = rnorm(200, 23, 1) %% 24,
  loose = rnorm(200, 23, 4) %% 24,
  random = runif(200, 0, 24)
)
sapply(groups, circular_variance)
#> synchronous       loose      random 
#>  0.03154767  0.43257704  0.94031733
```

### `circular_density()`: the distribution of acrophases

An ordinary density drops at both ends of the day, exactly where most of
the genes are. The circular one does not.

``` r

ordinary <- density(acrophases, bw = 0.5, from = 0, to = 24)
densities <- rbind(
  data.frame(time = ordinary$x, density = ordinary$y, method = "density()"),
  data.frame(circular_density(acrophases), method = "circular_density()")
)
densities$method <- factor(densities$method, c("density()", "circular_density()"))

ggplot(densities, aes(x = time, y = density, colour = method)) +
  geom_line(linewidth = 0.8) +
  colours_compare +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "acrophase [h]", colour = NULL)
```

![Ordinary density drops at 0 and 24, circular density does
not](circtools_files/figure-html/unnamed-chunk-43-1.png)

**How it works.** A density puts a small bell curve on every value and
adds them up. For a gene at 23.9 half of the bell is after midnight and
gets lost. As for the smooth curves, the data are therefore copied to
the front and rear. The density is calculated for all copies, and the
part between the dashed lines is returned, scaled to an area of 1:

``` r

copies <- data.frame(
  time = c(acrophases - 24, acrophases, acrophases + 24),
  data = factor(rep(c("copy", "original", "copy"), each = 900), c("original", "copy"))
)

ggplot(copies, aes(x = time)) +
  geom_histogram(
    aes(y = after_stat(count / sum(count)), fill = data), breaks = seq(-24, 48, 1)
  ) +
  geom_density(bw = 0.5) +
  geom_vline(xintercept = c(0, 24), linetype = "dashed") +
  scale_fill_manual(values = c("#257de0", "grey80")) +
  scale_x_continuous(breaks = seq(-24, 48, 12)) +
  labs(x = "acrophase [h]", y = "density")
```

![Histogram of the data and their copies with a density
curve](circtools_files/figure-html/unnamed-chunk-44-1.png)

**Options.** The bandwidth `bw` is the width of the bells in hours and
the most important option. If it is too small the curve shows noise, if
it is too large the groups melt together:

``` r

bandwidths <- lapply(c(0.2, 1, 4), function(bw) {
  data.frame(circular_density(acrophases, density_args = list(bw = bw)), bw = factor(bw))
})

ggplot(do.call(rbind, bandwidths), aes(x = time, y = density, colour = bw)) +
  geom_line(linewidth = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "acrophase [h]", colour = "bw [h]")
```

![Density with three
bandwidths](circtools_files/figure-html/unnamed-chunk-45-1.png)

Weights can be used to ask not only where most genes are, but where the
strong rhythms are. Here the smaller afternoon group has larger
amplitudes:

``` r

amplitudes <- ifelse(group == "midnight", runif(900, 0.2, 0.6), runif(900, 1, 2))

unweighted <- circular_density(acrophases, density_args = list(bw = 1))
weighted <- circular_density(acrophases, weights = amplitudes, density_args = list(bw = 1))
densities <- rbind(
  data.frame(unweighted, weights = "none"), data.frame(weighted, weights = "amplitude")
)
densities$weights <- factor(densities$weights, c("none", "amplitude"))

ggplot(densities, aes(x = time, y = density, colour = weights)) +
  geom_line(linewidth = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "acrophase [h]")
```

![Density with and without amplitude
weights](circtools_files/figure-html/unnamed-chunk-46-1.png)

To have midnight in the center rather than at the edge use `from` and
`to`:

``` r

d <- circular_density(acrophases, from = -12, to = 12)

ggplot(d, aes(x = time, y = density)) +
  geom_area(alpha = 0.2, fill = "#257de0") +
  geom_line(colour = "#257de0", linewidth = 0.8) +
  scale_x_continuous(breaks = seq(-12, 12, 6), labels = c(12, 18, 0, 6, 12)) +
  labs(x = "acrophase [h]")
```

![Density from -12 to 12 with midnight in the
center](circtools_files/figure-html/unnamed-chunk-47-1.png)

### `circular_peaks()`: let the data define the windows

Finds the peaks of a density, also if one is right at midnight, and puts
a window around each. This defines “midnight genes” and “afternoon
genes” without choosing the time windows by hand.

``` r

d <- circular_density(acrophases, density_args = list(bw = 1))
peaks <- circular_peaks(d$time, d$density, n = 2, width = 6)
rownames(peaks) <- c("midnight", "afternoon")
peaks
#>                 time      value    start       end
#> midnight   0.3757339 0.11952022 21.37573  3.375734
#> afternoon 13.7142857 0.05500545 10.71429 16.714286

# Select the genes in each window
gene_sets <- sapply(rownames(peaks), function(i) {
  which(circular_intersect(acrophases, c(peaks[i, "start"], peaks[i, "end"])))
}, simplify = FALSE)
lengths(gene_sets)
#>  midnight afternoon 
#>       519       252
```

``` r

windows <- circular_rect(peaks$start, peaks$end)
windows$genes <- factor(rownames(peaks)[windows$window], rownames(peaks))

ggplot(d, aes(x = time, y = density)) +
  geom_rect(
    data = windows, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = genes),
    inherit.aes = FALSE, alpha = 0.25
  ) +
  geom_line(linewidth = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(x = "acrophase [h]")
```

![Density with the windows around the two peaks
shaded](circtools_files/figure-html/unnamed-chunk-49-1.png)

**How it works.** A peak is a point that is higher than its neighbours.
The curve is treated as a ring, so the last point before 24h and the
first one after 0h are neighbours. There is no test whether a peak is
meaningful, so the curve decides on the result. A density with a small
bandwidth has many peaks:

``` r

sapply(c("0.1" = 0.1, "0.5" = 0.5, "1" = 1), function(bw) {
  d <- circular_density(acrophases, density_args = list(bw = bw))
  nrow(circular_peaks(d$time, d$density))
})
#> 0.1 0.5   1 
#>  45   2   2
```

**Options.** Use `n` to get only the highest peaks, and `width` to
define how much around each peak is included:

``` r

circular_peaks(d$time, d$density, n = 1, width = 4)
#>        time     value    start      end
#> 1 0.3757339 0.1195202 22.37573 2.375734
circular_peaks(d$time, d$density, n = 1, width = 8)
#>        time     value    start      end
#> 1 0.3757339 0.1195202 20.37573 4.375734
```

It works for any periodic curve. How many peaks per day does this gene
have?

``` r

twice <- data.frame(time = time_2h)
twice$value <- make_data(time_2h, period = 12, acrophase = 4, error_sd = 0.3)$value

fit <- circular_smooth(twice$time, twice$value)
circular_peaks(fit$time, fit$value)
#>        time     value
#> 1 15.798995 1.0881704
#> 2  3.497487 0.9043166
```

## Plots that do not cut through the night

### `circular_shift()`: start the day at another time

**How it works.** The new value is the time that has passed since
`origin`. If the day starts at 7, then 8 becomes 1, and 1 in the night
becomes 18. Nothing else changes, all distances stay the same:

``` r

circular_shift(c(7, 8, 23, 1), origin = 7)
#> [1]  0  1 16 18
```

A plot from 0 to 24 tears the group around midnight apart.
[`circular_shift()`](https://atpoint.github.io/circtools/reference/circular_shift.md)
moves the cut to a place where nothing happens. Shift the data and the
axis breaks, and label the breaks with the original times.

``` r

genes <- data.frame(acrophase = acrophases, amplitude = amplitudes, group = group)
breaks <- seq(0, 18, by = 6)
larger_legend <- guides(colour = guide_legend(override.aes = list(size = 2)))

ggplot(genes, aes(x = acrophase, y = amplitude, colour = group)) +
  geom_point(size = 0.4) +
  scale_x_continuous(limits = c(0, 24), breaks = breaks) +
  labs(x = "acrophase [h]") +
  ggtitle("day starts at 0") +
  larger_legend
```

![The midnight group is torn apart, and in one piece after
shifting](circtools_files/figure-html/unnamed-chunk-54-1.png)

``` r


ggplot(genes, aes(x = circular_shift(acrophase, 7), y = amplitude, colour = group)) +
  geom_point(size = 0.4) +
  scale_x_continuous(limits = c(0, 24), breaks = circular_shift(breaks, 7), labels = breaks) +
  labs(x = "acrophase [h]") +
  ggtitle("day starts at 7") +
  larger_legend
```

![The midnight group is torn apart, and in one piece after
shifting](circtools_files/figure-html/unnamed-chunk-54-2.png)

It is also useful for sorting, for example to have the rows of a heatmap
begin with the evening genes:

``` r

x <- c(geneA = 3, geneB = 23, geneC = 13, geneD = 19)
sort(x)
#> geneA geneC geneD geneB 
#>     3    13    19    23
x[order(circular_shift(x, 18))]
#> geneD geneB geneA geneC 
#>    19    23     3    13
```

### `circular_rect()`: shade the night

Returns the coordinates for
[`geom_rect()`](https://ggplot2.tidyverse.org/reference/geom_tile.html).
A window that runs over the edge of the plot is split in two.

**How it works.** First the start of the window is translated to its
position in the plot. If start plus length is still inside of the plot,
one rectangle is sufficient. If not, the first rectangle ends at the
right edge and the second one continues at the left edge. Whether a
split is necessary depends on `origin`:

``` r

circular_rect(from = 23, to = 5)
#>   window xmin xmax
#> 1      1   23   24
#> 2      1    0    5
circular_rect(from = 23, to = 5, origin = 18)
#>   window xmin xmax
#> 1      1    5   11
```

**Options.** This is the same window from 23 to 5 in plots that start at
different times:

``` r

origins <- c(0, 2, 18)
rects <- lapply(origins, function(o) {
  data.frame(circular_rect(from = 23, to = 5, origin = o), origin = paste("origin =", o))
})
rects <- do.call(rbind, rects)
rects$origin <- factor(rects$origin, paste("origin =", origins))

labels <- expand.grid(time = seq(0, 21, 3), origin = origins)
labels$x <- (labels$time - labels$origin) %% 24
labels$origin <- factor(paste("origin =", labels$origin), levels(rects$origin))

ggplot(rects) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1), fill = "#257de0", alpha = 0.4) +
  geom_text(data = labels, aes(x = x, y = -0.15, label = time), size = 3) +
  facet_wrap(~origin) +
  scale_x_continuous(limits = c(-0.5, 24.5), breaks = NULL) +
  scale_y_continuous(breaks = NULL) +
  labs(x = "time [h]", y = NULL)
```

![The same window in plots with three different
origins](circtools_files/figure-html/unnamed-chunk-57-1.png)

Together with
[`circular_shift()`](https://atpoint.github.io/circtools/reference/circular_shift.md)
and
[`geom_circular_smooth()`](https://atpoint.github.io/circtools/reference/geom_circular_smooth.md).
The same `origin` is used for data, breaks and the shaded night:

``` r

d <- make_data(time, acrophase = 23, mesor = 6, error_sd = 0.2)
origin <- 12

ggplot(d, aes(x = circular_shift(time, origin), y = value)) +
  geom_rect(
    data = circular_rect(from = 12, to = 24, origin = origin),
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, alpha = 0.12
  ) +
  geom_point() +
  geom_circular_smooth() +
  scale_x_continuous(breaks = circular_shift(unique(time), origin), labels = unique(time)) +
  labs(x = "time [h]")
```

![A gene peaking at 23h with the day starting at noon and the night
shaded](circtools_files/figure-html/unnamed-chunk-58-1.png)

## Helpers

### `make_data()`: simulate time courses

Useful to test an analysis on data where the truth is known, as in this
document.

``` r

# The default has a little noise
make_data(time = c(0, 6, 12, 18), amplitude = 2, acrophase = 6)
#>   time        value
#> 1    0 -0.043101786
#> 2    6  1.960380085
#> 3   12  0.006487566
#> 4   18 -1.904863305

# Without noise this is the exact model
make_data(time = c(0, 6, 12, 18), amplitude = 2, acrophase = 6, error_sd = 0)
#>   time         value
#> 1    0  1.224647e-16
#> 2    6  2.000000e+00
#> 3   12  1.224647e-16
#> 4   18 -2.000000e+00
```

How often do we call a gene rhythmic if there is no rhythm at all? By
definition, in 5% of cases at `P < 0.05`:

``` r

no_rhythm <- t(replicate(2000, make_data(time, amplitude = 0, error_sd = 1)$value))
mean(run_cosinor(no_rhythm, time)$P.Value < 0.05)
#> [1] 0.0475
```

### `rad2period()`: from angles to hours

Many functions return acrophases in radians, where a full circle is
`2 * pi`.

``` r

rad2period(c(0, pi / 2, pi))
#> [1]  0  6 12

# An ordinary regression with sine and cosine, where atan2() returns a negative angle
d <- make_data(time, acrophase = 21)
b <- coef(lm(value ~ sin(2 * pi * time / 24) + cos(2 * pi * time / 24), data = d))
angle <- atan2(b[[2]], b[[3]])
angle
#> [1] -0.8010416
rad2period(angle)
#> [1] 20.94025
```

## Other periods

Everything above works for other rhythms. December and January are
neighbours as well:

``` r

months <- c(11, 12, 1, 2)
mean(months)
#> [1] 6.5
circular_mean(months, period = 12)
#> [1] 0.5
circular_distance(x = 1, y = 11, period = 12)
#> [1] 2
circular_intersect(query = c(1, 6, 12), window = c(11, 3), period = 12)
#> [1]  TRUE FALSE  TRUE
```

## Session info

``` r

sessionInfo()
#> R version 4.5.2 (2025-10-31)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 24.04.3 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
#>  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
#>  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: Etc/UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] circtools_0.2.0 ggplot2_4.0.5  
#> 
#> loaded via a namespace (and not attached):
#>  [1] Matrix_1.7-4       gtable_0.3.6       limma_3.66.0       jsonlite_2.0.0    
#>  [5] compiler_4.5.2     jquerylib_0.1.4    splines_4.5.2      systemfonts_1.3.1 
#>  [9] scales_1.4.0       textshaping_1.0.4  yaml_2.3.11        fastmap_1.2.0     
#> [13] statmod_1.5.3      lattice_0.22-7     R6_2.6.1           labeling_0.4.3    
#> [17] knitr_1.52         htmlwidgets_1.6.4  desc_1.4.3         pillar_1.11.1     
#> [21] bslib_0.9.0        RColorBrewer_1.1-3 rlang_1.1.6        cachem_1.1.0      
#> [25] xfun_0.54          fs_1.6.6           sass_0.4.10        S7_1.0.1          
#> [29] otel_0.2.0         cli_3.6.5          pkgdown_2.2.1      withr_3.0.2       
#> [33] mgcv_1.9-4         digest_0.6.39      grid_4.5.2         circacompare_0.2.0
#> [37] lifecycle_1.0.4    nlme_3.1-168       vctrs_0.6.5        evaluate_1.0.5    
#> [41] glue_1.8.0         farver_2.1.2       ragg_1.5.0         rmarkdown_2.32    
#> [45] tools_4.5.2        htmltools_0.5.8.1
```
