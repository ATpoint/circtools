# Theoretical cosinor curves

Calculates the curve that belongs to the parameters of a cosinor model,
for example to draw the fit of
[`run_cosinor`](https://atpoint.github.io/circtools/reference/run_cosinor.md).
No data are necessary.

## Usage

``` r
cosinor_curve(
  amplitude = NULL,
  acrophase = NULL,
  sinphase = NULL,
  cosphase = NULL,
  mesor = 0,
  id = NULL,
  time = seq(0, period, length.out = 200),
  period = 24
)
```

## Arguments

- amplitude, acrophase:

  Amplitude and time of the peak.

- sinphase, cosphase:

  Alternatively, the sine and cosine coefficients of the model.

- mesor:

  The midline of the curve. The default 0 shows the rhythm relative to
  the midline.

- id:

  Optional names for the curves, default is 1, 2, 3 and so on.

- time:

  The timepoints at which to calculate the curve, default is 200 points
  over one period.

- period:

  The period, default 24.

## Value

A data.frame with the columns `id`, `time` and `value`.

## Details

Provide either `amplitude` and `acrophase`, or the model coefficients
`sinphase` and `cosphase`. For several curves at once, such as several
genes, provide vectors.

## See also

[`circular_smooth`](https://atpoint.github.io/circtools/reference/circular_smooth.md)
for more flexible curves through actual data.

## Examples

``` r
# From amplitude and acrophase
curve1 <- cosinor_curve(amplitude = 1, acrophase = 8, mesor = 5)
plot(curve1$time, curve1$value, type = "l")


# Two curves from model coefficients
curve2 <- cosinor_curve(sinphase = c(1, 0.5), cosphase = c(0, 0.5), id = c("gene1", "gene2"))
head(curve2)
#>      id      time        value
#> 1 gene1 0.0000000 6.123234e-17
#> 2 gene1 0.1206030 3.156855e-02
#> 3 gene1 0.2412060 6.310563e-02
#> 4 gene1 0.3618090 9.457981e-02
#> 5 gene1 0.4824121 1.259597e-01
#> 6 gene1 0.6030151 1.572140e-01

library(ggplot2)
ggplot(curve2, aes(x = time, y = value, colour = id)) +
  geom_line()
```
