area <- function(d) sum(diff(d$time) * (head(d$density, -1) + tail(d$density, -1)) / 2)

set.seed(1)
x <- rnorm(500, 0, 2) %% 24

test_that("the area under the density is 1", {
  # Version 0.1.3 returned 1/3
  expect_equal(area(circular_density(x)), 1, tolerance = 1e-3)
  expect_equal(area(circular_density(x, weights = runif(500))), 1, tolerance = 1e-3)
  expect_equal(area(circular_density(x, from = -12, to = 12)), 1, tolerance = 1e-3)
  expect_equal(area(circular_density(x / 2, to = 12)), 1, tolerance = 1e-3)
})

test_that("the density is the same at 0 and 24, and does not depend on the origin", {
  d <- circular_density(x)
  expect_equal(d$density[1], d$density[nrow(d)], tolerance = 1e-4)

  shifted <- circular_density(x, from = -12, to = 12)
  at <- c(-6, -1, 0, 3)
  expect_equal(
    approx(shifted$time, shifted$density, at)$y,
    approx(d$time, d$density, at %% 24)$y, tolerance = 1e-3
  )
})

test_that("the density agrees with the direct kernel sum", {
  d <- circular_density(x, density_args = list(bw = 1))
  direct <- sapply(d$time, function(i) mean(dnorm(circular_distance(x, i), sd = 1)))
  expect_equal(d$density, direct, tolerance = 1e-3)
})

test_that("weights are used", {
  d <- circular_density(c(6, 18), weights = c(3, 1))
  expect_equal(max(d$density[d$time < 12]) / max(d$density[d$time > 12]), 3, tolerance = 1e-2)
  expect_equal(circular_density(x), circular_density(x, weights = rep(2, 500)))
})

test_that("automatic bandwidths are calculated on the original data", {
  # The spread is the same at midnight and noon, so the bandwidth must be as well
  at_midnight <- circular_density(x, density_args = list(bw = "nrd0"))
  at_noon <- circular_density((x + 12) %% 24, density_args = list(bw = "nrd0"))
  expect_equal(max(at_midnight$density), max(at_noon$density), tolerance = 1e-3)
  manual <- circular_density(x, density_args = list(bw = stats::bw.nrd0(ifelse(x > 12, x - 24, x))))
  expect_equal(at_midnight$density, manual$density, tolerance = 1e-2)
})

test_that("circular_density checks the input", {
  expect_error(circular_density(LETTERS))
  expect_error(circular_density(c(1, NA)))
  expect_error(circular_density(x, to = -1))
  expect_error(circular_density(x, to = NA))
  expect_error(circular_density(x, density_args = 1))
  expect_error(circular_density(x, density_args = list(from = 1)))
  expect_error(circular_density(x, weights = 1:2))
  expect_error(circular_density(x, weights = rep(0, 500)))
})

test_that("circular_peaks finds peaks, including at midnight", {
  time <- seq(0, 24, by = 0.1)
  p <- circular_peaks(time, cos(2 * pi * time / 24), width = 6)
  expect_equal(p, data.frame(time = 0, value = 1, start = 21, end = 3))

  two <- circular_peaks(time, 2 * dnorm(time, 6) + dnorm(time, 18))
  expect_equal(two$time, c(6, 18))
  expect_equal(circular_peaks(time, 2 * dnorm(time, 6) + dnorm(time, 18), n = 1)$time, 6)
  expect_equal(nrow(circular_peaks(time, rep(1, length(time)))), 0)
  expect_error(circular_peaks(1:3, 1:2))
  expect_error(circular_peaks(0:48, 0:48))
})
