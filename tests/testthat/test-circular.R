test_that("circular_distance gives direction and shortest way", {
  expect_equal(circular_distance(1, 23), 2)
  expect_equal(circular_distance(23, 1), -2)
  expect_equal(circular_distance(15, 20), -5)
  expect_equal(circular_distance(c(22, 1, 5), 23), c(-1, 2, 6))
  expect_equal(circular_distance(c(22, 1), 23, absolute = TRUE), c(1, 2))
  expect_equal(circular_distance(1, 11, period = 12), 2)
  expect_equal(circular_distance(c(1, NA), 2), c(-1, NA))
})

test_that("circular_distance: half a period is positive in both directions", {
  expect_equal(circular_distance(12, 0), 12)
  expect_equal(circular_distance(0, 12), 12)
})

test_that("circular_distance works beyond one period", {
  # Version 0.1.3 returned -25
  expect_equal(circular_distance(50, 1), 1)
  expect_equal(circular_distance_reference(50, c(1, 2, 3)), c(1, 0, 1))
})

test_that("circular_distance checks the input", {
  expect_error(circular_distance("1", 2))
  expect_error(circular_distance(1:3, 1:2))
  expect_error(circular_distance(1, 2, period = 0))
  expect_error(circular_distance(1, 2, period = NA))
  expect_error(circular_distance_reference(1:2, 1))
})

test_that("circular_intersect includes the start but not the end", {
  expect_true(circular_intersect(1, c(23, 5)))
  expect_equal(circular_intersect(c(22, 23, 1, 5, NA), c(23, 5)), c(FALSE, TRUE, TRUE, FALSE, NA))
  expect_equal(circular_intersect(c(2, 3, 4), c(3, 4)), c(FALSE, TRUE, FALSE))
  # 24 and 25 are the same as 0 and 1
  expect_equal(circular_intersect(c(24, 25), c(0, 3)), c(TRUE, TRUE))
  expect_true(circular_intersect(1, c(22, 26)))
  # The entire day
  expect_true(all(circular_intersect(seq(0, 23.9, 0.1), c(0, 24))))
})

test_that("neighbouring windows cover every value exactly once", {
  x <- seq(0, 47.75, by = 0.25)
  w <- circular_windows(width = 6, start = 23)
  hits <- sapply(seq_len(nrow(w)), function(i) circular_intersect(x, c(w$start[i], w$end[i])))
  expect_true(all(rowSums(hits) == 1))
})

test_that("circular_intersect checks the input", {
  expect_error(circular_intersect("1", c(1, 2)))
  expect_error(circular_intersect(1, 1))
  expect_error(circular_intersect(1, c(1, 1)))
  expect_error(circular_intersect(1, c(0, 30)))
})

test_that("circular_mean and circular_variance work", {
  expect_equal(circular_mean(c(23, 1)), 0)
  expect_equal(circular_mean(c(10, 14)), 12)
  expect_equal(circular_mean(c(10, 14), weights = c(1, 0)), 10)
  expect_true(is.na(circular_mean(c(0, 12))))
  expect_true(is.na(circular_mean(c(1, NA))))
  expect_equal(circular_mean(c(1, NA), na.rm = TRUE), 1)
  expect_true(is.na(circular_mean(numeric(0))))
  expect_equal(circular_variance(c(3, 3, 3)), 0)
  expect_equal(circular_variance(c(0, 6, 12, 18)), 1)
  expect_equal(circular_variance(c(22, 1)), circular_variance(c(10, 13)))
  expect_error(circular_mean(1:3, weights = 1:2))
  expect_error(circular_mean(1:2, weights = c(1, -1)))
})

test_that("mean and variance agree with the circular package", {
  skip_if_not_installed("circular")
  set.seed(1)
  for (center in c(0, 7, 23)) {
    x <- rnorm(200, center, 3) %% 24
    y <- circular::circular(x, units = "hours", template = "clock24")
    expect_equal(circular_mean(x), as.numeric(circular::mean.circular(y)) %% 24)
    expect_equal(circular_variance(x), 1 - circular::rho.circular(y))
  }
})

test_that("circular_shift works and is reversible", {
  expect_equal(circular_shift(c(18, 23, 1, 24 + 18), 18), c(0, 5, 7, 0))
  x <- c(0, 5.5, 23)
  expect_equal(circular_shift(circular_shift(x, 7), -7), x)
  expect_error(circular_shift(1, 1:2))
})

test_that("circular_rect splits windows at the edge", {
  expect_equal(circular_rect(23, 5), data.frame(window = 1L, xmin = c(23, 0), xmax = c(24, 5)))
  expect_equal(circular_rect(23, 5, origin = 18), data.frame(window = 1L, xmin = 5, xmax = 11))
  expect_equal(circular_rect(12, 24), data.frame(window = 1L, xmin = 12, xmax = 24))
  expect_equal(circular_rect(0, 24), data.frame(window = 1L, xmin = 0, xmax = 24))
  expect_equal(circular_rect(c(23, 11), c(5, 17))$window, c(1, 1, 2))
  expect_error(circular_rect(1, 1))
  expect_error(circular_rect(0, 30), "longer")
  expect_error(circular_rect(NA, 5))
})

test_that("circular_windows works", {
  w <- circular_windows(width = 4, step = 2, start = 22)
  expect_equal(nrow(w), 12)
  expect_equal(w$start[1:3], c(22, 0, 2))
  expect_equal(w$end[1:3], c(2, 4, 6))
  expect_equal(w$center[1:3], c(0, 2, 4))
  expect_equal(w$window[1], "22-2")
  expect_error(circular_windows(width = 4, step = 5))
  expect_error(circular_windows(width = 24))
})

test_that("rad2period is vectorised and accepts negative angles", {
  expect_equal(rad2period(c(0, pi, 2 * pi, -pi / 2)), c(0, 12, 0, 18))
  expect_error(rad2period(1, period = -1))
  expect_error(rad2period("1"))
})
