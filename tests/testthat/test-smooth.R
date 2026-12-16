zt <- rep(c(1, 5, 9, 13, 17, 21), each = 5)

test_that("all methods recover a cosine wave and close at 24h", {
  for (acrophase in c(0, 3, 9, 17)) {
    value <- make_data(zt, acrophase = acrophase, mesor = 5, error_sd = 0.01)$value
    fits <- list(
      gam = circular_smooth(zt, value),
      gam_copied = circular_smooth(zt, value, bs = "cs"),
      cosinor = circular_smooth(zt, value, method = "cosinor"),
      loess = circular_smooth(zt, value, method = "loess", span = 0.7)
    )
    for (i in names(fits)) {
      f <- fits[[i]]
      truth <- cosinor_curve(amplitude = 1, acrophase = acrophase, mesor = 5, time = f$time)$value
      # Loess flattens peaks with few timepoints
      expect_lt(max(abs(f$value - truth)), if (i == "loess") 0.25 else 0.06, label = i)
      expect_equal(f$value[1], f$value[nrow(f)], tolerance = 1e-3, label = i)
    }
  }
})

test_that("weights are used by all methods", {
  value <- make_data(zt, error_sd = 0.01)$value
  broken <- value
  broken[1] <- 20
  w <- c(1e-8, rep(1, length(zt) - 1))
  for (m in c("gam", "loess", "cosinor")) {
    weighted <- circular_smooth(zt, broken, m, weights = w)$value
    clean <- circular_smooth(zt, value, m)$value
    expect_lt(max(abs(weighted - clean)), 0.05)
  }
})

test_that("several days are folded, missing values removed, arguments passed on", {
  value <- make_data(zt, error_sd = 0.1)$value
  expect_equal(circular_smooth(zt + rep(c(0, 24), 15), value), circular_smooth(zt, value))
  expect_equal(circular_smooth(c(zt, 1), c(value, NA)), circular_smooth(zt, value))
  a <- circular_smooth(zt, value, "loess")
  b <- circular_smooth(zt, value, "loess", family = "symmetric")
  expect_false(isTRUE(all.equal(a$value, b$value)))
})

test_that("the confidence interval is optional", {
  value <- make_data(zt)$value
  for (m in c("gam", "loess", "cosinor")) {
    with_se <- circular_smooth(zt, value, m)
    without_se <- circular_smooth(zt, value, m, se = FALSE)
    expect_equal(without_se$value, with_se$value)
    expect_true(all(is.na(without_se$lower)))
    expect_true(all(with_se$lower < with_se$value))
  }
})

test_that("options change the curve", {
  value <- make_data(zt, error_sd = 0.3, use_seed = 1)$value
  curve <- function(...) circular_smooth(zt, value, ...)$value
  expect_false(isTRUE(all.equal(curve(k = 4), curve(k = 6))))
  expect_false(isTRUE(all.equal(curve(), curve(gamma = 5))))
  expect_false(isTRUE(all.equal(curve("loess", span = 0.7), curve("loess", span = 1))))
  expect_false(isTRUE(all.equal(curve("loess"), curve("loess", degree = 1))))
})

test_that("geom_circular_smooth passes method.args on", {
  skip_if_not_installed("ggplot2")
  d <- data.frame(time = zt, value = make_data(zt)$value)
  d$value[1] <- 10
  p <- ggplot2::ggplot(d, ggplot2::aes(time, value)) +
    geom_circular_smooth(
      method = "loess", span = 0.9, method.args = list(family = "symmetric")
    )
  robust <- circular_smooth(d$time, d$value, "loess", span = 0.9, family = "symmetric")
  ordinary <- circular_smooth(d$time, d$value, "loess", span = 0.9)
  expect_equal(ggplot2::layer_data(p)$y, robust$value)
  expect_false(isTRUE(all.equal(robust$value, ordinary$value)))
  expect_error(geom_circular_smooth(method.args = 1), "list")
})

test_that("the cosinor curve only needs three timepoints", {
  time <- rep(c(0, 8, 16), each = 3)
  expect_equal(nrow(circular_smooth(time, make_data(time)$value, "cosinor")), 200)
  expect_error(circular_smooth(time, make_data(time)$value, "gam"), "4 different")
})

test_that("circular_smooth checks the input", {
  expect_error(circular_smooth(c(1, 5, 9), 1:3), "4 different")
  expect_error(circular_smooth(zt, 1))
  expect_error(circular_smooth(zt, zt, "loess", span = 1.5))
  expect_error(circular_smooth(zt, zt, level = 2))
})

test_that("geom_circular_smooth draws one curve per group and panel", {
  skip_if_not_installed("ggplot2")
  d <- data.frame(time = rep(zt, 2), value = rnorm(60), g = rep(c("a", "b"), each = 30))
  p <- ggplot2::ggplot(d, ggplot2::aes(time, value, colour = g)) +
    ggplot2::facet_wrap(~g) +
    geom_circular_smooth(n = 50)
  built <- ggplot2::layer_data(p)
  expect_equal(nrow(built), 100)
  expect_equal(built$y[built$group == 1], circular_smooth(zt, d$value[1:30], n = 50)$value)
  expect_no_warning(ggplot2::ggplot_build(p))

  # Moving the origin moves the curve, but does not change it
  q <- ggplot2::ggplot(d[1:30, ], ggplot2::aes(circular_shift(time, 6), value)) +
    geom_circular_smooth(method = "cosinor", n = 25, se = FALSE)
  shifted <- ggplot2::layer_data(q)
  expect_null(shifted$ymin)
  expect_equal(shifted$y[1], circular_smooth(zt, d$value[1:30], "cosinor", n = 25)$value[7])
})
