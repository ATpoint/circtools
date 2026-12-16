set.seed(1)
zt <- rep(seq(1, 21, 4), each = 4)
acrophases <- c(1, 10, 21)
x <- t(sapply(acrophases, function(a) {
  make_data(zt, acrophase = a, mesor = 8, amplitude = 2, error_sd = 0.1)$value
}))

test_that("run_cosinor recovers the parameters for all input types", {
  for (input in list(x, data.frame(x), new("EList", list(E = x)))) {
    r <- run_cosinor(input, zt)
    expect_equal(r$id, paste0("row_", 1:3))
    expect_lt(max(abs(circular_distance(r$acrophase, acrophases))), 0.2)
    expect_equal(r$amplitude, rep(2, 3), tolerance = 0.05)
    expect_equal(r$mesor, rep(8, 3), tolerance = 0.05)
    expect_true(all(r$adj.P.Val < 1e-10))
  }
})

test_that("p-values are those of limma", {
  fit <- limma::eBayes(limma::lmFit(x, make_design(zt)), trend = FALSE)
  expected <- limma::topTable(fit, coef = 2:3, sort.by = "none")$P.Value
  expect_equal(run_cosinor(x, zt)$P.Value, expected)
})

test_that("the mesor is the midline, also with unbalanced timepoints and batches", {
  time <- rep(c(1, 5, 9, 13, 17, 21), c(8, 8, 8, 2, 2, 2))
  y <- rbind(make_data(time, acrophase = 5, mesor = 8, error_sd = 0)$value, rnorm(30))
  r <- run_cosinor(y, time)
  expect_equal(r$mesor[1], 8)
  expect_gt(r$AveExpr[1], 8.3)

  batch <- rep(c("a", "b"), each = ncol(x))
  r <- run_cosinor(cbind(x, x + 4), c(zt, zt), batch = batch)
  expect_equal(r$mesor, run_cosinor(x, zt)$mesor + 2)
  expect_equal(r$amplitude, run_cosinor(x, zt)$amplitude)
})

test_that("standard errors agree with a nonlinear fit", {
  time <- c(zt, 1, 1, 5)
  set.seed(2)
  y <- make_data(time, acrophase = 22, mesor = 3, error_sd = 0.3)$value
  w <- runif(length(time), 0.3, 2)
  fit <- nls(
    y ~ m + a * cos(2 * pi / 24 * (time - p)), start = list(m = 3, a = 1, p = 22), weights = w
  )
  n <- summary(fit)$coefficients
  # With one row there is nothing to moderate, so the variance is the ordinary one
  r <- run_cosinor(matrix(y, 1), time, lmFit_args = list(weights = w))
  expect_equal(r$amplitude_se, n["a", "Std. Error"], tolerance = 1e-4)
  expect_equal(r$acrophase_se, n["p", "Std. Error"], tolerance = 1e-4)
  expect_equal(r$acrophase, n["p", "Estimate"], tolerance = 1e-4)
})

test_that("gene annotations in an EList do not end up in the results", {
  e <- new("EList", list(E = x, genes = data.frame(F = 1:3, P.Value = 1:3)))
  expect_equal(run_cosinor(e, zt), run_cosinor(x, zt))
})

test_that("run_cosinor checks the input", {
  xNA <- x
  xNA[1, 1] <- NA
  expect_error(run_cosinor(list(1), zt))
  expect_error(run_cosinor(xNA, zt))
  expect_error(run_cosinor(x, zt[1:2]))
  expect_error(run_cosinor(x, as.character(zt)))
  expect_error(run_cosinor(x, replace(zt, 1, NA)))
  expect_error(run_cosinor(x, zt, period = "24"))
  expect_error(run_cosinor(x, zt, period = 0))
  expect_error(run_cosinor(x, zt, eBayes_args = "1"))
  expect_error(run_cosinor(x, zt, lmFit_args = "1"))
  expect_error(run_cosinor(x, zt, lmFit_args = list(design = 1)))
})

test_that("make_design works", {
  expect_equal(colnames(make_design(1:4)), c("(Intercept)", "sinphase", "cosphase"))
  expect_equal(ncol(make_design(c(1:4, 1:4), batch = rep(1:2, each = 4))), 4)
  expect_error(make_design(c("1", "2")))
  expect_error(make_design(1:3, period = -1))
  expect_error(make_design(1:3, period = 0))
  expect_error(make_design(c(1, 13, 1, 13)), "full rank")
  expect_error(make_design(1:4, batch = 1:3))
})

test_that("make_data has new noise every time and leaves the seed alone", {
  # Version 0.1.3 returned the same noise with every call
  expect_false(identical(make_data(1:5), make_data(1:5)))
  expect_identical(make_data(1:5, use_seed = 1), make_data(1:5, use_seed = 1))

  set.seed(5)
  a <- runif(2)
  set.seed(5)
  b <- runif(1)
  make_data(1:5, use_seed = 1)
  expect_identical(a[2], runif(1))
})

test_that("cosinor_curve accepts both types of parameters", {
  a <- cosinor_curve(amplitude = 2, acrophase = 22, mesor = 1, time = 0:24)
  expect_equal(a$value, 1 + 2 * cos(2 * pi / 24 * (0:24 - 22)))
  r <- run_cosinor(x, zt)
  by_coef <- cosinor_curve(sinphase = r$sinphase, cosphase = r$cosphase, mesor = r$mesor, id = r$id)
  by_shape <- cosinor_curve(
    amplitude = r$amplitude, acrophase = r$acrophase, mesor = r$mesor, id = r$id
  )
  expect_equal(by_coef, by_shape)
  expect_equal(nrow(by_coef), 600)
  expect_error(cosinor_curve(amplitude = 1))
  expect_error(cosinor_curve(amplitude = 1, acrophase = 1, sinphase = 1, cosphase = 1))
  expect_error(cosinor_curve(amplitude = 1:2, acrophase = 1:3))
})

test_that("cosinor_power agrees with the formula for equal spacing", {
  p <- cosinor_power(seq(1, 21, 4), n = 1:5, amplitude = 0.3, sd = 0.4)
  n <- 6 * 1:5
  ncp <- n * 0.3^2 / (2 * 0.4^2)
  expect_equal(p$power, pf(qf(0.95, 2, n - 3), 2, n - 3, ncp = ncp, lower.tail = FALSE))
  expect_equal(p$power, cosinor_power(seq(1, 21, 4), 1:5, 0.3, 0.4, acrophase = 7)$power)
  # Three timepoints without replicates leave no degrees of freedom
  expect_true(is.na(cosinor_power(c(0, 8, 16), 1, 1, 1)$power))
})

test_that("cosinor_power agrees with a simulation for uneven spacing", {
  set.seed(3)
  time <- c(1, 3, 5, 13)
  design <- rep(time, 4)
  expect_equal(
    cosinor_power(time, 4, 1, 1, acrophase = 5)$power,
    mean(sapply(1:4000, function(i) {
      y <- make_data(design, acrophase = 5, error_sd = 1)$value
      f <- summary(lm(y ~ make_design(design)[, 2:3]))$fstatistic
      pf(f[1], f[2], f[3], lower.tail = FALSE) < 0.05
    })),
    tolerance = 0.06
  )
  expect_lte(cosinor_power(time, 4, 1, 1)$power, cosinor_power(time, 4, 1, 1, acrophase = 5)$power)
})
