set.seed(1)
zt <- rep(seq(1, 21, 4), each = 4)
x <- t(sapply(c(23.8, 6, 13), function(a) {
  make_data(zt, acrophase = a, mesor = 8, error_sd = 0.4)$value
}))
rownames(x) <- c("a", "b", "c")

test_that("run_circa_single agrees with circacompare", {
  skip_if_not_installed("circacompare", "0.2.0")
  r <- run_circa_single(x, zt)
  original <- circacompare::circa_single(
    data.frame(time = zt, value = x["b", ]), "time", "value", return_figure = FALSE
  )$summary
  original <- setNames(original$value, original$parameter)
  expect_equal(r["b", "P.Value"], original[["rhythmic_p"]], tolerance = 1e-4)
  expect_equal(r["b", "amplitude"], original[["amplitude"]], tolerance = 1e-4)
  expect_equal(r["b", "mesor"], original[["mesor"]], tolerance = 1e-4)
  expect_equal(r["b", "acrophase"], original[["peak_time_hours"]], tolerance = 1e-4)

  expect_equal(r$id, rownames(x))
  expect_equal(sqrt(r$sinphase^2 + r$cosphase^2), r$amplitude)
  expect_equal(rad2period(atan2(r$sinphase, r$cosphase)), r$acrophase)
  expect_equal(r$adj.P.Val, p.adjust(r$P.Value, "BH"))
})

test_that("confidence intervals are those of the nonlinear fit and cross midnight", {
  skip_if_not_installed("circacompare", "0.2.0")
  r <- run_circa_single(x, zt, level = 0.9)
  n <- nls(y ~ m + a * cos(2 * pi / 24 * (zt - p)), data.frame(y = x["a", ], zt = zt),
           start = list(m = 8, a = 1, p = 23.8))
  s <- summary(n)$coefficients
  half <- qt(0.95, 21) * s[, "Std. Error"]
  expect_equal(r["a", "amplitude_lower"], s["a", 1] - half[["a"]], tolerance = 1e-3)
  expect_equal(r["a", "mesor_upper"], s["m", 1] + half[["m"]], tolerance = 1e-3)
  expect_equal(r["a", "acrophase_lower"], (s["p", 1] - half[["p"]]) %% 24, tolerance = 1e-3)
  expect_equal(r["a", "acrophase_upper"], (s["p", 1] + half[["p"]]) %% 24, tolerance = 1e-3)
  expect_gt(r["a", "acrophase_lower"], r["a", "acrophase_upper"])
})

test_that("rows that cannot be fitted are NA, missing values are ignored", {
  skip_if_not_installed("circacompare", "0.2.0")
  y <- rbind(x, constant = 1, mostly_missing = c(1:3, rep(NA, 21)))
  y["b", 1] <- NA
  expect_warning(r <- run_circa_single(y, zt), "2 row")
  expect_equal(is.na(r$P.Value), c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_equal(r$adj.P.Val[1:3], p.adjust(r$P.Value[1:3], "BH"))
  without_first <- run_circa_single(x[2, -1, drop = FALSE], zt[-1])
  expect_equal(r["b", "amplitude"], without_first$amplitude, tolerance = 1e-4)
})

test_that("weights are used", {
  skip_if_not_installed("circacompare", "0.2.0")
  y <- x
  y[, 1] <- 30
  w <- c(1e-8, rep(1, 23))
  expect_equal(
    run_circa_single(y, zt, weights = w)$amplitude, run_circa_single(x[, -1], zt[-1])$amplitude,
    tolerance = 1e-3
  )
})

test_that("the result is the same with BiocParallel", {
  skip_if_not_installed("circacompare", "0.2.0")
  skip_if_not_installed("BiocParallel")
  serial <- run_circa_single(x, zt)
  parallel <- run_circa_single(x, zt, BPPARAM = BiocParallel::SerialParam())
  expect_equal(parallel, serial, tolerance = 1e-4)
  expect_error(run_circa_single(x, zt, BPPARAM = 4), "BPPARAM")
})

test_that("run_circa_single checks the input", {
  skip_if_not_installed("circacompare", "0.2.0")
  expect_error(run_circa_single(1:3, 1:3))
  expect_error(run_circa_single(x, zt[-1]))
  expect_error(run_circa_single(x, zt, weights = 1:2))
  expect_error(run_circa_single(x, zt, period = 0))
})
