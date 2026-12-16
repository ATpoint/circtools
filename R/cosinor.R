#' Detect rhythmicity with a cosinor model in limma
#'
#' Tests every row of a matrix, typically genes, for a rhythm with a given period. The cosinor model
#' as described in the
#' \href{https://bioconductor.org/packages/release/workflows/vignettes/RNAseq123/inst/doc/designmatrices.html#cyclical-models}{limma
#' design matrix guide} is fitted with \code{limma::lmFit()}, and moderated p-values are obtained
#' with \code{limma::eBayes()}.
#'
#' @section How it works:
#' The cosinor model describes a rhythm as
#' \code{mesor + amplitude * cos(2 * pi / period * (time - acrophase))}. This is difficult to fit
#' directly, because the acrophase is inside of the cosine. The same curve can be written as
#' \code{mesor + a * sin(2 * pi * time / period) + b * cos(2 * pi * time / period)}. Now sine and
#' cosine of the timepoints are ordinary columns of a design matrix, and the model is a linear
#' regression that limma can fit for all genes at once. The steps are:
#' \enumerate{
#'   \item Make the design with \code{\link{make_design}} and fit it with \code{limma::lmFit()}.
#'   \item Moderate the variances with \code{limma::eBayes()}, so genes borrow information from each
#'   other.
#'   \item Test with an F-test whether \code{a} and \code{b} are both zero, so whether there is no
#'   rhythm.
#'   \item Translate back: \code{a} and \code{b} are the two sides of a right triangle, so the
#'   amplitude is its long side \code{sqrt(a^2 + b^2)}, and the acrophase is its angle
#'   \code{atan2(a, b)}, converted to hours.
#' }
#'
#' @section Input:
#' The data must be ready to use, so normalized, filtered and on log2 scale. The input decides on
#' the type of analysis:
#' \itemize{
#'   \item limma: a matrix with normalized log2 data.
#'   \item limma-trend: a matrix with logCPMs from RNA-seq, together with
#'   \code{eBayes_args = list(trend = TRUE)}.
#'   \item limma-voom: the output of \code{limma::voom()} or \code{limma::voomWithQualityWeights()}.
#' }
#' Weights stored in an \code{EList} are used automatically. Sample weights can be estimated with
#' \code{limma::arrayWeights()} based on the design from \code{\link{make_design}}.
#'
#' @section Standard errors:
#' The standard errors of amplitude and acrophase are derived from those of the sine and cosine
#' coefficients by the delta method, using the moderated variance from \code{limma::eBayes()}. They
#' are approximations that are good for clearly rhythmic rows, but not meaningful if the amplitude
#' is close to zero, as then no acrophase exists. With weights that differ between rows, such as
#' from voom, the correlation between the two coefficients is approximated by that of the unweighted
#' design, as \code{limma::contrasts.fit()} does.
#'
#' @param x A numeric matrix or data.frame with observations such as genes in rows and samples in
#'   columns, or an \code{EList}.
#' @param time A numeric vector with the timepoint of each column of \code{x}.
#' @param period The period, default 24.
#' @param lmFit_args A list with further arguments for \code{limma::lmFit()}.
#' @param eBayes_args A list with further arguments for \code{limma::eBayes()}.
#' @param batch Optional vector with the batch of each column of \code{x}, to adjust for differences
#'   in the baseline.
#'
#' @return A data.frame with one row per row of \code{x} and these columns:
#' \describe{
#'   \item{id}{Row name of \code{x}.}
#'   \item{P.Value, adj.P.Val, F}{Moderated p-value, FDR and F-statistic of the test for
#'   rhythmicity.}
#'   \item{amplitude}{Half of the difference between peak and trough.}
#'   \item{acrophase}{Time of the peak.}
#'   \item{mesor}{Midline of the curve. With \code{batch}, the midline averaged over the batches of
#'   all samples.}
#'   \item{AveExpr}{Average of the data. It differs from the mesor if the timepoints are not
#'   balanced.}
#'   \item{sinphase, cosphase}{Coefficients of the model.}
#'   \item{amplitude_se, acrophase_se}{Standard errors, see the section below.}
#' }
#'
#' @seealso \code{\link{run_circa_single}} to use circacompare, \code{\link{cosinor_curve}} to draw
#' the fitted curves, \code{\link{cosinor_power}} to plan the sample size.
#'
#' @examples
#' set.seed(1)
#' time <- rep(seq(0, 20, by = 4), each = 3)
#' acrophases <- c(1, 10, 21)
#' x <- t(sapply(acrophases, function(a) make_data(time, acrophase = a, error_sd = 0.3)$value))
#' rownames(x) <- paste0("acrophase_", acrophases)
#' run_cosinor(x, time)
#'
#' # Downweight an outlier sample
#' outlier <- x
#' outlier[, 5] <- outlier[, 5] + 10
#' weights <- rep(1, ncol(x))
#' weights[5] <- 0.01
#' run_cosinor(outlier, time)
#' run_cosinor(outlier, time, lmFit_args = list(weights = weights))
#'
#' # Adjust for a baseline difference between batches
#' x2 <- cbind(x, x + 5)
#' time2 <- c(time, time)
#' batch <- rep(c("a", "b"), each = ncol(x))
#' run_cosinor(x2, time2)
#' run_cosinor(x2, time2, batch = batch)
#'
#' # Options for limma, here limma-trend, robust against genes with unusual variance
#' genes <- matrix(rnorm(100 * length(time), mean = 8), nrow = 100)
#' r <- run_cosinor(genes, time, eBayes_args = list(trend = TRUE, robust = TRUE))
#' head(r, 2)
#'
#' @importFrom limma lmFit eBayes topTable
#' @importFrom methods is
#' @export
run_cosinor <- function(x, time, period = 24, lmFit_args = list(), eBayes_args = list(),
                        batch = NULL) {
  if (!(is(x, "EList") || is.data.frame(x) || is.matrix(x))) {
    stop("x must either be a numeric matrix or data.frame, or a limma EList")
  }
  if (!is.list(lmFit_args)) stop("lmFit_args must be a list")
  if (!is.list(eBayes_args)) stop("eBayes_args must be a list")
  if ("design" %in% names(lmFit_args)) {
    stop("The design is made internally and must not be in lmFit_args")
  }

  # Make sure that the data are a numeric matrix with row and column names
  y <- as.matrix(if (is(x, "EList")) x$E else x)
  if (!is.numeric(y) || any(!is.finite(y))) {
    stop("x contains non-numeric entries and/or NAs/NaNs/infinite values")
  }
  if (is.null(rownames(y))) rownames(y) <- paste0("row_", seq_len(nrow(y)))
  if (is.null(colnames(y))) colnames(y) <- paste0("sample_", seq_len(ncol(y)))
  if (length(time) != ncol(y)) stop("time must have one entry per column of x")
  if (is(x, "EList")) x$E <- y else x <- y

  # Fit the cosinor model
  design <- make_design(time = time, period = period, batch = batch)
  fit <- do.call(lmFit, c(list(x, design = design), lmFit_args))
  # Gene annotations of the EList could have the same column names as the results
  fit$genes <- NULL
  fit <- do.call(eBayes, c(list(fit), eBayes_args))

  phase <- c("sinphase", "cosphase")
  tt <- topTable(fit, coef = phase, number = Inf, sort.by = "none")
  b_sin <- unname(fit$coefficients[, "sinphase"])
  b_cos <- unname(fit$coefficients[, "cosphase"])
  amplitude <- sqrt(b_sin^2 + b_cos^2)

  # The intercept is the mesor. With batches it only belongs to the first batch, so average over
  # the batches of all samples.
  other <- setdiff(colnames(design), phase)
  baseline <- colMeans(design[, other, drop = FALSE])
  mesor <- as.numeric(fit$coefficients[, other, drop = FALSE] %*% baseline)

  # Standard errors of amplitude and acrophase. Both are functions of the sine and cosine
  # coefficient, so the delta method translates the variances and covariance of the coefficients.
  se <- fit$stdev.unscaled[, phase, drop = FALSE] * sqrt(fit$s2.post)
  v <- fit$cov.coefficients[phase, phase]
  covariance <- v[1, 2] / sqrt(v[1, 1] * v[2, 2]) * se[, 1] * se[, 2]
  var_sin <- se[, 1]^2
  var_cos <- se[, 2]^2
  mixed <- 2 * b_sin * b_cos * covariance
  var_amplitude <- (b_sin^2 * var_sin + b_cos^2 * var_cos + mixed) / amplitude^2
  var_angle <- (b_cos^2 * var_sin + b_sin^2 * var_cos - mixed) / amplitude^4

  out <- data.frame(
    id = rownames(y), P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val,
    amplitude = amplitude, acrophase = rad2period(atan2(b_sin, b_cos), period), mesor = mesor,
    AveExpr = tt$AveExpr, sinphase = b_sin, cosphase = b_cos, F = tt$F,
    amplitude_se = sqrt(unname(var_amplitude)),
    acrophase_se = sqrt(unname(var_angle)) * period / (2 * pi)
  )
  if (!anyDuplicated(out$id)) rownames(out) <- out$id
  out
}

#' Make a design matrix for the cosinor model
#'
#' The matrix has an intercept, a sine and a cosine column, and optionally the batches. It is used
#' internally by \code{\link{run_cosinor}} and is useful for other functions that need a design,
#' such as \code{limma::voom()}, \code{limma::arrayWeights()} or \code{edgeR::filterByExpr()}.
#'
#' @param time A numeric vector with timepoints.
#' @param batch Optional vector with batch information, parallel to \code{time}.
#' @param period The period, default 24.
#'
#' @return A design matrix with one row per timepoint.
#'
#' @examples
#' make_design(time = c(0, 6, 12, 18))
#'
#' # With two batches
#' make_design(time = rep(c(0, 6, 12, 18), 2), batch = rep(c("a", "b"), each = 4))
#'
#' @importFrom stats model.matrix
#' @importFrom limma is.fullrank
#' @export
make_design <- function(time, batch = NULL, period = 24) {
  check_period(period)
  check_time(time)

  d <- data.frame(
    sinphase = sin(2 * pi * time / period),
    cosphase = cos(2 * pi * time / period)
  )

  if (is.null(batch)) {
    design <- model.matrix(~ sinphase + cosphase, d)
  } else {
    if (length(batch) != length(time)) stop("batch must have same length as time")
    if (anyNA(batch)) stop("batch must not contain missing values")
    d$batch <- droplevels(factor(batch))
    if (nlevels(d$batch) < 2) stop("batch must have at least two different values")
    design <- model.matrix(~ sinphase + cosphase + batch, d)
  }

  if (!is.fullrank(design)) {
    stop(
      "design is not full rank, either there are too few different timepoints ",
      "or batch and time are confounded"
    )
  }

  design
}

#' Simulate data from a cosinor model
#'
#' Returns a cosine wave with the given parameters plus normally distributed noise.
#'
#' @param time A numeric vector with timepoints.
#' @param amplitude The amplitude, so half of the difference between peak and trough.
#' @param acrophase The time of the peak.
#' @param period The period, default 24.
#' @param mesor The midline of the curve.
#' @param error_sd The standard deviation of the noise.
#' @param use_seed Optional seed to make the noise of this call reproducible. The random numbers of
#'   the session are not affected. The default \code{NULL} gives new noise with every call, so use
#'   \code{set.seed()} once at the top of a script that calls this function several times.
#'
#' @return A data.frame with the columns \code{time} and \code{value}.
#'
#' @examples
#' set.seed(1)
#' d <- make_data(time = seq(0, 23.9, by = 0.1), acrophase = 5)
#' plot(d$time, d$value, pch = 20)
#' abline(v = 5)
#'
#' @importFrom stats rnorm
#' @export
make_data <- function(time, amplitude = 1, acrophase = 1, period = 24, mesor = 0, error_sd = 0.1,
                      use_seed = NULL) {
  check_period(period)
  check_time(time)

  if (!is.null(use_seed)) {
    # Put the random number generator back to where it was afterwards
    old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
      if (is.null(old_seed)) {
        rm(".Random.seed", envir = globalenv())
      } else {
        assign(".Random.seed", old_seed, envir = globalenv())
      }
    })
    set.seed(use_seed)
  }

  error <- rnorm(length(time), mean = 0, sd = error_sd)
  value <- mesor + amplitude * cos(2 * pi / period * (time - acrophase)) + error

  data.frame(time = time, value = value)
}

#' Theoretical cosinor curves
#'
#' Calculates the curve that belongs to the parameters of a cosinor model, for example to draw the
#' fit of \code{\link{run_cosinor}}. No data are necessary.
#'
#' Provide either \code{amplitude} and \code{acrophase}, or the model coefficients \code{sinphase}
#' and \code{cosphase}. For several curves at once, such as several genes, provide vectors.
#'
#' @param amplitude,acrophase Amplitude and time of the peak.
#' @param sinphase,cosphase Alternatively, the sine and cosine coefficients of the model.
#' @param mesor The midline of the curve. The default 0 shows the rhythm relative to the midline.
#' @param id Optional names for the curves, default is 1, 2, 3 and so on.
#' @param time The timepoints at which to calculate the curve, default is 200 points over one
#'   period.
#' @param period The period, default 24.
#'
#' @return A data.frame with the columns \code{id}, \code{time} and \code{value}.
#'
#' @seealso \code{\link{circular_smooth}} for more flexible curves through actual data.
#'
#' @examples
#' # From amplitude and acrophase
#' curve1 <- cosinor_curve(amplitude = 1, acrophase = 8, mesor = 5)
#' plot(curve1$time, curve1$value, type = "l")
#'
#' # Two curves from model coefficients
#' curve2 <- cosinor_curve(sinphase = c(1, 0.5), cosphase = c(0, 0.5), id = c("gene1", "gene2"))
#' head(curve2)
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' ggplot(curve2, aes(x = time, y = value, colour = id)) +
#'   geom_line()
#'
#' @export
cosinor_curve <- function(amplitude = NULL, acrophase = NULL, sinphase = NULL, cosphase = NULL,
                          mesor = 0, id = NULL, time = seq(0, period, length.out = 200),
                          period = 24) {
  check_period(period)
  if (!is.numeric(time)) stop("time must be numeric")

  by_shape <- !is.null(amplitude) && !is.null(acrophase)
  by_coef <- !is.null(sinphase) && !is.null(cosphase)
  n_given <- sum(!is.null(amplitude), !is.null(acrophase), !is.null(sinphase), !is.null(cosphase))
  if (by_shape == by_coef || n_given != 2) {
    stop("Provide either amplitude and acrophase, or sinphase and cosphase")
  }

  if (by_coef) {
    amplitude <- sqrt(sinphase^2 + cosphase^2)
    acrophase <- rad2period(atan2(sinphase, cosphase), period)
  }

  lens <- c(length(amplitude), length(acrophase), length(mesor))
  n <- max(lens)
  if (!all(lens %in% c(1, n))) {
    stop("All parameters must have the same length, or be a single value")
  }
  if (is.null(id)) id <- seq_len(n)
  if (length(id) != n) stop("id must have one entry per curve")

  # One row per curve, then repeat each row for all timepoints
  p <- data.frame(id = id, amplitude = amplitude, acrophase = acrophase, mesor = mesor)
  p <- p[rep(seq_len(n), each = length(time)), ]
  time <- rep(time, n)

  value <- p$mesor + p$amplitude * cos(2 * pi / period * (time - p$acrophase))

  data.frame(id = p$id, time = time, value = value)
}

#' Power of a cosinor analysis
#'
#' Calculates the probability to detect a rhythm of given amplitude with the F-test of the cosinor
#' model, depending on the number of replicates.
#'
#' @section How it works:
#' Without a rhythm, the F-statistic of the cosinor model follows an F-distribution, and a rhythm is
#' called significant if the statistic is above the \code{1 - alpha} quantile. With a true rhythm
#' the distribution moves to the right. How far depends on three things: the amplitude relative to
#' the standard deviation, the number of samples, and how well the timepoints cover the curve. The
#' power is the part of this moved distribution that is above the cutoff.
#'
#' If the timepoints are equally spaced over the period the power does not depend on the acrophase.
#' Otherwise some acrophases are easier to detect than others. By default the result is for the
#' least favourable acrophase, so the power is at least as high as reported.
#'
#' The calculation is for a single test. If many genes are tested use a smaller \code{alpha} to
#' account for multiple testing. The moderation of variances in limma is not considered, which makes
#' the result slightly conservative for \code{\link{run_cosinor}}.
#'
#' @param time The different timepoints that are sampled.
#' @param n Number of replicates per timepoint. Can be a vector to compare sample sizes.
#' @param amplitude The amplitude to detect. For log2 data and a fold change between peak and trough
#'   this is \code{log2(fold_change) / 2}.
#' @param sd The standard deviation between replicates, on the same scale as the amplitude.
#' @param alpha The significance level.
#' @param acrophase Optional acrophase. The default \code{NULL} uses the least favourable one.
#' @param period The period, default 24.
#'
#' @return A data.frame with the columns \code{n} (replicates per timepoint), \code{n_total} (all
#' samples) and \code{power}.
#'
#' @examples
#' # Replicates necessary to detect a 1.5-fold change between peak and trough with 80\% power
#' p <- cosinor_power(time = seq(1, 21, 4), n = 1:15, amplitude = log2(1.5) / 2, sd = 0.4)
#' p[p$power >= 0.8, ][1, ]
#'
#' # The same number of samples, but only taken during the day
#' cosinor_power(time = seq(1, 21, 4), n = 5, amplitude = 0.3, sd = 0.4)
#' cosinor_power(time = seq(1, 11, 2), n = 5, amplitude = 0.3, sd = 0.4)
#'
#' # A stricter alpha, as for many genes, needs more samples
#' cosinor_power(time = seq(1, 21, 4), n = 5, amplitude = 0.3, sd = 0.4, alpha = 0.001)
#'
#' @importFrom stats pf qf
#' @export
cosinor_power <- function(time, n, amplitude, sd, alpha = 0.05, acrophase = NULL, period = 24) {
  check_period(period)
  for (i in list(amplitude, sd, alpha)) {
    if (!is_number(i) || i <= 0) stop("amplitude, sd and alpha must be single numbers > 0")
  }
  if (alpha >= 1) stop("alpha must be smaller than 1")
  if (!is.numeric(n) || anyNA(n) || any(n < 1)) stop("n must be numeric and at least 1")

  # Sine and cosine without their average, as the average is covered by the mesor
  time <- unique(wrap(time, period))
  design <- make_design(time, period = period)[, c("sinphase", "cosphase")]
  ss <- crossprod(scale(design, center = TRUE, scale = FALSE))

  # How strongly the rhythm shows up with one replicate. The smallest eigenvalue belongs to the
  # acrophase that is covered worst by the timepoints.
  if (is.null(acrophase)) {
    signal <- amplitude^2 * min(eigen(ss, symmetric = TRUE)$values)
  } else {
    if (!is_number(acrophase)) stop("acrophase must be a single number")
    angle <- 2 * pi * acrophase / period
    b <- amplitude * c(sin(angle), cos(angle))
    signal <- as.numeric(t(b) %*% ss %*% b)
  }

  n_total <- n * length(time)
  df <- n_total - 3
  power <- rep(NA_real_, length(n))
  ok <- df > 0
  cutoff <- qf(1 - alpha, 2, df[ok])
  power[ok] <- pf(cutoff, 2, df[ok], ncp = n[ok] * signal / sd^2, lower.tail = FALSE)

  data.frame(n = n, n_total = n_total, power = power)
}
