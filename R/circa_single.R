#' Detect rhythmicity with circacompare
#'
#' Runs \code{circacompare::circa_single()} on every row of a matrix, typically genes, and collects
#' the results in one data.frame. It fits a cosinor curve by nonlinear regression.
#'
#' @section How it works:
#' For every row \code{circa_single()} fits \code{mesor + amplitude * cos(angle - acrophase)} with
#' \code{stats::nls()}. This method needs starting values. \code{circa_single()} chooses them at
#' random, and tries again until the fit succeeds with a positive amplitude, or until
#' \code{timeout_n} attempts are reached. The estimates can therefore differ in the last digits
#' between two runs. The wrapper then takes the estimates and standard errors from the fit, converts
#' the acrophase from radians to hours, calculates confidence intervals as estimate plus and minus
#' the standard error times the quantile of the t-distribution, and finally the FDR across all rows.
#'
#' The circacompare package is not installed together with circtools. Get it with
#' \code{install.packages("circacompare")}.
#'
#' Rows that cannot be fitted, for example because all values are identical, return \code{NA} and do
#' not count for the FDR. Missing values in \code{x} are ignored.
#'
#' @section Parallelization:
#' Every row is fitted separately, which takes several minutes for an entire transcriptome. To use
#' several cores install BiocParallel with \code{BiocManager::install("BiocParallel")} and provide
#' one of its parameter objects. Rows are then processed with \code{BiocParallel::bplapply()} rather
#' than \code{lapply()}:
#' \itemize{
#'   \item Linux and macOS: \code{BPPARAM = BiocParallel::MulticoreParam(workers = 4)}
#'   \item Windows: \code{BPPARAM = BiocParallel::SnowParam(workers = 4)}
#' }
#'
#' @param x A numeric matrix or data.frame with observations such as genes in rows and samples in
#'   columns. Data should be normalized and on log2 scale.
#' @param time A numeric vector with the timepoint of each column of \code{x}.
#' @param period The period, default 24.
#' @param weights Optional vector with one weight per sample, for example from
#'   \code{limma::arrayWeights()}.
#' @param level Level of the confidence intervals.
#' @param timeout_n Maximum number of attempts to fit a row, see
#'   \code{circacompare::circa_single()}.
#' @param BPPARAM Optional BiocParallel parameter object to use several cores, see below. The
#'   default \code{NULL} uses one core and does not need BiocParallel.
#'
#' @return A data.frame with one row per row of \code{x}. Columns that are also in the output of
#' \code{\link{run_cosinor}} have the same names:
#' \describe{
#'   \item{id}{Row name of \code{x}.}
#'   \item{P.Value}{P-value of \code{circa_single()} for the presence of a rhythm.}
#'   \item{adj.P.Val}{FDR by the method of Benjamini and Hochberg across all rows.}
#'   \item{acrophase, amplitude, mesor}{Time of the peak, half of the difference between peak and
#'   trough, and the midline.}
#'   \item{acrophase_lower, acrophase_upper}{Confidence interval of the acrophase. The lower limit
#'   is larger than the upper one if the interval crosses midnight, for example 23 to 1. Both are
#'   \code{NA} if the interval covers the entire period, so if the acrophase is unknown.}
#'   \item{amplitude_lower, amplitude_upper, mesor_lower, mesor_upper}{Confidence intervals.}
#'   \item{sinphase, cosphase}{Sine and cosine coefficients that belong to amplitude and acrophase.}
#' }
#'
#' @seealso \code{\link{run_cosinor}}, \code{\link{cosinor_curve}}
#'
#' @examplesIf requireNamespace("circacompare", quietly = TRUE)
#' set.seed(1)
#' time <- rep(seq(1, 21, by = 4), each = 4)
#' acrophases <- c(1, 10, 23)
#' x <- t(sapply(acrophases, function(a) make_data(time, acrophase = a, error_sd = 0.4)$value))
#' rownames(x) <- paste0("acrophase_", acrophases)
#' run_circa_single(x, time)
#'
#' # Options: wider confidence intervals
#' run_circa_single(x, time, level = 0.99)
#'
#' # With two cores
#' \dontrun{
#' run_circa_single(x, time, BPPARAM = BiocParallel::MulticoreParam(workers = 2))
#' }
#'
#' @importFrom stats p.adjust
#' @export
run_circa_single <- function(x, time, period = 24, weights = NULL, level = 0.95, timeout_n = 10000,
                             BPPARAM = NULL) {
  need_package("circacompare", "run_circa_single()")
  check_period(period)
  if (!is.matrix(x) && !is.data.frame(x)) stop("x must be a numeric matrix or data.frame")
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("x must be numeric")
  check_time(time)
  if (length(time) != ncol(x)) stop("time must have one entry per column of x")
  weights <- check_weights(weights, ncol(x))
  if (anyNA(weights)) stop("weights must not contain missing values")
  check_level(level)
  if (is.null(rownames(x))) rownames(x) <- paste0("row_", seq_len(nrow(x)))

  # One row at a time, on one or on several cores
  rows <- lapply(seq_len(nrow(x)), function(i) as.numeric(x[i, ]))
  args <- list(
    time = time, period = period, weights = weights, level = level, timeout_n = timeout_n
  )
  if (is.null(BPPARAM)) {
    fits <- do.call(lapply, c(list(rows, fit_circa_single), args))
  } else {
    need_package("BiocParallel", "Parallelization")
    if (!is(BPPARAM, "BiocParallelParam")) {
      stop("BPPARAM must be NULL or a BiocParallel object such as BiocParallel::MulticoreParam()")
    }
    fits <- do.call(
      BiocParallel::bplapply, c(list(rows, fit_circa_single), args, list(BPPARAM = BPPARAM))
    )
  }
  fits <- data.frame(do.call(rbind, fits))

  failed <- sum(is.na(fits$P.Value))
  if (failed > 0) warning(failed, " row(s) could not be fitted and are NA")

  out <- data.frame(
    id = rownames(x), P.Value = fits$P.Value, adj.P.Val = p.adjust(fits$P.Value, method = "BH"),
    fits[, setdiff(colnames(fits), "P.Value")]
  )
  rownames(out) <- if (anyDuplicated(out$id)) NULL else out$id
  out
}

# Fit a single row and return a named vector, which is all NA if the fit is not possible
fit_circa_single <- function(y, time, period, weights, level, timeout_n) {
  columns <- c(
    "P.Value", "acrophase", "acrophase_lower", "acrophase_upper",
    "amplitude", "amplitude_lower", "amplitude_upper",
    "mesor", "mesor_lower", "mesor_upper", "sinphase", "cosphase"
  )
  result <- stats::setNames(rep(NA_real_, length(columns)), columns)

  ok <- is.finite(y)
  d <- data.frame(time = time[ok], value = y[ok])
  too_few <- nrow(d) < 4 || length(unique(d$time %% period)) < 3
  if (too_few || all(d$value == d$value[1])) return(result)

  fit <- tryCatch(
    circacompare::circa_single(
      d, col_time = "time", col_outcome = "value", period = period, weights = weights[ok],
      timeout_n = timeout_n, return_figure = FALSE, suppress_all = TRUE
    )$fit,
    error = function(e) NULL
  )
  if (is.null(fit)) return(result)

  # circacompare calls the mesor k, the amplitude alpha, and the acrophase in radians phi.
  # "half" is half of the width of the confidence interval.
  s <- summary(fit)$coefficients
  b <- s[, "Estimate"]
  half <- qt((1 + level) / 2, stats::df.residual(fit)) * s[, "Std. Error"]
  half_hours <- half[["phi"]] * period / (2 * pi)

  result["P.Value"] <- s["alpha", "Pr(>|t|)"]
  result["amplitude"] <- b["alpha"]
  result[c("amplitude_lower", "amplitude_upper")] <- b["alpha"] + c(-1, 1) * half["alpha"]
  result["mesor"] <- b["k"]
  result[c("mesor_lower", "mesor_upper")] <- b["k"] + c(-1, 1) * half["k"]
  result["acrophase"] <- rad2period(b[["phi"]], period)
  # An interval as wide as the entire day means that the acrophase is unknown, so leave it NA
  if (half_hours < period / 2) {
    result[c("acrophase_lower", "acrophase_upper")] <-
      wrap(result[["acrophase"]] + c(-1, 1) * half_hours, period)
  }
  result["sinphase"] <- b["alpha"] * sin(b["phi"])
  result["cosphase"] <- b["alpha"] * cos(b["phi"])
  result
}
