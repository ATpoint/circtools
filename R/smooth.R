#' Smooth curves through periodic data
#'
#' Fits a curve through time course data that closes at the end of the period, so that the value at
#' 24h continues smoothly at 0h. The methods range from fully flexible to the strict shape of the
#' cosinor model.
#'
#' @section How it works:
#' An ordinary smoother has no data before the first and after the last timepoint, so it is free to
#' go anywhere at the edges, and both ends do not meet. There are two solutions:
#' \itemize{
#'   \item Copy the data once to the front and once to the rear, fit the curve through all three
#'   copies, and keep only the one in the middle. The edges of the day are then in the middle of the
#'   data. Used for loess, and for GAM with non-cyclic splines.
#'   \item Use a function that is periodic by itself. Used for GAM with cyclic splines, and for the
#'   cosinor.
#' }
#'
#' @section Methods:
#' \describe{
#'   \item{\code{"gam"}}{A generalized additive model from \code{mgcv::gam()}. The curve is composed
#'   of \code{k} simple pieces, and the model itself finds out how wiggly it has to be. By default
#'   it uses a cyclic spline (\code{bs = "cc"}) for which value and slope at 0 and at 24h are the
#'   same by definition. The function tells \code{mgcv} to close the circle at 0 and at the period,
#'   as it would otherwise do so at the first and last sampled timepoint. For any other spline, such
#'   as \code{"cs"} or \code{"tp"}, the data are copied as described above, and the ends meet
#'   approximately. A good default.}
#'   \item{\code{"loess"}}{Local regression from \code{stats::loess()}. For each point of the curve
#'   a small parabola is fitted to the data close by, where \code{span} defines what is close. The
#'   data are copied as described above. A good choice for many data points, and if outliers are a
#'   problem. With few timepoints it needs a large \code{span}, otherwise there are too few data for
#'   the local fit and \code{loess()} gives warnings.}
#'   \item{\code{"cosinor"}}{The cosinor model, so a symmetric cosine wave with one peak. Use
#'   \code{\link{cosinor_curve}} if you have the coefficients already.}
#' }
#'
#' @section Options:
#' \tabular{lll}{
#'   \strong{Method} \tab \strong{Option} \tab \strong{Effect} \cr
#'   gam \tab \code{k} \tab Upper limit for the flexibility. Smaller forces a simpler curve. \cr
#'   gam \tab \code{bs} \tab Type of spline. \cr
#'   gam \tab \code{gamma = 1.4} \tab Smoother curve, default is 1. \cr
#'   loess \tab \code{span} \tab Larger is smoother. \cr
#'   loess \tab \code{degree = 1} \tab Local lines rather than parabolas, flatter peaks. \cr
#'   loess \tab \code{family = "symmetric"} \tab Robust against outliers. May need a larger \code{span}. \cr
#'   all \tab \code{level}, \code{se} \tab Confidence interval.
#' }
#' \code{gamma}, \code{degree} and \code{family} are examples for arguments of \code{mgcv::gam()}
#' and \code{stats::loess()}. Any of their arguments can be used via \code{...}.
#'
#' The curves are for visualization. To test for rhythmicity use \code{\link{run_cosinor}}.
#'
#' @param time Numeric vector with timepoints. Several days are folded into one period.
#' @param value Numeric vector with the measured values.
#' @param method One of \code{"gam"}, \code{"loess"} or \code{"cosinor"}.
#' @param period The period, default 24.
#' @param weights Optional non-negative weights parallel to \code{time}.
#' @param span For loess: the fraction of one period of data used for each local fit, larger than 0
#'   and at most 1. Larger is smoother.
#' @param k For GAM: the number of basis functions per period, so the maximum flexibility. The
#'   default is the number of different timepoints, at most 10.
#' @param bs For GAM: the type of spline, see \code{mgcv::smooth.terms}.
#' @param n Number of points at which the curve is returned.
#' @param level Level of the confidence interval.
#' @param se Logical, whether to calculate the confidence interval. For loess with many thousand
#'   values this takes most of the time, so use \code{se = FALSE} if it is not necessary.
#' @param ... Further arguments for \code{mgcv::gam()}, \code{stats::loess()} or \code{stats::lm()},
#'   for example \code{family = "symmetric"} for a loess that is robust against outliers.
#'
#' @return A data.frame with the columns \code{time}, \code{value} (the curve), and \code{lower} and
#' \code{upper} (the pointwise confidence interval, \code{NA} with \code{se = FALSE}).
#'
#' @seealso \code{\link{geom_circular_smooth}} to add the curve directly to a ggplot.
#'
#' @examples
#' set.seed(1)
#' time <- rep(c(1, 5, 9, 13, 17, 21), each = 5)
#' value <- make_data(time, amplitude = 1, acrophase = 23, error_sd = 0.4)$value
#'
#' fit_gam <- circular_smooth(time, value, method = "gam")
#' fit_loess <- circular_smooth(time, value, method = "loess", span = 0.8)
#' fit_cosinor <- circular_smooth(time, value, method = "cosinor")
#'
#' plot(time, value, xlim = c(0, 24), pch = 20)
#' lines(fit_gam$time, fit_gam$value)
#' lines(fit_loess$time, fit_loess$value, lty = 2)
#' lines(fit_cosinor$time, fit_cosinor$value, lty = 3)
#'
#' # Options: span changes how smooth loess is
#' time <- rep(seq(0, 22, by = 2), each = 4)
#' value <- 3 * exp(-circular_distance(time, 23)^2 / 8) + rnorm(48, sd = 0.3)
#' wiggly <- circular_smooth(time, value, method = "loess", span = 0.4)
#' smooth <- circular_smooth(time, value, method = "loess", span = 1)
#' plot(time, value, xlim = c(0, 24), pch = 20)
#' lines(wiggly$time, wiggly$value)
#' lines(smooth$time, smooth$value, lty = 2)
#'
#' # Options: loess that ignores an outlier
#' value[20] <- 10
#' robust <- circular_smooth(time, value, method = "loess", span = 0.5, family = "symmetric")
#'
#' # Options: k limits the flexibility of the GAM
#' simple <- circular_smooth(time, value, method = "gam", k = 4)
#'
#' @importFrom mgcv gam s
#' @importFrom stats loess loess.control lm predict qnorm qt
#' @export
circular_smooth <- function(time, value, method = c("gam", "loess", "cosinor"), period = 24,
                            weights = NULL, span = 0.75, k = NULL, bs = "cc", n = 200, level = 0.95,
                            se = TRUE, ...) {
  method <- match.arg(method)
  check_period(period)
  check_level(level)
  if (!is.numeric(time) || !is.numeric(value) || length(time) != length(value)) {
    stop("time and value must be numeric and have the same length")
  }

  # Fold several days into one, and remove missing values
  d <- data.frame(time = wrap(time, period), value = value)
  d$w <- check_weights(weights, length(time))
  d <- d[is.finite(d$time) & is.finite(d$value) & is.finite(d$w), ]

  n_times <- length(unique(d$time))
  n_min <- if (method == "cosinor") 3 else 4
  if (n_times < n_min) {
    stop("At least ", n_min, " different timepoints are necessary for this method")
  }

  # Fit the curve and calculate it on a regular grid. The result is a list with the curve (fit), its
  # standard error (se.fit), and the degrees of freedom (df) for the confidence interval.
  grid <- data.frame(time = seq(0, period, length.out = n))
  pred <- switch(method,
    gam = smooth_gam(d, grid, period, k, bs, ...),
    loess = smooth_loess(d, grid, period, span, se, ...),
    cosinor = smooth_cosinor(d, grid, period, ...)
  )

  curve <- as.numeric(pred$fit)
  error <- if (se) qt((1 + level) / 2, pred$df) * as.numeric(pred$se.fit) else NA_real_

  data.frame(time = grid$time, value = curve, lower = curve - error, upper = curve + error)
}

# The three methods of circular_smooth() ----------------------------------------------------------

# Put one copy of the data before and one after the original, so that the edges of the day are in
# the middle of the data
copy_to_both_sides <- function(d, period) {
  before <- after <- d
  before$time <- before$time - period
  after$time <- after$time + period
  rbind(before, d, after)
}

smooth_gam <- function(d, grid, period, k, bs, ...) {
  if (is.null(k)) k <- min(length(unique(d$time)), 10)
  if (k < 4) stop("k must be at least 4")

  if (bs == "cc") {
    # A cyclic spline needs no copies. The knots close the circle at 0 and 24h. Without them mgcv
    # closes it at the first and last sampled timepoint.
    fit <- gam(
      value ~ s(time, bs = "cc", k = k), data = d, weights = w, knots = list(time = c(0, period)),
      method = "REML", ...
    )
  } else {
    # k is per period, and there are three periods
    copied <- copy_to_both_sides(d, period)
    k_copied <- 3 * k
    fit <- gam(
      value ~ s(time, bs = bs, k = k_copied), data = copied, weights = w, method = "REML", ...
    )
  }

  # mgcv uses the normal distribution for confidence intervals, so infinite degrees of freedom
  pred <- predict(fit, grid, se.fit = TRUE, type = "response")
  list(fit = pred$fit, se.fit = pred$se.fit, df = Inf)
}

smooth_loess <- function(d, grid, period, span, se, ...) {
  if (!is_number(span) || span <= 0 || span > 1) {
    stop("span must be a single number larger than 0 and at most 1")
  }
  copied <- copy_to_both_sides(d, period)

  # The exact calculation of the degrees of freedom is very slow for large data, see ?loess.control
  args <- list(...)
  if (is.null(args$control)) {
    trace_hat <- if (nrow(copied) > 1000) "approximate" else "exact"
    args$control <- loess.control(trace.hat = trace_hat)
  }

  # span is relative to one period, but loess() sees three, so divide by three
  w <- copied$w
  args <- c(list(value ~ time, data = copied, weights = w, span = span / 3), args)
  fit <- do.call(loess, args)

  # The standard error is slow for large data, so only calculate it if necessary
  if (!se) return(list(fit = predict(fit, grid)))
  predict(fit, grid, se = TRUE)
}

smooth_cosinor <- function(d, grid, period, ...) {
  fit <- lm(
    value ~ sin(2 * pi * time / period) + cos(2 * pi * time / period), data = d, weights = w, ...
  )
  predict(fit, grid, se.fit = TRUE)
}

# The weights are a column of the data in the model formulas above. This tells R CMD check that "w"
# is not a forgotten variable.
utils::globalVariables("w")

#' Add a smooth periodic curve to a ggplot
#'
#' Works like \code{ggplot2::geom_smooth()} but the curve is closed at the end of the period, see
#' \code{\link{circular_smooth}} for the methods. Colours, groups and facets are handled as usual.
#'
#' This function needs the ggplot2 package, which is not installed together with circtools.
#'
#' For every group and panel of the plot the data are handed over to \code{\link{circular_smooth}},
#' which returns the curve and its confidence interval. Both are then drawn by the same geom that
#' \code{geom_smooth()} uses.
#'
#' @section Options:
#' The most common options \code{span}, \code{k} and \code{bs} are arguments of this function.
#' Everything else for \code{mgcv::gam()}, \code{stats::loess()} or \code{stats::lm()} goes into
#' \code{method.args}, as in \code{geom_smooth()}. For example
#' \code{method = "loess", method.args = list(family = "symmetric")} is a curve that is robust
#' against outliers, and \code{method = "gam", method.args = list(gamma = 1.4)} is a smoother GAM.
#' Arguments that change the look of the curve, such as \code{linewidth}, are given directly.
#'
#' The curve always covers the full period from 0 to \code{period}. It can be combined with
#' \code{\link{circular_shift}} to start the day at another time.
#'
#' @param mapping,data,position,na.rm,show.legend,inherit.aes See \code{ggplot2::layer()}.
#' @param method,period,span,k,bs,n,level See \code{\link{circular_smooth}}.
#' @param method.args A list with further arguments for the method, see the section on options.
#' @param se Logical, whether to draw the confidence interval.
#' @param ... Further arguments for the layer, for example \code{linewidth = 1}.
#'
#' @return A ggplot2 layer.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' set.seed(1)
#' time <- rep(c(1, 5, 9, 13, 17, 21), each = 5)
#' d <- rbind(
#'   data.frame(gene = "a", make_data(time, acrophase = 23, error_sd = 0.4)),
#'   data.frame(gene = "b", make_data(time, acrophase = 9, error_sd = 0.4))
#' )
#'
#' ggplot(d, aes(x = time, y = value, colour = gene)) +
#'   geom_point() +
#'   geom_circular_smooth()
#'
#' # Loess with larger span, without confidence interval
#' ggplot(d, aes(x = time, y = value, colour = gene)) +
#'   geom_point() +
#'   geom_circular_smooth(method = "loess", span = 0.9, se = FALSE)
#'
#' # An outlier pulls the ordinary loess up, but not the robust one
#' d$value[c(2, 32)] <- 5
#' ggplot(d, aes(x = time, y = value)) +
#'   geom_point() +
#'   geom_circular_smooth(aes(linetype = "ordinary"), method = "loess", span = 0.9, se = FALSE) +
#'   geom_circular_smooth(
#'     aes(linetype = "robust"), method = "loess", span = 0.9, se = FALSE,
#'     method.args = list(family = "symmetric")
#'   ) +
#'   facet_wrap(~gene)
#'
#' @export
geom_circular_smooth <- function(mapping = NULL, data = NULL,
                                 method = c("gam", "loess", "cosinor"), period = 24, span = 0.75,
                                 k = NULL, bs = "cc", method.args = list(), n = 200, level = 0.95,
                                 se = TRUE, position = "identity", na.rm = FALSE,
                                 show.legend = NA, inherit.aes = TRUE, ...) {
  need_package("ggplot2", "geom_circular_smooth()")
  if (!is.list(method.args)) stop("method.args must be a list")

  ggplot2::layer(
    stat = stat_circular_smooth(), geom = "smooth", mapping = mapping, data = data,
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(
      method = match.arg(method), period = period, span = span, k = k, bs = bs,
      method.args = method.args, n = n, level = level, se = se, na.rm = na.rm, ...
    )
  )
}

# The ggplot2 machinery behind geom_circular_smooth(): run circular_smooth() once per group.
# It is inside of a function so that circtools can be installed and loaded without ggplot2.
stat_circular_smooth <- function() {
  ggplot2::ggproto("StatCircularSmooth", ggplot2::Stat,
    required_aes = c("x", "y"),
    dropped_aes = "weight",
    extra_params = "na.rm",
    compute_group = function(data, scales, method = "gam", period = 24, span = 0.75, k = NULL,
                             bs = "cc", method.args = list(), n = 200, level = 0.95, se = TRUE) {
      args <- list(
        time = data$x, value = data$y, method = method, period = period, weights = data$weight,
        span = span, k = k, bs = bs, n = n, level = level, se = se
      )
      fit <- do.call(circular_smooth, c(args, method.args))
      curve <- data.frame(x = fit$time, y = fit$value)
      if (se) {
        curve$ymin <- fit$lower
        curve$ymax <- fit$upper
      }
      curve
    }
  )
}
