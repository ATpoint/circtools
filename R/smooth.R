#' Smooth curves through periodic data
#'
#' Fits a curve through time course data that closes at the end of the period, so that the value at 24h continues
#' smoothly at 0h. The methods range from fully flexible to the strict shape of the cosinor model.
#'
#' @section Methods:
#' \describe{
#'   \item{\code{"gam"}}{A generalized additive model from \code{mgcv::gam()}. By default it uses a cyclic spline
#'   (\code{bs = "cc"}) that is closed at 0 and at the period. For any other spline, such as \code{"cs"} or \code{"tp"}, the
#'   data are copied to the front and rear before fitting.}
#'   \item{\code{"loess"}}{Local regression from \code{stats::loess()}. The data are copied to the front and rear before
#'   fitting, and only the original period is returned. Needs enough timepoints: if it fails or wiggles, increase
#'   \code{span}.}
#'   \item{\code{"cosinor"}}{The cosinor model, so a symmetric cosine wave. Use \code{\link{cosinor_curve}} if you have
#'   the coefficients already.}
#' }
#'
#' The curves are for visualization. To test for rhythmicity use \code{\link{run_cosinor}}.
#'
#' @param time Numeric vector with timepoints. Several days are folded into one period.
#' @param value Numeric vector with the measured values.
#' @param method One of \code{"gam"}, \code{"loess"} or \code{"cosinor"}.
#' @param period The period, default 24.
#' @param weights Optional non-negative weights parallel to \code{time}.
#' @param span For loess: the fraction of one period of data used for each local fit, larger than 0 and at most 1. Larger
#'   is smoother.
#' @param k For GAM: the number of basis functions per period, so the maximum flexibility. The default is the number of
#'   different timepoints, at most 10.
#' @param bs For GAM: the type of spline, see \code{mgcv::smooth.terms}.
#' @param n Number of points at which the curve is returned.
#' @param level Level of the confidence interval.
#' @param se Logical, whether to calculate the confidence interval. For loess with many thousand values this takes most
#'   of the time, so use \code{se = FALSE} if it is not necessary.
#' @param ... Further arguments for \code{mgcv::gam()}, \code{stats::loess()} or \code{stats::lm()}, for example
#'   \code{family = "symmetric"} for a loess that is robust against outliers.
#'
#' @return A data.frame with the columns \code{time}, \code{value} (the curve), and \code{lower} and \code{upper} (the pointwise
#'   confidence interval, \code{NA} with \code{se = FALSE}).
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
#' @importFrom mgcv gam s
#' @importFrom stats loess loess.control lm predict qnorm qt
#' @export
circular_smooth <- function(time, value, method = c("gam", "loess", "cosinor"), period = 24, weights = NULL,
                            span = 0.75, k = NULL, bs = "cc", n = 200, level = 0.95, se = TRUE, ...) {
  method <- match.arg(method)
  check_period(period)
  if (!is.numeric(time) || !is.numeric(value) || length(time) != length(value)) {
    stop("time and value must be numeric and have the same length")
  }
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    stop("level must be a single number between 0 and 1")
  }

  d <- data.frame(time = wrap(time, period), value = value, w = check_weights(weights, length(time)))
  d <- d[is.finite(d$time) & is.finite(d$value) & is.finite(d$w), ]
  n_times <- length(unique(d$time))
  if (n_times < 4) stop("At least four different timepoints are necessary")

  grid <- data.frame(time = seq(0, period, length.out = n))

  # One period before and one after the data
  before <- after <- d
  before$time <- before$time - period
  after$time <- after$time + period
  copied <- rbind(before, d, after)

  if (method == "gam") {
    if (is.null(k)) k <- min(n_times, 10)
    if (k < 4) stop("k must be at least 4")

    if (bs == "cc") {
      # The knots close the curve at 0 and 24h. Without them mgcv would close it at the first and last sampled timepoint.
      fit <- gam(value ~ s(time, bs = "cc", k = k), data = d, weights = w, knots = list(time = c(0, period)),
                 method = "REML", ...)
    } else {
      k3 <- 3 * k
      fit <- gam(value ~ s(time, bs = bs, k = k3), data = copied, weights = w, method = "REML", ...)
    }
    pred <- predict(fit, grid, se.fit = TRUE, type = "response")
    crit <- qnorm((1 + level) / 2)
  }

  if (method == "loess") {
    if (!is.numeric(span) || length(span) != 1 || is.na(span) || span <= 0 || span > 1) {
      stop("span must be a single number larger than 0 and at most 1")
    }
    # There are three copies of the data, so divide by three to have the span relative to one period
    args <- list(...)
    if (is.null(args$control)) {
      # The exact calculation is very slow for large data, see ?loess.control
      args$control <- loess.control(trace.hat = if (nrow(copied) > 1000) "approximate" else "exact")
    }
    copied_weights <- copied$w
    fit <- do.call(loess, c(list(value ~ time, data = copied, weights = copied_weights, span = span / 3), args))
    if (!se) {
      return(data.frame(time = grid$time, value = as.numeric(predict(fit, grid)), lower = NA_real_, upper = NA_real_))
    }
    pred <- predict(fit, grid, se = TRUE)
    crit <- qt((1 + level) / 2, pred$df)
  }

  if (method == "cosinor") {
    fit <- lm(value ~ sin(2 * pi * time / period) + cos(2 * pi * time / period), data = d, weights = w, ...)
    pred <- predict(fit, grid, se.fit = TRUE)
    crit <- qt((1 + level) / 2, fit$df.residual)
  }

  curve <- as.numeric(pred$fit)
  error <- if (se) crit * as.numeric(pred$se.fit) else NA_real_

  data.frame(time = grid$time, value = curve, lower = curve - error, upper = curve + error)
}

# Column names used in model formulas above, so R CMD check does not look for global variables
utils::globalVariables("w")

#' Add a smooth periodic curve to a ggplot
#'
#' Works like \code{ggplot2::geom_smooth()} but the curve is closed at the end of the period, see
#' \code{\link{circular_smooth}} for the methods. Colours, groups and facets are handled as usual.
#'
#' This function needs the ggplot2 package, which is not installed together with circtools.
#'
#' The curve always covers the full period from 0 to \code{period}. It can be combined with
#' \code{\link{circular_shift}} to start the day at another time.
#'
#' @param mapping,data,position,na.rm,show.legend,inherit.aes See \code{ggplot2::layer()}.
#' @param method,period,span,k,bs,n,level See \code{\link{circular_smooth}}.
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
#' @export
geom_circular_smooth <- function(mapping = NULL, data = NULL, method = c("gam", "loess", "cosinor"), period = 24,
                                 span = 0.75, k = NULL, bs = "cc", n = 200, level = 0.95, se = TRUE,
                                 position = "identity", na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, ...) {
  need_package("ggplot2", "geom_circular_smooth()")

  ggplot2::layer(
    stat = stat_circular_smooth(), geom = "smooth", mapping = mapping, data = data, position = position,
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(
      method = match.arg(method), period = period, span = span, k = k, bs = bs, n = n, level = level, se = se,
      na.rm = na.rm, ...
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
                             bs = "cc", n = 200, level = 0.95, se = TRUE) {
      fit <- circular_smooth(
        time = data$x, value = data$y, method = method, period = period, weights = data$weight,
        span = span, k = k, bs = bs, n = n, level = level, se = se
      )
      curve <- data.frame(x = fit$time, y = fit$value)
      if (se) {
        curve$ymin <- fit$lower
        curve$ymax <- fit$upper
      }
      curve
    }
  )
}
