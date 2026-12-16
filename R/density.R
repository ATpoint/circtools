#' Circular density estimation
#'
#' Kernel density for periodic values such as acrophases. An ordinary density does not know that
#' 23.9 and 0.1 are neighbours and therefore drops at both ends of the day even if most of the data
#' are there.
#'
#' @section How it works:
#' A density puts a small bell curve on every value and adds them up. Close to midnight a part of
#' the bell reaches over the edge of the day and would be lost. Therefore:
#' \enumerate{
#'   \item The data are copied twice, once shifted by one period to the front and once to the rear.
#'   A value of 23.9 then also exists at -0.1, right next to a value of 0.1.
#'   \item \code{stats::density()} is run on all three copies.
#'   \item Only the original period is returned. What the bells lose on one side comes back from the
#'   copy on the other.
#'   \item As only a third of the copied data is in this range, the result is multiplied by three.
#'   The area under the curve over one period is then 1, as for any density.
#' }
#'
#' @section Options:
#' The bandwidth \code{bw} is the width of the bells in hours, and has the largest influence on the
#' result. A small one shows every detail but also noise, a large one is smooth but may merge two
#' groups into one. Set it with \code{density_args = list(bw = 1)}. Other useful options are
#' \code{adjust} to multiply the bandwidth, \code{n} for the number of points, and \code{kernel} for
#' the shape of the bells.
#'
#' @param x Numeric vector.
#' @param from,to Start and end of the period, default 0 and 24. The period is \code{to - from}. Use
#'   for example -12 and 12 to have midnight in the middle.
#' @param weights Optional non-negative weights parallel to \code{x}, for example amplitudes.
#' @param density_args A list with further arguments for \code{stats::density()}, for example
#'   \code{list(bw = 1)}. The default bandwidth is 0.5. Automatic bandwidths such as
#'   \code{list(bw = "SJ")} are calculated on the original data before copying. They assume one main
#'   peak and tend to oversmooth data with a morning and an evening peak.
#'
#' @return A data.frame with the columns \code{time} and \code{density}.
#'
#' @seealso \code{\link{circular_peaks}} to find the maxima of the density.
#'
#' @examples
#' set.seed(1)
#' acrophases <- rnorm(500, mean = 0, sd = 2) %% 24
#'
#' # The ordinary density drops at midnight, the circular one does not
#' plot(circular_density(acrophases), type = "l")
#' lines(density(acrophases, bw = 0.5, from = 0, to = 24), lty = 2)
#'
#' # Weighted by amplitude
#' amplitudes <- runif(500)
#' d <- circular_density(acrophases, weights = amplitudes, density_args = list(bw = 1))
#' head(d)
#'
#' # The bandwidth decides on the level of detail
#' plot(circular_density(acrophases, density_args = list(bw = 0.2)), type = "l")
#' lines(circular_density(acrophases, density_args = list(bw = 2)), lty = 2)
#'
#' # Midnight in the center
#' plot(circular_density(acrophases, from = -12, to = 12), type = "l")
#'
#' @importFrom stats density
#' @export
circular_density <- function(x, from = 0, to = 24, weights = NULL, density_args = list()) {
  if (!is.numeric(x) || length(x) == 0 || any(!is.finite(x))) {
    stop("x must be numeric, without missing values")
  }
  if (!is_number(from) || !is_number(to)) stop("from and to must be single numbers")
  if (from >= to) stop("from must be smaller than to")
  if (!is.list(density_args)) stop("density_args must be a list")
  if (any(c("x", "from", "to", "weights") %in% names(density_args))) {
    stop("x, from, to and weights must be given directly and not in density_args")
  }
  weights <- check_weights(weights, length(x))
  if (anyNA(weights) || sum(weights) == 0) {
    stop("weights must not contain missing values and must not all be zero")
  }

  period <- to - from
  x <- from + wrap(x - from, period)

  if (is.null(density_args$bw)) density_args$bw <- 0.5

  # Automatic bandwidths must be calculated on the original data, as the copies increase the spread.
  # Use the distance to the circular mean, so that a group around midnight is not torn apart.
  if (is.character(density_args$bw)) {
    center <- circular_mean(x, period)
    if (is.na(center)) center <- from
    density_args$bw <- density(circular_distance(x, center, period), bw = density_args$bw)$bw
  }

  # Copy the data to front and rear. The weights of all copies together must be 1.
  h <- do.call(density, c(
    list(
      x = c(x - period, x, x + period), weights = rep(weights, 3) / sum(weights) / 3,
      from = from, to = to
    ),
    density_args
  ))

  # Only one of three copies is inside of the period, so multiply by three for an area of 1
  data.frame(time = h$x, density = h$y * 3)
}

#' Find peaks of a periodic curve
#'
#' Finds the local maxima of a curve that covers one period, such as the output of
#' \code{\link{circular_density}}, including a peak that sits exactly at midnight. Optionally it
#' adds a window around every peak, for example to define morning and evening genes based on the
#' data rather than by hand.
#'
#' @section How it works:
#' A point is a peak if it is higher than the point before and not lower than the point after it.
#' The curve is treated as a ring: the point before the first one is the last one, so a peak at
#' midnight is found like any other. There is no test whether a peak is meaningful. Every small bump
#' counts, so make sure that the curve is smooth enough, or use \code{n} to only get the highest
#' peaks.
#'
#' @param time Numeric vector with the timepoints of the curve, covering one period.
#' @param value Numeric vector with the values of the curve.
#' @param n The number of peaks to return, highest first. Default is all peaks.
#' @param width Optional width of a window centered on each peak.
#' @param period The period, default 24.
#'
#' @return A data.frame with one row per peak, sorted from high to low, and the columns \code{time}
#' and \code{value}. With \code{width} also \code{start} and \code{end}, to be used with
#' \code{\link{circular_intersect}} or \code{\link{circular_rect}}.
#'
#' @examples
#' set.seed(1)
#' acrophases <- c(rnorm(500, 0, 1.5), rnorm(300, 13, 1.5)) %% 24
#' d <- circular_density(acrophases, density_args = list(bw = 1))
#'
#' # The two main peaks with a 6h window around each
#' peaks <- circular_peaks(d$time, d$density, n = 2, width = 6)
#' peaks
#'
#' # A small bandwidth gives many small peaks
#' d2 <- circular_density(acrophases, density_args = list(bw = 0.1))
#' nrow(circular_peaks(d2$time, d2$density))
#'
#' # Number of acrophases in the highest peak
#' sum(circular_intersect(acrophases, c(peaks$start[1], peaks$end[1])))
#'
#' @importFrom utils head
#' @export
circular_peaks <- function(time, value, n = Inf, width = NULL, period = 24) {
  check_period(period)
  if (!is.numeric(time) || !is.numeric(value) || length(time) != length(value)) {
    stop("time and value must be numeric and have the same length")
  }
  if (any(!is.finite(c(time, value)))) stop("time and value must not contain missing values")
  if (diff(range(time)) > period * (1 + 1e-9)) stop("time must not cover more than one period")
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 1) stop("n must be a single number >= 1")
  if (!is.null(width) && (!is_number(width) || width <= 0 || width >= period)) {
    stop("width must be a single number between 0 and the period")
  }

  # 0 and 24 are the same timepoint, so keep only one
  time <- wrap(time, period)
  keep <- !duplicated(round(time / period, 9))
  time <- time[keep]
  value <- value[keep]
  if (length(time) < 3) stop("At least three different timepoints are necessary")

  o <- order(time)
  time <- time[o]
  value <- value[o]

  # A peak is higher than the point before and not lower than the one after.
  # First and last point are neighbours.
  last <- length(value)
  before <- value[c(last, 1:(last - 1))]
  after <- value[c(2:last, 1)]
  is_peak <- value > before & value >= after

  peaks <- data.frame(time = time[is_peak], value = value[is_peak])
  peaks <- head(peaks[order(-peaks$value), ], n)
  rownames(peaks) <- NULL

  if (!is.null(width)) {
    peaks$start <- wrap(peaks$time - width / 2, period)
    peaks$end <- wrap(peaks$time + width / 2, period)
  }

  peaks
}
