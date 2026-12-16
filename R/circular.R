#' Circular distance between timepoints
#'
#' The shortest way around the clock from \code{y} to \code{x}. Positive values mean that \code{x}
#' is later than \code{y}, negative values that it is earlier. For example, 1 and 23 are two hours
#' apart on a 24h clock, not 22.
#'
#' @section How it works:
#' \code{(x - y) \%\% period} is the number of hours one has to walk clockwise from \code{y} to
#' \code{x}, so always a value from 0 to 24. If this is more than half of the clock it is shorter to
#' walk in the other direction. Then the period is subtracted, which gives the shorter way with a
#' negative sign. For \code{x = 23} and \code{y = 1} these are 22h clockwise, or
#' \code{22 - 24 = -2}h.
#'
#' Values may lie outside of 0 to \code{period}, for example when a time course covers several days.
#' Two values exactly half a period apart are equally far in both directions, and the distance is
#' then reported as positive.
#'
#' @param x,y Numeric vectors of the same length, or one of them a single value.
#' @param period The period, default 24.
#' @param absolute Logical, whether to return the distance without direction.
#'
#' @return A numeric vector with values between \code{-period / 2} and \code{period / 2}. \code{NA}
#' in, \code{NA} out.
#'
#' @examples
#' # x is 2h later than y
#' circular_distance(x = 1, y = 23)
#'
#' # x is 5h earlier than y
#' circular_distance(x = 15, y = 20)
#'
#' # Many values against one reference, without direction
#' circular_distance(x = c(22, 1, 5, 13), y = 23, absolute = TRUE)
#'
#' @export
circular_distance <- function(x, y, period = 24, absolute = FALSE) {
  check_period(period)
  if (!is.numeric(x) || !is.numeric(y)) stop("x and y must be numeric")
  if (length(x) != length(y) && length(x) != 1 && length(y) != 1) {
    stop("x and y must have the same length, or one of them must be a single value")
  }

  # Hours clockwise from y to x. If it is more than half of the clock go the other way.
  d <- wrap(x - y, period)
  d <- ifelse(d > period / 2, d - period, d)

  if (absolute) abs(d) else d
}

#' Absolute circular distance of one value to many references
#'
#' A shorthand for \code{circular_distance(reference, query, absolute = TRUE)}.
#'
#' @param query A single numeric value.
#' @param reference A numeric vector.
#' @param period The period, default 24.
#'
#' @return A numeric vector parallel to \code{reference}.
#'
#' @examples
#' # Which of the sampled timepoints is closest to an acrophase of 23.5?
#' timepoints <- c(1, 5, 9, 13, 17, 21)
#' d <- circular_distance_reference(query = 23.5, reference = timepoints)
#' d
#' timepoints[which.min(d)]
#'
#' @export
circular_distance_reference <- function(query, reference, period = 24) {
  if (length(query) != 1) stop("query must be a single value")
  circular_distance(x = reference, y = query, period = period, absolute = TRUE)
}

#' Test whether timepoints fall into a time window
#'
#' The window may cross midnight. Its lower limit is included, its upper limit is not, so that
#' neighbouring windows such as 23-5 and 5-11 never share a value.
#'
#' @section How it works:
#' The clock is turned so that the window opens at 0. A value is inside if the time since opening is
#' smaller than the width of the window. For the window 23 to 5 the width is 6h. An acrophase of 1
#' is 2h after opening, so inside. An acrophase of 22 is 23h after opening, so outside. In this way
#' midnight needs no special treatment.
#'
#' @param query Numeric vector, for example acrophases.
#' @param window Two numbers, the start and the end of the window.
#' @param period The period, default 24.
#'
#' @return A logical vector parallel to \code{query}. \code{NA} in, \code{NA} out.
#'
#' @examples
#' # An acrophase of 1 is inside of the window from 23 to 5
#' circular_intersect(query = 1, window = c(23, 5))
#'
#' # Many values at once. The start is included, the end is not.
#' circular_intersect(query = c(22, 23, 1, 5, 12), window = c(23, 5))
#'
#' @export
circular_intersect <- function(query, window, period = 24) {
  check_period(period)
  if (!is.numeric(query)) stop("query must be numeric")
  if (!is.numeric(window) || length(window) != 2 || any(!is.finite(window))) {
    stop("window must be two finite numbers")
  }
  if (window[1] == window[2]) stop("The two window values are the same")
  if (abs(window[2] - window[1]) > period) stop("window must not be longer than the period")

  # Hours since the window opened, for the query and for the end of the window
  since_start <- wrap(query - window[1], period)
  width <- wrap(window[2] - window[1], period)

  # 0 to 24 is the entire day
  if (width == 0) width <- period

  since_start < width
}

#' Circular mean
#'
#' The mean of periodic values such as acrophases. The ordinary mean of 23 and 1 is 12, which is the
#' opposite side of the clock. The circular mean is 0.
#'
#' @section How it works:
#' Every value is turned into an arrow of length one that points from the center of the clock to
#' this time. The end of the arrow has the coordinates sine and cosine of the angle. These
#' coordinates are averaged, which is safe because they do not jump at midnight, and gives an
#' average arrow. Its direction, calculated with \code{atan2()}, is the circular mean. Its length
#' tells how well the values agree, see \code{\link{circular_variance}}. With weights some arrows
#' count more than others.
#'
#' If the arrows cancel each other out, for example with 0 and 12, then there is no mean direction
#' and \code{NA} is returned.
#'
#' @param x Numeric vector.
#' @param period The period, default 24.
#' @param weights Optional non-negative weights parallel to \code{x}, for example amplitudes.
#' @param na.rm Logical, whether to remove missing values.
#'
#' @return A single number from 0 to \code{period}.
#'
#' @seealso \code{\link{circular_variance}} for the spread around the mean.
#'
#' @examples
#' acrophases <- c(22, 23, 1, 3)
#' mean(acrophases)
#' circular_mean(acrophases)
#'
#' # Genes with large amplitudes count more
#' circular_mean(acrophases, weights = c(0.2, 0.2, 1, 2))
#'
#' @export
circular_mean <- function(x, period = 24, weights = NULL, na.rm = FALSE) {
  m <- mean_vector(x, period, weights, na.rm)
  if (anyNA(m) || sqrt(sum(m^2)) < 1e-9) return(NA_real_)
  wrap(atan2(m[["sin"]], m[["cos"]]) * period / (2 * pi), period)
}

#' Circular variance
#'
#' Measures how spread out periodic values are, from 0 (all values identical) to 1 (no common
#' direction).
#'
#' It is one minus the mean resultant length, so one minus the length of the average arrow when
#' every value is drawn as an arrow of length one on the clock. A value close to 1 does not prove
#' that the data are uniform: two equally large groups at opposite times, such as a morning and an
#' evening group, also cancel each other out.
#'
#' @inheritParams circular_mean
#'
#' @return A single number between 0 and 1.
#'
#' @examples
#' # The same spread around midnight and around noon
#' circular_variance(c(22, 23, 1, 2))
#' circular_variance(c(10, 11, 13, 14))
#'
#' # The ordinary variance is fooled by midnight
#' var(c(22, 23, 1, 2))
#' var(c(10, 11, 13, 14))
#'
#' @export
circular_variance <- function(x, period = 24, weights = NULL, na.rm = FALSE) {
  m <- mean_vector(x, period, weights, na.rm)
  if (anyNA(m)) return(NA_real_)
  max(0, 1 - sqrt(sum(m^2)))
}

#' Move the origin of the clock
#'
#' Plots of the day usually start at 0, which cuts through everything that happens around midnight.
#' This function moves the cut to another time: \code{origin} becomes 0 and all other values follow.
#'
#' @section How it works:
#' The new value is the time that has passed since \code{origin}, so
#' \code{(x - origin) \%\% period}. With an origin of 18, a value of 23 becomes 5, and a value of 1
#' becomes 7. The order around the clock and all distances stay the same.
#'
#' As ggplot2 then sees the shifted values, the axis has to be translated back: shift the breaks in
#' the same way and label them with the original times, see the examples.
#' \code{circular_shift(x, -origin)} reverses the shift.
#'
#' @param x Numeric vector.
#' @param origin The time that becomes 0.
#' @param period The period, default 24.
#'
#' @return Numeric vector with values from 0 (included) to \code{period} (excluded).
#'
#' @examples
#' # Start the day at 18
#' shifted <- circular_shift(c(18, 23, 1, 5), origin = 18)
#' shifted
#' circular_shift(shifted, origin = -18)
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # In a plot, shift data and breaks, and label the breaks with the original times
#' library(ggplot2)
#' d <- data.frame(acrophase = c(21, 22, 23, 0, 1, 2, 3), amplitude = c(1, 2, 3, 4, 3, 2, 1))
#' breaks <- seq(0, 20, 4)
#' ggplot(d, aes(x = circular_shift(acrophase, 12), y = amplitude)) +
#'   geom_point() +
#'   scale_x_continuous(limits = c(0, 24), breaks = circular_shift(breaks, 12), labels = breaks)
#'
#' @export
circular_shift <- function(x, origin, period = 24) {
  check_period(period)
  if (!is.numeric(x)) stop("x must be numeric")
  if (!is_number(origin)) stop("origin must be a single number")
  wrap(x - origin, period)
}

#' Rectangles for highlighting time windows in plots
#'
#' Returns the coordinates to shade a time window, for example the night or a morning window. If the
#' window runs over the edge of the plot it is split into two rectangles.
#'
#' @section How it works:
#' A rectangle in ggplot2 needs \code{xmin} to be smaller than \code{xmax}, which is not the case
#' for a window from 23 to 5. The function first calculates where the window starts in the plot,
#' depending on \code{origin}, and how long it is. If start plus length is still inside of the plot,
#' then one rectangle is sufficient. If not, the first rectangle goes from the start to the right
#' edge, and the second one continues at the left edge with the remaining length. For 23 to 5 these
#' are 23 to 24 and 0 to 5. The column \code{window} tells which rectangles belong together, so they
#' can have the same colour.
#'
#' @param from,to Start and end of the window. Can be vectors for several windows. A window must not
#'   be longer than the period, and 0 to 24 is the entire day.
#' @param origin The origin of the plot if it was moved with \code{\link{circular_shift}}.
#' @param period The period, default 24.
#'
#' @return A data.frame with the columns \code{window} (number of the input window), \code{xmin} and
#' \code{xmax}, to be used with \code{ggplot2::geom_rect()}.
#'
#' @examples
#' # 23 to 5 crosses midnight, so two rectangles are necessary
#' circular_rect(from = 23, to = 5)
#'
#' # One is sufficient if the plot starts at 18
#' circular_rect(from = 23, to = 5, origin = 18)
#'
#' # Several windows at once
#' circular_rect(from = c(23, 11), to = c(5, 17))
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # Shade the night behind a curve
#' library(ggplot2)
#' curve <- cosinor_curve(amplitude = 1, acrophase = 20)
#' ggplot(curve, aes(x = time, y = value)) +
#'   geom_rect(
#'     data = circular_rect(from = 12, to = 24), inherit.aes = FALSE, alpha = 0.2,
#'     aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf)
#'   ) +
#'   geom_line()
#'
#' @export
circular_rect <- function(from, to, origin = 0, period = 24) {
  check_period(period)
  if (!is.numeric(from) || !is.numeric(to) || any(!is.finite(c(from, to)))) {
    stop("from and to must be numeric, without missing values")
  }
  if (length(from) != length(to)) stop("from and to must have the same length")
  if (any(abs(to - from) > period)) stop("A window must not be longer than the period")
  if (any(from == to)) stop("from and to must not be the same")

  rects <- lapply(seq_along(from), function(i) {
    # Where does the window start in the plot, and how long is it?
    xmin <- circular_shift(from[i], origin, period)
    width <- wrap(to[i] - from[i], period)
    if (width == 0) width <- period
    xmax <- xmin + width

    if (xmax <= period) {
      data.frame(window = i, xmin = xmin, xmax = xmax)
    } else {
      # Over the right edge: draw up to the edge, and continue on the left
      data.frame(window = i, xmin = c(xmin, 0), xmax = c(period, xmax - period))
    }
  })

  do.call(rbind, rects)
}

#' Sliding windows around the clock
#'
#' Creates equally spaced, optionally overlapping windows that cover the entire period, including
#' those that cross midnight. A typical use is to test genes for enriched pathways window by window.
#'
#' The number of windows is \code{period / step}. With \code{step = width}, the default, every
#' timepoint is in exactly one window. With a smaller \code{step} the windows overlap and every
#' timepoint is in \code{width / step} windows, which gives a smoother picture but means that
#' neighbouring windows are not independent. With a larger \code{step} there are gaps.
#'
#' @param width Width of each window.
#' @param step Distance between the starts of two neighbouring windows. Must divide the period
#'   without remainder. Windows overlap if \code{step} is smaller than \code{width}.
#' @param start Start of the first window.
#' @param period The period, default 24.
#'
#' @return A data.frame with the columns \code{window} (a label), \code{start}, \code{end} and
#' \code{center}.
#'
#' @seealso \code{\link{circular_intersect}} to assign values to the windows.
#'
#' @examples
#' windows <- circular_windows(width = 6, step = 6, start = 23)
#' windows
#'
#' # Overlapping windows
#' circular_windows(width = 6, step = 3, start = 23)
#'
#' # Split acrophases by window
#' acrophases <- c(a = 0.5, b = 4, c = 12, d = 23.5)
#' sapply(split(windows, windows$window), function(w) {
#'   names(acrophases)[circular_intersect(acrophases, c(w$start, w$end))]
#' }, simplify = FALSE)
#'
#' @export
circular_windows <- function(width, step = width, start = 0, period = 24) {
  check_period(period)
  for (i in list(width, step)) {
    if (!is_number(i) || i <= 0) stop("width and step must be single numbers > 0")
  }
  if (width >= period) stop("width must be smaller than the period")
  if (!is_number(start)) stop("start must be a single number")

  n <- period / step
  if (abs(n - round(n)) > 1e-9) stop("step must divide the period without remainder")

  start <- wrap(start + step * (seq_len(round(n)) - 1), period)
  end <- wrap(start + width, period)

  data.frame(
    window = paste(signif(start, 4), signif(end, 4), sep = "-"),
    start = start, end = end, center = wrap(start + width / 2, period)
  )
}

#' Convert radians to time
#'
#' Functions such as \code{atan2()} return the acrophase as an angle. This converts it to hours, or
#' whatever unit the period has.
#'
#' @param x Numeric vector of angles in radians. Negative angles and angles beyond one full circle
#'   are allowed.
#' @param period The period, default 24.
#'
#' @return Numeric vector with values from 0 (included) to \code{period} (excluded).
#'
#' @examples
#' # Half a circle is 12h
#' rad2period(pi)
#'
#' # atan2() returns negative angles for the second half of the day
#' angle <- atan2(-1, 0)
#' angle
#' rad2period(angle)
#'
#' @export
rad2period <- function(x, period = 24) {
  check_period(period)
  if (!is.numeric(x)) stop("x must be numeric")
  wrap(x / (2 * pi) * period, period)
}
