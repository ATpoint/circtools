# Internal helpers, not exported ------------------------------------------------------------------

# The period must be one positive number
check_period <- function(period) {
  if (!is.numeric(period) || length(period) != 1 || !is.finite(period) || period <= 0) {
    stop("period must be a single number > 0")
  }
}

# Bring values into the range from 0 (included) to period (excluded)
wrap <- function(x, period) {
  x <- x %% period
  # Floating point: a tiny negative number modulo 24 returns 24 rather than 0
  x[!is.na(x) & period - x < 1e-9 * period] <- 0
  x
}

# Weights must be non-negative and parallel to the data. NULL means equal weights.
check_weights <- function(weights, n) {
  if (is.null(weights)) return(rep(1, n))
  if (!is.numeric(weights) || length(weights) != n) stop("weights must be numeric and have one entry per value")
  if (any(weights < 0, na.rm = TRUE)) stop("weights must not be negative")
  weights
}

# Mean sine and cosine, the basis for both circular mean and circular variance
mean_vector <- function(x, period, weights, na.rm) {
  check_period(period)
  if (!is.numeric(x)) stop("x must be numeric")
  weights <- check_weights(weights, length(x))

  if (na.rm) {
    keep <- !is.na(x) & !is.na(weights)
    x <- x[keep]
    weights <- weights[keep]
  }
  if (length(x) == 0) return(c(sin = NA_real_, cos = NA_real_))

  angle <- 2 * pi * x / period
  c(sin = sum(weights * sin(angle)), cos = sum(weights * cos(angle))) / sum(weights)
}

# Packages that are only necessary for some functions are not installed automatically
need_package <- function(package, what) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(what, " needs the package ", package, ", please install it first", call. = FALSE)
  }
}
