# Internal calculation functions ####

#' Estimate the log-likelihood for the gamma/delta transformed convex parameters
#' for tobit regression
#'
#' @details \code{beta = delta/gamma} and \code{sigma^2 = gamma^-2}.  The
#'   estimation is based on the convex reformulation of the likelihood function
#'   described in Olsen 1978.
#'
#' @param param c(gamma, delta) see details
#' @param x The vector of values
#' @param lower_limit,upper_limit The vector lower and upper limits for censoring
#' @param mask_lower,mask_between,mask_upper Boolean masks indicating if the
#'   value is below the lower limit, a point value, or above the upper limit
#' @param distribution The distribution to use.  For \code{"t"}, the degrees of
#'   freedom are \code{length(x)}.
#' @return The negative log-likelihood as a numeric scalar
#' @references Olsen RJ. Note on the Uniqueness of the Maximum Likelihood
#'   Estimator for the Tobit Model. Econometrica. 1978;46(5):1211-1215.
#'   \doi{10.2307/1911445}
#' @keywords internal
negLogLik_tobit <- function(param, x,
                            lower_limit, upper_limit,
                            mask_lower, mask_between, mask_upper,
                            distribution=c("t", "norm")) {
  # Input checks
  distribution <- match.arg(distribution)
  internal <- "tobit_mean_error_internal"
  tobit_check(length(x) == length(lower_limit), internal, detail="length(x) == length(lower_limit) is not TRUE")
  tobit_check(length(x) == length(upper_limit), internal, detail="length(x) == length(upper_limit) is not TRUE")
  tobit_check(length(x) == length(mask_lower), internal, detail="length(x) == length(mask_lower) is not TRUE")
  tobit_check(length(x) == length(mask_between), internal, detail="length(x) == length(mask_between) is not TRUE")
  tobit_check(length(x) == length(mask_upper), internal, detail="length(x) == length(mask_upper) is not TRUE")

  l_x <- length(x)
  tobit_check(
    (sum(mask_lower) + sum(mask_between) + sum(mask_upper)) == l_x,
    internal, detail="mask_lower, mask_between, and mask_upper may not overlap"
  )
  tobit_check(length(param) == 2, internal, detail="param must have exactly 2 values")
  # Parameter extraction
  gamma <- exp(param[1])
  delta <- param[2]

  xtrans_between <- gamma*x[mask_between] - delta
  xtrans_lower <- gamma*lower_limit[mask_lower] - delta
  xtrans_upper <- gamma*upper_limit[mask_upper] - delta
  loglik_i <-
    if (distribution == "norm") {
      c(
        log(gamma) + stats::dnorm(xtrans_between, log=TRUE),
        stats::pnorm(xtrans_lower, log.p=TRUE),
        stats::pnorm(xtrans_upper, lower.tail=FALSE, log.p=TRUE)
      )
    } else if (distribution == "t") {
      c(
        log(gamma) + stats::dt(xtrans_between, df=l_x, log=TRUE),
        stats::pt(xtrans_lower, df=l_x, log.p=TRUE),
        stats::pt(xtrans_upper, df=l_x, lower.tail=FALSE, log.p=TRUE)
      )
    } else {
      tobit_abort(internal, detail=paste0("Invalid distribution, please report this as a bug: ", distribution)) # nocov
    }
  # Calculate the negative likelihood so that we can minimize the function
  return(-sum(loglik_i))
}

#' Gradient of negLogLik_tobit()
#'
#' Supplied to \code{stats::optim()} as \code{gr}.  A finite-difference
#' gradient is not accurate enough near the optimum for the L-BFGS-B line
#' search, which then stops with \code{ABNORMAL_TERMINATION_IN_LNSRCH}
#' depending on the last bits of floating-point rounding.
#'
#' @details With \code{z = gamma*v - delta} for a value or limit \code{v} and
#'   \code{param = c(log(gamma), delta)}, \code{dz/dparam = c(gamma*v, -1)}.
#'   Each term's derivative with respect to \code{z} is the score of the
#'   density (\code{-z} for the normal, \code{-(df + 1)*z/(df + z^2)} for the
#'   t) for a value, \code{f(z)/F(z)} for a lower limit, and
#'   \code{-f(z)/(1 - F(z))} for an upper limit; a value's term also has
#'   \code{log(gamma)}, adding 1 to its derivative in \code{log(gamma)}.  The
#'   ratios are computed on the log scale so that they stay finite in the
#'   tails.
#'
#' @inheritParams negLogLik_tobit
#' @return The gradient of the negative log-likelihood with respect to
#'   \code{param}, a numeric vector of length 2
#' @keywords internal
#' @noRd
gradNegLogLik_tobit <- function(param, x,
                                lower_limit, upper_limit,
                                mask_lower, mask_between, mask_upper,
                                distribution=c("t", "norm")) {
  distribution <- match.arg(distribution)
  gamma <- exp(param[1])
  delta <- param[2]
  df <- length(x)

  v_between <- x[mask_between]
  v_lower <- lower_limit[mask_lower]
  v_upper <- upper_limit[mask_upper]
  z_between <- gamma*v_between - delta
  z_lower <- gamma*v_lower - delta
  z_upper <- gamma*v_upper - delta
  if (distribution == "norm") {
    dz_between <- -z_between
    dz_lower <- exp(stats::dnorm(z_lower, log=TRUE) - stats::pnorm(z_lower, log.p=TRUE))
    dz_upper <- -exp(stats::dnorm(z_upper, log=TRUE) - stats::pnorm(z_upper, lower.tail=FALSE, log.p=TRUE))
  } else {
    dz_between <- -(df + 1)*z_between/(df + z_between^2)
    dz_lower <- exp(stats::dt(z_lower, df=df, log=TRUE) - stats::pt(z_lower, df=df, log.p=TRUE))
    dz_upper <-
      -exp(stats::dt(z_upper, df=df, log=TRUE) - stats::pt(z_upper, df=df, lower.tail=FALSE, log.p=TRUE))
  }
  d_log_gamma <-
    length(v_between) +
    sum(dz_between*gamma*v_between) + sum(dz_lower*gamma*v_lower) + sum(dz_upper*gamma*v_upper)
  d_delta <- -(sum(dz_between) + sum(dz_lower) + sum(dz_upper))
  # Negative, matching negLogLik_tobit()
  -c(d_log_gamma, d_delta)
}

#' Check inputs x, lower, upper, and na.rm for the mean_tobit set of functions
#'
#' @inheritParams mean_tobit
#' @return A list with names of 'x', 'lower', and 'upper'.  If the result will
#'   be NA (due to all \code{NA} values or some \code{NA} values and
#'   \code{na.rm=FALSE}, then 'x' has class \code{mean_tobit} and can be
#'   considered the final result.  Otherwise, \code{NA} values have been removed
#'   from \code{x} and \code{lower} and \code{upper} are the same length as
#'   \code{x} with the correct elements removed based on the \code{NA} status of
#'   \code{x}.
#' @family mean_tobit Input Checks
#' @keywords internal
#' @noRd
mean_tobit_check_x_lower_upper <- function(x, lower, upper, na.rm) {
  x_clean <- mean_tobit_check_values(x=x, na.rm=na.rm)
  if (inherits(x_clean, what="mean_tobit")) {
    return(list(x=x_clean))
  }
  # No values in x_clean are NA, anymore
  mask_na <- is.na(x)
  tobit_check(is.numeric(lower), "tobit_mean_error_lower_not_numeric")
  tobit_check(all(!is.na(lower)), "tobit_mean_error_lower_missing")
  tobit_check(length(lower) %in% c(1, length(x)), "tobit_mean_error_lower_length")
  tobit_check(is.numeric(upper), "tobit_mean_error_upper_not_numeric")
  tobit_check(all(!is.na(upper)), "tobit_mean_error_upper_missing")
  tobit_check(length(upper) %in% c(1, length(x)), "tobit_mean_error_upper_length")
  tobit_check(all(lower < upper), "tobit_mean_error_limits_not_ordered")
  if (length(lower) != 1) {
    lower <- lower[!mask_na]
  } else {
    lower <- rep(lower, length(x_clean))
  }
  if (length(upper) != 1) {
    upper <- upper[!mask_na]
  } else {
    upper <- rep(upper, length(x_clean))
  }
  list(x=x_clean, lower=lower, upper=upper)
}

#' Check the values of x and na.rm for the mean_tobit set of functions
#'
#' @inheritParams mean_tobit
#' @return If \code{x} is all \code{NA} or if some of \code{x} is \code{NA} and
#'   \code{na.rm=FALSE}, then return a 'mean_tobit' class object with an
#'   \code{NA} value.  Otherwise, clean x of \code{NA} values and return the
#'   cleaned \code{x}.
#' @family mean_tobit Input Checks
#' @keywords internal
#' @noRd
mean_tobit_check_values <- function(x, na.rm) {
  if (inherits(x, what="mean_tobit")) {
    tobit_abort("tobit_mean_error_x_is_mean_tobit")
  }
  if (length(x) == 0) {
    ret <- as_mean_tobit(mu=NA_real_, sd=NA_real_, message="No values were given", status="no_values")
  } else if (all(is.na(x))) {
    ret <- as_mean_tobit(mu=NA_real_, sd=NA_real_, message="All values were NA", status="all_na")
  } else if (any(is.na(x)) && !na.rm) {
    ret <-
      as_mean_tobit(
        mu=NA_real_, sd=NA_real_, message="Some values were NA, and na.rm=FALSE", status="na_not_removed"
      )
  } else {
    ret <- stats::na.omit(x)
  }
  ret
}

#' Location and scale used to standardize data before the tobit optimization
#'
#' Censored values are replaced by their censoring limit, and the mean and
#' standard deviation of the result are the location and scale.  The tobit
#' likelihood is location-scale equivariant, so fitting \code{(x - center)/scale}
#' and back-transforming gives the same estimate while keeping the optimizer's
#' parameters near \code{c(0, 0)}.
#'
#' @inheritParams negLogLik_tobit
#' @param lower,upper The censoring limits (the same length as \code{x})
#' @return A list with elements \code{center} and \code{scale}
#' @keywords internal
#' @noRd
tobit_standardization <- function(x, lower, upper, mask_lower, mask_upper) {
  x_start <- x
  x_start[mask_lower] <- lower[mask_lower]
  x_start[mask_upper] <- upper[mask_upper]
  scale <- stats::sd(x_start)
  if (!(scale > 0)) {
    # All values equal after replacing censored values with their limits; any
    # positive scale works.
    scale <- 1
  }
  list(center=mean(x_start), scale=scale)
}

#' Convert the fitted scale parameter to a standard deviation
#'
#' @param scale The fitted scale parameter
#' @param distribution The distribution used for fitting (\code{"t"} or
#'   \code{"norm"})
#' @param df The degrees of freedom (used and checked only for the t
#'   distribution)
#' @return The standard deviation; \code{NA} for the t distribution when
#'   \code{df <= 2} because its variance is not finite.
#' @keywords internal
#' @noRd
tobit_sd_from_scale <- function(scale, distribution=c("t", "norm"), df) {
  distribution <- match.arg(distribution)
  if (distribution == "norm") {
    return(scale)
  }
  tobit_check(
    length(df) == 1 && !is.na(df) && df > 0,
    "tobit_mean_error_internal", detail="'df' must be a single, positive, non-NA number"
  )
  if (df > 2) {
    scale*sqrt(df/(df - 2))
  } else {
    NA_real_
  }
}

#' Convert an error from stats::optim() into a failed-convergence result
#'
#' @param e The error condition
#' @return A list shaped like the parts of the \code{stats::optim()} result that
#'   \code{mean_tobit()} uses, with \code{error = TRUE}
#' @keywords internal
#' @noRd
tobit_optim_error <- function(e) {
  list(convergence=-1L, message=conditionMessage(e), error=TRUE)
}
