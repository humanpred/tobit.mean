#' Judge each value against the rest of its unit under a censored mixed model
#'
#' For each value that entered a converged fit of [mmrm_tobit()], computes the
#' probability of a value as extreme given the other values of its unit, and
#' flags those whose adjusted probability is below `alpha`.
#'
#' @section The test:
#' For each value, the distribution of its modeled value given the other
#' values of its unit is computed under the fitted model.  Given only
#' quantified values it is normal; given censored values as well, its
#' distribution function is the ratio of two multivariate normal probabilities,
#' computed exactly as in the likelihood of [mmrm_tobit()].  A quantified
#' value's p-value is twice the smaller tail probability of its value; a
#' censored value's is the probability of being beyond its limit (below a
#' lower limit, above an upper one), which is small only where the model
#' expects a quantified value.  The parameters are
#' the fit to all values, including the one being tested, so an extreme value
#' widens the variance it is judged against and the test errs towards not
#' flagging.
#'
#' @section The adjustment:
#' The values of one group (one row of `fits`) are tested as one family, step
#' by step.  The value with the smallest p-value is compared with `alpha`
#' divided by the number of values still being tested (Holm's procedure, the
#' default), by the number in the family (`"bonferroni"`), or by one
#' (`"none"`).  If it is below, it is flagged and taken out of the values its
#' unit's others are judged against, and those others are tested again; then
#' the next smallest is compared, and so on until one is not below.  Taking a
#' flagged value out matters: a value far below its unit drags the expectation
#' for its neighbors down with it, and judged against it they would look high.
#'
#' Holm's procedure controls the probability of flagging any value of a
#' well-fitted group at `alpha`, as Bonferroni's does, and is never less
#' powerful.  `p_adjusted` is the adjusted p-value in the order the values were
#' tested, so a value is flagged exactly when it is below `alpha`.
#'
#' @param object The result of [mmrm_tobit()].
#' @param alpha The adjusted p-value below which a value is flagged.
#' @param adjust The multiplicity adjustment within each group: `"holm"`,
#'   `"bonferroni"`, or `"none"`.
#' @return A data frame with one row per value given to [mmrm_tobit()], in its
#'   order: the group's values, `unit`, `time`, `x`, `censored`, `above_upper`
#'   (whether `x` is censored at its upper limit), `assessed`
#'   (whether the value entered a `"converged"` fit and was tested),
#'   `reference` (the conditional mean of the modeled value given the unit's
#'   other values; with `log_x = TRUE`, its exponential, which is the
#'   conditional median of `x`, not its mean), `p_value`, `p_adjusted`, and
#'   `flagged`.  The last four are `NA` for a value that was not assessed.
#'
#'   In a unit with a flagged value, the `reference` and `p_value` of its other
#'   values are those of the retest without the flagged value, not of the first
#'   test (a neighbor's p-value may fall, for example from 0.65 to 0.12, once a
#'   low value no longer drags its expectation down).  A unit with a single
#'   modeled value has no rest: the value is judged against the marginal
#'   distribution at its time.
#' @family Censored Mixed Models
#' @examplesIf requireNamespace("mvtnorm", quietly = TRUE)
#' set.seed(1)
#' times <- c(1, 2, 4, 8)
#' d <- expand.grid(time = times, subject = sprintf("S%02d", 1:30))
#' eta <- rnorm(30, sd = 0.4)
#' d$conc <- exp(
#'   log(c(5, 8, 3, 0.8))[match(d$time, times)] +
#'     eta[match(d$subject, unique(d$subject))] +
#'     rnorm(nrow(d), sd = 0.2)
#' )
#' d$conc[d$conc < 0.5] <- 0
#' # A value twenty-fold below the rest of its profile
#' d$conc[d$subject == "S07" & d$time == 2] <- d$conc[d$subject == "S07" & d$time == 2]/20
#' fit <- mmrm_tobit(
#'   d$conc, unit = d$subject, time = d$time, lower = 0.5, log_x = TRUE,
#'   covariance = "csh"
#' )
#' out <- outlier_tobit(fit)
#' out[which(out$flagged), ]
#' @export
outlier_tobit <- function(object, alpha=0.05, adjust=c("holm", "bonferroni", "none")) {
  adjust <- match.arg(adjust)
  tobit_check(inherits(object, "mmrm_tobit"), "tobit_mean_error_not_mmrm_tobit")
  tobit_check(
    is.numeric(alpha) && length(alpha) == 1 && !is.na(alpha) && alpha >= 0 && alpha <= 1,
    "tobit_mean_error_alpha_invalid"
  )
  if (any(object$fits$assessed)) {
    mmrm_tobit_require_mvtnorm()
  }
  values <- object$values
  n <- nrow(values)
  reference <- rep(NA_real_, n)
  p_value <- rep(NA_real_, n)
  p_adjusted <- rep(NA_real_, n)
  flagged <- rep(NA, n)
  for (g in which(object$fits$assessed)) {
    times <- object$times
    rows <- which(values$fit == g & values$modeled)
    units <- mmrm_tobit_units(values, rows, times$time[times$fit == g & times$modeled])
    tests <- outlier_tobit_group(units, object$mean[[g]], object$sigma[[g]], alpha=alpha, adjust=adjust)
    reference[tests$row] <- if (object$log_x) exp(tests$expected) else tests$expected
    p_value[tests$row] <- tests$p_value
    p_adjusted[tests$row] <- tests$p_adjusted
    flagged[tests$row] <- tests$flagged
  }
  ret <- cbind(
    object$fits[values$fit, object$group_names, drop=FALSE],
    list2DF(
      list(
        unit=values$unit, time=values$time, x=values$x, censored=values$censored,
        above_upper=values$above_upper, assessed=!is.na(p_value), reference=reference, p_value=p_value, p_adjusted=p_adjusted,
        flagged=flagged
      ),
      nrow=n
    )
  )
  row.names(ret) <- NULL
  ret
}

#' Every value of one group, tested step by step
#'
#' @param units The group's units, from \code{mmrm_tobit_units()}
#' @param mu,sigma The fitted mean and covariance of the modeled times
#' @inheritParams outlier_tobit
#' @return A data frame with one row per value, in unit and time order:
#'   \code{unit} (its position in \code{units}), \code{j} (its position in
#'   the unit), \code{row} (of \code{values}), \code{expected} (the
#'   conditional mean of the modeled value), \code{p_value}, \code{flagged},
#'   and \code{p_adjusted}
#' @keywords internal
#' @noRd
outlier_tobit_group <- function(units, mu, sigma, alpha, adjust) {
  tests <- do.call(
    rbind,
    lapply(X=seq_along(units), FUN=outlier_tobit_unit_tests, units=units, mu=mu, sigma=sigma)
  )
  m <- nrow(tests)
  flagged <- rep(FALSE, m)
  order <- integer(0)
  repeat {
    remaining <- which(!flagged)
    if (length(remaining) == 0) {
      break
    }
    k <- remaining[which.min(tests$p_value[remaining])]
    size <- switch(adjust, holm=length(remaining), bonferroni=m, none=1L)
    if (tests$p_value[k]*size >= alpha) {
      break
    }
    flagged[k] <- TRUE
    order <- c(order, k)
    tests <- outlier_tobit_retest(tests, flagged, tests$unit[k], units, mu, sigma)
  }
  tests$flagged <- flagged
  tests$p_adjusted <- outlier_tobit_adjusted(tests$p_value, order, adjust)
  tests
}

#' Every value of one unit tested against the rest of the unit
#' @param ui The position of the unit in \code{units}
#' @inheritParams outlier_tobit_group
#' @return The unit's rows of the data frame of \code{outlier_tobit_group()}
#' @keywords internal
#' @noRd
outlier_tobit_unit_tests <- function(ui, units, mu, sigma) {
  u <- units[[ui]]
  n <- length(u$k)
  ret <- data.frame(
    unit=rep(ui, n), j=seq_len(n), row=u$row,
    expected=rep(NA_real_, n), p_value=rep(NA_real_, n)
  )
  for (j in seq_len(n)) {
    got <- outlier_tobit_one_test(u, j, mu, sigma)
    ret$p_value[j] <- got$p
    ret$expected[j] <- got$expected
  }
  ret
}

#' After a value is flagged, the rest of its unit tested again without it
#' @param tests The data frame of \code{outlier_tobit_group()}
#' @param flagged Which rows of \code{tests} are flagged
#' @param ui The position of the unit of the value just flagged
#' @inheritParams outlier_tobit_group
#' @return \code{tests}, updated
#' @keywords internal
#' @noRd
outlier_tobit_retest <- function(tests, flagged, ui, units, mu, sigma) {
  mine <- which(tests$unit == ui)
  excluded <- flagged[mine]
  for (i in mine[!excluded]) {
    got <- outlier_tobit_one_test(units[[ui]], tests$j[i], mu, sigma, excluded=excluded)
    tests$p_value[i] <- got$p
    tests$expected[i] <- got$expected
  }
  tests
}

#' Adjusted p-values in the order the values were tested
#'
#' The flagged values as they were flagged, then the rest from the smallest.
#' Holm's are cumulative maxima, so a value is flagged exactly when its
#' adjusted value is below alpha.
#'
#' @param p The p-values
#' @param order The positions of the flagged values, in the order flagged
#' @inheritParams outlier_tobit
#' @return The adjusted p-values
#' @keywords internal
#' @noRd
outlier_tobit_adjusted <- function(p, order, adjust) {
  m <- length(p)
  if (identical(adjust, "none")) {
    return(p)
  }
  if (identical(adjust, "bonferroni")) {
    return(pmin(1, p*m))
  }
  rest <- setdiff(seq_len(m), order)
  sequence <- c(order, rest[order(p[rest], method="radix")])
  ret <- numeric(m)
  ret[sequence] <- pmin(1, cummax(p[sequence]*(m - seq_len(m) + 1)))
  ret
}

#' One value against the rest of its unit
#'
#' @param u The unit, from \code{mmrm_tobit_unit()}
#' @param j The position of the value in the unit
#' @param excluded Which values of the unit to leave out (already flagged), as
#'   though they had not been taken
#' @inheritParams outlier_tobit_group
#' @return A list: \code{p} (the p-value) and \code{expected} (the conditional
#'   mean of the modeled value)
#' @keywords internal
#' @noRd
outlier_tobit_one_test <- function(u, j, mu, sigma, excluded=rep(FALSE, length(u$k))) {
  others <- setdiff(seq_along(u$k), c(j, which(excluded)))
  quantified <- others[!u$cens[others]]
  censored <- others[u$cens[others]]
  given <- u$k[quantified]
  target <- c(u$k[j], u$k[censored])
  z <- NULL
  r <- NULL
  if (length(given) > 0) {
    r <- chol(sigma[given, given, drop=FALSE])
    z <- backsolve(r, u$y[quantified] - mu[given], transpose=TRUE)
  }
  cond <- mmrm_tobit_conditional(target, given, z, r, mu, sigma)
  rest_sign <- u$sign[censored]
  limits <- u$y[censored]
  below_rest <-
    if (length(censored) > 0) {
      rest <- mmrm_tobit_oriented(list(mean=cond$mean[-1], sigma=cond$sigma[-1, -1, drop=FALSE]), rest_sign)
      mmrm_tobit_log_prob_below(rest_sign*limits, rest$mean, rest$sigma, precise=TRUE)
    } else {
      0
    }
  expected <- unname(cond$mean[1])
  if (u$cens[j]) {
    return(list(p=outlier_tobit_tail(u$sign[j], u$y[j], limits, rest_sign, cond, below_rest), expected=expected))
  }
  lower <- outlier_tobit_tail(1, u$y[j], limits, rest_sign, cond, below_rest)
  upper <- outlier_tobit_tail(-1, u$y[j], limits, rest_sign, cond, below_rest)
  list(p=min(1, 2*min(lower, upper)), expected=expected)
}

#' One tail of a value given the rest of its unit
#'
#' \code{P(sign*Y <= sign*y)} given the quantified values and the censored
#' values beyond their limits: the probability of the value and the censored
#' values together, over that of the censored values alone.
#'
#' @param sign 1 for the lower tail, -1 for the upper
#' @param y The value
#' @param limits,rest_sign The limits and signs of the censored values
#' @param cond The conditional distribution of the value (first) and the
#'   censored values given the quantified ones
#' @param below_rest The log-probability of the censored values alone
#' @return The probability, at most 1
#' @keywords internal
#' @noRd
outlier_tobit_tail <- function(sign, y, limits, rest_sign, cond, below_rest) {
  signs <- c(sign, rest_sign)
  oriented <- mmrm_tobit_oriented(cond, signs)
  log_p <- mmrm_tobit_log_prob_below(signs*c(y, limits), oriented$mean, oriented$sigma, precise=TRUE)
  min(1, exp(log_p - below_rest))
}
