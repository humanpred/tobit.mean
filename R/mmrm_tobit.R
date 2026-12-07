# A censored mixed model for repeated measures.
#
# Within one group, the values of a unit across the times are modeled as
# multivariate normal: a mean for every time, and a covariance across the
# times.  A censored value is left- or right-censored at its limit, never set
# to a number.  Each unit's likelihood is exact: the density of its quantified
# values, times the probability that its censored values lie beyond their
# limits given the quantified ones.
#
# The model is fitted by maximum likelihood with `stats::optim()`, given the
# gradient of mmrm_tobit_gradient.R, on an unconstrained parameterization, so
# every candidate parameter vector is a valid model: log-standard-deviations,
# a log-Cholesky factor for the unstructured covariance, and a transformed
# correlation for the others.  The values are standardized before fitting (as
# mean_tobit() does), so the optimizer works near unit scale whatever the
# units of the data.

#' Covariance structures that mmrm_tobit() fits
#' @keywords internal
#' @noRd
mmrm_tobit_structures <- c("unstructured", "ar1", "ar1h", "cs", "csh")

#' Fit a censored mixed model for repeated measures
#'
#' Fits, within each group, a model with a mean at every time and a
#' multivariate normal covariance of a unit's values across the times (a mixed
#' model for repeated measures), in which a value at or below its lower limit
#' is left-censored there and one at or above its upper limit is
#' right-censored there.  The fit is by exact maximum likelihood.
#' Unlike that of [mean_tobit()], this likelihood need not have a single
#' maximum (a multivariate normal likelihood with incomplete data can have
#' several), so the fit is the maximum the optimizer reaches from starting
#' values computed from the data.  To
#' judge each value against the rest of its unit under the fitted model, give
#' the result to [outlier_tobit()].
#'
#' @section The likelihood:
#' For one unit with quantified values \eqn{y_Q} and censored values at limits
#' \eqn{c_C}, the likelihood is
#' \deqn{\phi(y_Q; \mu_Q, \Sigma_{QQ}) \times P(Y_C < c_C \mid Y_Q = y_Q),}
#' the second factor a multivariate normal probability under the conditional
#' mean and covariance.  It is computed with `stats::pnorm()` for one censored
#' value, `mvtnorm::pmvnorm()` with the deterministic `TVPACK` algorithm for
#' two or three, and `mvtnorm::lpmvnorm()` on a fixed quasi-random lattice for
#' more.  None of them draws random numbers, so the likelihood is the same
#' function of the parameters at every evaluation and the fit is reproducible.
#' Values at times that are not modeled, and missing values, do not enter it.
#' Units are independent of each other.
#'
#' @section Covariance structures:
#' * `"unstructured"`: every variance and covariance free, through a Cholesky
#'   factor with a log diagonal.  It needs more units than modeled times, and
#'   every pair of modeled times observed together in at least three units;
#'   otherwise the fit is refused with an error of class
#'   `tobit_mean_error_unidentifiable`.  It is never replaced by another
#'   structure without being asked.
#' * `"ar1"`, `"ar1h"`: first-order autoregressive correlation over the order
#'   of the modeled times, \eqn{\rho^{|i-j|}}, with one variance or (`h`) a
#'   variance per time.
#' * `"cs"`, `"csh"`: compound symmetry, one correlation between every pair
#'   of times, with one variance or a variance per time.  For \eqn{k} times the
#'   correlation lies between \eqn{-1/(k-1)} and 1, the range in which the
#'   matrix is positive definite.
#'
#' The order of the times is that of `sort(unique(time), method = "radix")`:
#' numeric order for numbers, the order of the levels for a factor, and the C
#' locale's order for character strings, which sorts as text (`"1"`, `"10"`,
#' `"2"`).  Only the autoregressive structures depend on it: for `"ar1"` and
#' `"ar1h"`, give `time` as a number or as a factor with its levels in the
#' intended order.
#'
#' @section Which times are modeled:
#' A time is modeled in a group when at least `min_quantified` units have a
#' quantified value there and those are at least `min_fraction` of the units
#' with a value there.  A time that is nearly all censored carries almost no
#' information about its mean and variance, and would make the fit unstable.
#' The `times` element of the result says which times were modeled.
#'
#' @section The status of a group:
#' Each group has a `status`, one of [tobit_status_codes]:
#' * `"na_not_removed"`: some values were `NA` and `na.rm` is `FALSE`.
#' * `"all_na"`: every value was `NA`.
#' * `"all_below_lower"`, `"all_above_upper"`, `"none_between"`: every value
#'   was censored, all at the lower limit, all at the upper limit, or some at
#'   each.
#' * `"too_few_units"`: fewer than two units, so nothing varies between units.
#' * `"too_few_times"`: fewer than two times are modeled.
#' * `"single_value"`: at every modeled time, the quantified values are one
#'   number, no value censored there at a lower limit has the limit below it,
#'   and none censored at an upper limit has the limit above it (as when every
#'   value is the same).  The likelihood then grows without bound as the
#'   variances go to zero, so nothing is fitted: the mean at each time is that
#'   number, and the standard deviations and covariance are `NA`.
#' * `"converged"`: the model was fitted and `stats::optim()` converged.
#' * `"not_converged"`: `stats::optim()` stopped without converging (raise
#'   `control = list(maxit = )`, or choose a structure with fewer parameters);
#'   a warning of class `tobit_mean_warning_not_converged` is given.
#' * `"boundary"`: the fitted covariance is degenerate: a modeled time whose
#'   variance given the other times is less than `1e-6` of the largest
#'   variance (as when every quantified value there is the same), or two times
#'   correlated within `1e-6` of one.  P-values from it would mean nothing,
#'   however well `stats::optim()` converged.
#' * `"optim_error"`: `stats::optim()` stopped at a non-finite log-likelihood
#'   or gradient.  Depending on the platform's arithmetic, this is how
#'   the optimizer can fail on the way to the boundary; it is the same
#'   situation as `"boundary"`, and has the same outcome.  Any other error from
#'   `stats::optim()` is not caught.
#'
#' Only a `"converged"` group is assessed by [outlier_tobit()].  For
#' `"boundary"` and `"optim_error"` groups a warning of class
#' `tobit_mean_warning_boundary` is given, and the `boundary` column of `fits`
#' says what lies on the boundary or how the optimizer failed.
#'
#' @section Reproducibility:
#' The groups, units, and times are put in the order of
#' `order(..., method = "radix")`, which does not depend on the locale,
#' before anything is summed, so the result does not depend on the order of
#' the values.
#'
#' @param x A numeric vector of values.  A value at or below its `lower` limit
#'   (below it, with `include_equal = FALSE`) is censored there, and one at or
#'   above its `upper` limit (above it) is censored there; a censored value's
#'   own value is not used.
#' @param unit A vector, the same length as `x`, identifying the unit (for
#'   example, the subject) each value belongs to.  The values of one unit are
#'   correlated; units are independent.
#' @param time A vector, the same length as `x`, giving the time or occasion of
#'   each value: a discrete factor of the repeated measures, with one mean per
#'   level.  A unit may have at most one value at each time in a group.
#' @param lower,upper The lower and upper limits for censoring `x`: one value,
#'   or one per value of `x`, with each `lower` below its `upper`.
#' @param group `NULL` (one model for all values), a vector the same length as
#'   `x`, or a list or data frame of such vectors.  A model is fitted for each
#'   combination of their values.  A vector is named `"group"`, and an unnamed
#'   element of a list `"group1"`, `"group2"`, and so on.  The groupings become
#'   columns of the results, so none may have the name of another column:
#'   `r paste0('"', mmrm_tobit_reserved_names, '"', collapse = ", ")`.
#' @param log_x Model `log(x)` rather than `x`?  The values and limits are then
#'   on the natural scale, as for [geomean_tobit()]: every quantified value,
#'   and the limit of every censored value, must be above zero.
#' @param covariance The covariance structure across the times; see the
#'   section on covariance structures.
#' @param min_quantified,min_fraction Which times are modeled; see the section
#'   on which times are modeled.
#' @param include_equal Is a value equal to its lower or upper limit censored
#'   (`TRUE`) or quantified (`FALSE`)?
#' @param na.rm Are `NA` values of `x` dropped?  If `FALSE`, a group with an
#'   `NA` value is not fitted (status `"na_not_removed"`).
#' @param control A named list passed to `stats::optim()`, over a default of
#'   `list(maxit = 1000)`.  Only these entries are accepted: `maxit`, the most
#'   iterations (a whole number of at least 1), `reltol`, the relative
#'   convergence tolerance (above zero; 1e-8 by default), and `abstol`, the
#'   absolute one.  Under the default tolerance the estimates are accurate to
#'   about 3e-4 relative; `control = list(reltol = 1e-12)` makes them
#'   accurate to about 1e-6, at the cost of more iterations.
#' @return An object of class `"mmrm_tobit"`, a list with:
#'   * `fits`: a data frame with one row per group: the group's values, then
#'     `status`, `covariance`, the number of modeled times (`n_time`) and of
#'     the units, values, and censored values at those times (`n_unit`,
#'     `n_value`, `n_censored`; for a fitted group, those that entered the
#'     likelihood), the number of parameters, the log-likelihood
#'     (`loglik`, of the modeled values: with `log_x = TRUE` it is the
#'     likelihood of `log(x)`, equal to that of a fit of `log(x)` with
#'     `log_x = FALSE`, and so not comparable, by AIC or otherwise, with a fit
#'     of `x` itself), `stats::optim()`'s convergence
#'     code, number of function evaluations, and message, `boundary` (what lies
#'     on the boundary of the parameter space or how the optimizer failed, or
#'     `NA`), and `assessed` (`TRUE` for a `"converged"` group).
#'   * `times`: a data frame with one row per group and time with a value: the
#'     row of `fits` it belongs to (`fit`), the group's values, `time`, how many units had a value (`n_value`) and a
#'     quantified value (`n_quantified`) there, whether the time was
#'     `modeled`, the fitted `mean` and `sd` of the modeled value (on the log
#'     scale with `log_x = TRUE`), and `assessed`.
#'   * `mean`: a list with one element per group: the fitted means, named by
#'     time (`NULL` for a group not fitted, the values of a `"single_value"`
#'     group, all `NA` for `"not_converged"` or `"optim_error"`).
#'   * `sigma`: a list with one element per group: the fitted covariance
#'     matrix, its rows and columns named by time (as `mean`, but all `NA`
#'     for `"single_value"`).
#'   * `values`: a data frame with one row per value of `x`, in its order: the
#'     row of `fits` it belongs to (`fit`), `unit`, `time`, `x`, `lower`,
#'     `upper`, `censored` (at either limit), `above_upper` (censored at the
#'     upper limit), `y` (the modeled value: `x`, its limit when censored, and
#'     their logarithm with `log_x = TRUE`), and `modeled` (whether it entered
#'     the model).
#'   * `group_names`: the names of the columns of `fits` that hold the
#'     group's values (empty without `group`).
#'   * `log_x` and `covariance`, as given.
#' @references Tobin J. Estimation of Relationships for Limited Dependent
#'   Variables. Econometrica. 1958;26(1):24-36. \doi{10.2307/1907382}
#' @family Censored Mixed Models
#' @examplesIf requireNamespace("mvtnorm", quietly = TRUE)
#' # Concentrations of 30 subjects at four times, with a limit of
#' # quantification of 0.5; the log concentrations are modeled.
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
#' fit <- mmrm_tobit(
#'   d$conc, unit = d$subject, time = d$time, lower = 0.5, log_x = TRUE,
#'   covariance = "csh"
#' )
#' fit$fits[, c("status", "n_unit", "n_time", "n_censored", "loglik")]
#' fit$times
#' @export
mmrm_tobit <- function(x, unit, time, lower=-Inf, upper=Inf, group=NULL, log_x=FALSE,
                       covariance=c("unstructured", "ar1", "ar1h", "cs", "csh"),
                       min_quantified=3L, min_fraction=0.5,
                       include_equal=TRUE, na.rm=TRUE, control=list()) {
  covariance <- match.arg(covariance)
  tobit_check(is.numeric(x), "tobit_mean_error_x_not_numeric")
  tobit_check(length(x) > 0, "tobit_mean_error_no_values")
  group <- mmrm_tobit_group_list(group)
  keys <- c(list(unit, time), unname(group))
  tobit_check(
    all(vapply(X=keys, FUN=mmrm_tobit_is_key, FUN.VALUE=logical(1), n=length(x))),
    "tobit_mean_error_keys_invalid"
  )
  tobit_check(!anyNA(unit), "tobit_mean_error_unit_missing")
  tobit_check(!anyNA(time), "tobit_mean_error_time_missing")
  tobit_check(!any(vapply(X=group, FUN=anyNA, FUN.VALUE=logical(1))), "tobit_mean_error_group_missing")
  tobit_check(!any(names(group) %in% mmrm_tobit_reserved_names), "tobit_mean_error_group_name_reserved")
  # The checks of lower and upper that mean_tobit() makes, with the same classes
  tobit_check(is.numeric(lower), "tobit_mean_error_lower_not_numeric")
  tobit_check(all(!is.na(lower)), "tobit_mean_error_lower_missing")
  tobit_check(length(lower) %in% c(1, length(x)), "tobit_mean_error_lower_length")
  tobit_check(is.numeric(upper), "tobit_mean_error_upper_not_numeric")
  tobit_check(all(!is.na(upper)), "tobit_mean_error_upper_missing")
  tobit_check(length(upper) %in% c(1, length(x)), "tobit_mean_error_upper_length")
  tobit_check(all(lower < upper), "tobit_mean_error_limits_not_ordered")
  mmrm_tobit_check_flag(log_x)
  mmrm_tobit_check_flag(include_equal)
  mmrm_tobit_check_flag(na.rm)
  tobit_check(
    is.numeric(min_quantified) && length(min_quantified) == 1 && !is.na(min_quantified) &&
      min_quantified >= 1 && min_quantified == round(min_quantified),
    "tobit_mean_error_min_quantified_invalid"
  )
  tobit_check(
    is.numeric(min_fraction) && length(min_fraction) == 1 && !is.na(min_fraction) &&
      min_fraction >= 0 && min_fraction <= 1,
    "tobit_mean_error_min_fraction_invalid"
  )
  tobit_check(mmrm_tobit_control_valid(control), "tobit_mean_error_control_invalid")
  control <- c(control, list(maxit=1000L)[setdiff("maxit", names(control))])

  n <- length(x)
  lower <- rep_len(lower, n)
  upper <- rep_len(upper, n)
  missing_x <- is.na(x)
  # A value cannot be at or below lower and at or above upper, as lower < upper.
  below_lower <- !missing_x & (if (include_equal) x <= lower else x < lower)
  above_upper <- !missing_x & (if (include_equal) x >= upper else x > upper)
  censored <- below_lower | above_upper
  quantified <- !missing_x & !censored
  tobit_check(
    all(is.finite(x[quantified])) && all(is.finite(lower[below_lower])) && all(is.finite(upper[above_upper])),
    "tobit_mean_error_x_not_finite"
  )
  if (log_x) {
    tobit_check(
      all(x[quantified] > 0) && all(lower[below_lower] > 0) && all(upper[above_upper] > 0),
      "tobit_mean_error_log_nonpositive"
    )
  }
  value <- ifelse(below_lower, lower, ifelse(above_upper, upper, x))
  y <- if (log_x) log(value) else value

  fit_id <- mmrm_tobit_key_id(group, n=n)
  pair_id <- mmrm_tobit_key_id(list(fit_id, unit, time), n=n)
  tobit_check(!anyDuplicated(pair_id[!missing_x]), "tobit_mean_error_duplicate_time")

  values <- list2DF(
    list(
      fit=fit_id, unit=unit, time=time, x=x, lower=lower, upper=upper, censored=censored,
      above_upper=above_upper, y=y,
      modeled=rep(FALSE, n)
    ),
    nrow=n
  )
  n_fit <- max(fit_id)
  prepared <- lapply(
    X=seq_len(n_fit), FUN=mmrm_tobit_prepare,
    values=values, na.rm=na.rm, min_quantified=min_quantified, min_fraction=min_fraction
  )
  for (prep in prepared) {
    if (is.na(prep$status) || identical(prep$status, "single_value")) {
      values$modeled[prep$rows] <- TRUE
    }
  }
  mmrm_tobit_require_identifiable(prepared, covariance)
  if (any(is.na(vapply(X=prepared, FUN="[[", FUN.VALUE=character(1), "status")))) {
    mmrm_tobit_require_mvtnorm()
  }
  fitted <- lapply(X=prepared, FUN=mmrm_tobit_fit_group, covariance=covariance, control=control)

  first <- match(seq_len(n_fit), fit_id)
  group_values <- list2DF(lapply(X=group, FUN="[", first), nrow=n_fit)
  fits <- cbind(group_values, do.call(rbind, lapply(X=fitted, FUN="[[", "fit")))
  fits$covariance <- rep(covariance, n_fit)
  fits <- fits[, c(names(group_values), "status", "covariance", setdiff(names(fitted[[1]]$fit), "status"))]
  times <- do.call(
    rbind,
    lapply(X=seq_len(n_fit), FUN=mmrm_tobit_times_rows, fitted=fitted, group_values=group_values)
  )
  row.names(fits) <- NULL
  row.names(times) <- NULL
  mmrm_tobit_warn_fits(fits$status)
  structure(
    list(
      fits=fits,
      times=times,
      mean=lapply(X=fitted, FUN="[[", "mean"),
      sigma=lapply(X=fitted, FUN="[[", "sigma"),
      values=values,
      group_names=names(group_values),
      log_x=log_x,
      covariance=covariance
    ),
    class="mmrm_tobit"
  )
}

# Input handling ####

#' Require the mvtnorm package
#' @return \code{NULL}, invisibly, when mvtnorm is installed
#' @keywords internal
#' @noRd
mmrm_tobit_require_mvtnorm <- function() {
  tobit_check(mmrm_tobit_has_mvtnorm(), "tobit_mean_error_mvtnorm_missing")
}

#' Is the mvtnorm package installed?
#'
#' A function of its own so that the tests can stand in for a session without
#' mvtnorm.
#' @return \code{TRUE} or \code{FALSE}
#' @keywords internal
#' @noRd
mmrm_tobit_has_mvtnorm <- function() {
  # The version is compared here: before R 4.6, requireNamespace() ignores
  # versionCheck when the namespace is already loaded.
  requireNamespace("mvtnorm", quietly=TRUE) &&
    numeric_version(getNamespaceVersion("mvtnorm")) >= mmrm_tobit_mvtnorm_version
}

#' The oldest mvtnorm that mmrm_tobit() and outlier_tobit() use: from it,
#' lpmvnorm() and slpmvnorm() work on the log scale, so a log-probability far
#' in the tail keeps falling rather than being floored near -44 for four values
#' @keywords internal
#' @noRd
mmrm_tobit_mvtnorm_version <- "1.5-0"

#' Is a control list one that mmrm_tobit() passes to stats::optim()?
#'
#' Only the entries that leave the fit meaningful are accepted: \code{maxit}
#' (at least one iteration, since \code{stats::optim()} reports a fit that
#' never moved from its start as converged when it is zero), and the
#' convergence tolerances \code{reltol} and \code{abstol}.
#'
#' @param control The list
#' @return \code{TRUE} or \code{FALSE}
#' @keywords internal
#' @noRd
mmrm_tobit_control_valid <- function(control) {
  if (!is.list(control)) {
    return(FALSE)
  }
  if (length(control) == 0) {
    return(TRUE)
  }
  nm <- names(control)
  if (is.null(nm) || anyNA(nm) || anyDuplicated(nm) || !all(nm %in% c("maxit", "reltol", "abstol"))) {
    return(FALSE)
  }
  ok <- vapply(X=control, FUN=mmrm_tobit_is_number, FUN.VALUE=logical(1))
  if (!all(ok)) {
    return(FALSE)
  }
  (is.null(control$maxit) || (control$maxit >= 1 && is.finite(control$maxit) && control$maxit == round(control$maxit))) &&
    (is.null(control$reltol) || (control$reltol > 0 && is.finite(control$reltol)))
}

#' Is an argument one number that is not NA?
#' @param value The argument
#' @return \code{TRUE} or \code{FALSE}
#' @keywords internal
#' @noRd
mmrm_tobit_is_number <- function(value) {
  is.numeric(value) && length(value) == 1 && !is.na(value)
}

#' Check that an argument is TRUE or FALSE
#' @param flag The argument
#' @return \code{NULL}, invisibly
#' @keywords internal
#' @noRd
mmrm_tobit_check_flag <- function(flag) {
  tobit_check(is.logical(flag) && length(flag) == 1 && !is.na(flag), "tobit_mean_error_flag_invalid")
}

#' The grouping as a named list of vectors
#'
#' @param group \code{NULL}, a vector, or a list or data frame of vectors
#' @return A named list: empty for \code{NULL}, \code{list(group = group)} for
#'   one vector, and a list's elements with names \code{"group<i>"} for those
#'   without one
#' @keywords internal
#' @noRd
mmrm_tobit_group_list <- function(group) {
  if (is.null(group)) {
    return(list())
  }
  if (!is.list(group)) {
    return(list(group=group))
  }
  group <- as.list(group)
  nm <- names(group)
  if (is.null(nm)) {
    nm <- rep("", length(group))
  }
  blank <- is.na(nm) | !nzchar(nm)
  nm[blank] <- paste0("group", seq_along(group))[blank]
  names(group) <- nm
  group
}

#' Is a vector usable as a key of the values?
#' @param key The vector
#' @param n The number of values
#' @return \code{TRUE} for an atomic vector without dimensions of length
#'   \code{n}
#' @keywords internal
#' @noRd
mmrm_tobit_is_key <- function(key, n) {
  is.atomic(key) && is.null(dim(key)) && length(key) == n
}

#' Number the distinct combinations of keys, in sorted order
#'
#' The combinations are numbered in the order of \code{order(..., method =
#' "radix")}, which does not depend on the locale (character strings are in
#' the C locale's order, factors in the order of their levels).
#'
#' @param keys A list of vectors of length \code{n} without \code{NA}
#' @param n The number of values
#' @return An integer vector of length \code{n}: the number of each value's
#'   combination, from 1
#' @keywords internal
#' @noRd
mmrm_tobit_key_id <- function(keys, n) {
  if (length(keys) == 0 || n == 0) {
    return(rep(1L, n))
  }
  o <- do.call(order, c(unname(keys), list(method="radix")))
  new <- c(TRUE, rep(FALSE, n - 1))
  for (key in keys) {
    sorted <- key[o]
    new[-1] <- new[-1] | (sorted[-1] != sorted[-n])
  }
  id <- integer(n)
  id[o] <- cumsum(new)
  id
}

# Preparing the groups ####

#' One group's values: which times are modeled, its units, and its status
#' before fitting
#'
#' @param g The number of the group
#' @param values The \code{values} data frame of \code{mmrm_tobit()}
#' @inheritParams mmrm_tobit
#' @return A list: \code{status} (\code{NA} when the group is to be fitted),
#'   \code{level} (for \code{"single_value"}, the value at each modeled
#'   time; otherwise \code{NULL}), \code{rows} (the rows of \code{values} at the modeled times),
#'   \code{times} (a data frame of the group's times), \code{units} (each
#'   unit's modeled values, see \code{mmrm_tobit_units()}), the counts, and
#'   \code{min_pairs}
#' @keywords internal
#' @noRd
mmrm_tobit_prepare <- function(g, values, na.rm, min_quantified, min_fraction) {
  in_group <- which(values$fit == g)
  present <- in_group[!is.na(values$x[in_group])]
  times <- sort(unique(values$time[present]), method="radix")
  at <- match(values$time[present], times)
  quantified <- !values$censored[present]
  n_value <- tabulate(at, nbins=length(times))
  n_quantified <- tabulate(at[quantified], nbins=length(times))
  modeled <- mmrm_tobit_enough(n_quantified, n_value, min_quantified, min_fraction)
  rows <- present[modeled[at]]
  units <- mmrm_tobit_units(values, rows, times[modeled])
  n_time <- sum(modeled)
  status <-
    if (!na.rm && length(present) < length(in_group)) {
      "na_not_removed"
    } else if (length(present) == 0) {
      "all_na"
    } else if (!any(quantified)) {
      mmrm_tobit_all_censored_status(values$above_upper[present])
    } else if (length(unique(values$unit[present])) < 2) {
      "too_few_units"
    } else if (n_time < 2) {
      "too_few_times"
    } else if (length(units) < 2) {
      "too_few_units"
    } else {
      NA_character_
    }
  level <- if (is.na(status)) mmrm_tobit_single_value(values, rows, times[modeled])
  if (!is.null(level)) {
    status <- "single_value"
  }
  list(
    status=status,
    level=level,
    rows=rows,
    times=list2DF(
      list(time=times, n_value=n_value, n_quantified=n_quantified, modeled=modeled),
      nrow=length(times)
    ),
    units=units,
    n_unit=length(units),
    n_time=n_time,
    n_value=length(rows),
    n_censored=sum(values$censored[rows]),
    min_pairs=mmrm_tobit_min_pairs(units, n_time)
  )
}

#' The status of a group with every value censored
#' @param above Whether each value is censored at its upper limit
#' @return \code{"all_below_lower"}, \code{"all_above_upper"}, or
#'   \code{"none_between"} (some of each), as for \code{mean_tobit()}
#' @keywords internal
#' @noRd
mmrm_tobit_all_censored_status <- function(above) {
  if (!any(above)) {
    "all_below_lower"
  } else if (all(above)) {
    "all_above_upper"
  } else {
    "none_between"
  }
}

#' Which times have enough quantified values to be modeled
#'
#' The fraction is compared with a relative tolerance, so a count exactly at
#' the threshold is enough although \code{min_fraction*n_value} is not exact
#' in floating point (0.55*100 is 55.000000000000007).
#'
#' @param n_quantified,n_value The numbers of quantified values and of values
#'   at each time
#' @inheritParams mmrm_tobit
#' @return A logical vector, one per time
#' @keywords internal
#' @noRd
mmrm_tobit_enough <- function(n_quantified, n_value, min_quantified, min_fraction) {
  needed <- min_fraction*n_value
  n_quantified >= min_quantified & n_quantified >= needed - sqrt(.Machine$double.eps)*pmax(1, needed)
}

#' The value at each modeled time when the likelihood has no maximum
#'
#' At every modeled time the quantified values are one number, no value
#' censored at a lower limit has the limit below it, and none censored at an
#' upper limit has the limit above it.  The likelihood then grows without
#' bound as the variances go to zero, with the mean at each time that number.
#'
#' @param values The \code{values} data frame of \code{mmrm_tobit()}
#' @param rows The rows of \code{values} at the modeled times
#' @param times The modeled times, in order
#' @return The value at each modeled time, or \code{NULL} when the times are
#'   not all of this kind
#' @keywords internal
#' @noRd
mmrm_tobit_single_value <- function(values, rows, times) {
  k <- factor(match(values$time[rows], times), levels=seq_along(times))
  y <- values$y[rows]
  censored <- values$censored[rows]
  sign <- ifelse(values$above_upper[rows], -1, 1)
  low <- as.numeric(tapply(X=y[!censored], INDEX=k[!censored], FUN=min))
  high <- as.numeric(tapply(X=y[!censored], INDEX=k[!censored], FUN=max))
  # Every modeled time has a quantified value, so low and high are not NA.
  if (any(low != high) || any(sign[censored]*(y[censored] - low[k[censored]]) < 0)) {
    return(NULL)
  }
  low
}

#' Each unit's modeled values
#'
#' The units are in the order of \code{mmrm_tobit_key_id()}, and the values of
#' each in the order of the modeled times, so the likelihood is summed in an
#' order that does not depend on the order of the values.
#'
#' @param values The \code{values} data frame of \code{mmrm_tobit()}
#' @param rows The rows of \code{values} that enter the model
#' @param times The modeled times, in order
#' @param y The values to use (the modeled values by default)
#' @return A list with one element per unit: \code{k} (the indices of its
#'   times), \code{y}, \code{cens} (censored or not), \code{sign} (-1 for a
#'   value censored at its upper limit, 1 otherwise), \code{q} and \code{yq}
#'   (the quantified values' times and values), \code{c}, \code{yc}, and
#'   \code{sc} (the censored values' times, limits, and signs), and
#'   \code{row} (rows of \code{values})
#' @keywords internal
#' @noRd
mmrm_tobit_units <- function(values, rows, times, y=values$y) {
  if (length(rows) == 0) {
    return(list())
  }
  k <- match(values$time[rows], times)
  unit_id <- mmrm_tobit_key_id(list(values$unit[rows]), n=length(rows))
  o <- order(unit_id, k, method="radix")
  by_unit <- split(o, factor(unit_id[o], levels=seq_len(max(unit_id))))
  unname(lapply(
    X=by_unit, FUN=mmrm_tobit_unit, rows=rows, k=k, y=y, censored=values$censored, above=values$above_upper
  ))
}

#' One unit's values, split once into quantified and censored so the
#' likelihood does not re-sort them at every evaluation
#'
#' @param i Positions in \code{rows} of the unit's values, in time order
#' @param rows,k The rows of \code{values} and the indices of their times
#' @param y,censored,above The values, whether each is censored, and whether
#'   it is censored at the upper limit, for every row of \code{values}
#' @return See \code{mmrm_tobit_units()}
#' @keywords internal
#' @noRd
mmrm_tobit_unit <- function(i, rows, k, y, censored, above) {
  r <- rows[i]
  cens <- censored[r]
  sign <- ifelse(above[r], -1, 1)
  yy <- y[r]
  kk <- k[i]
  list(
    k=kk, y=yy, cens=cens, sign=sign,
    q=kk[!cens], yq=yy[!cens],
    c=kk[cens], yc=yy[cens], sc=sign[cens],
    row=r
  )
}

#' The fewest units in which any two modeled times are both observed
#' @param units The units, from \code{mmrm_tobit_units()}
#' @param n_time The number of modeled times
#' @return An integer; 0 with fewer than two times or no units
#' @keywords internal
#' @noRd
mmrm_tobit_min_pairs <- function(units, n_time) {
  if (n_time < 2 || length(units) == 0) {
    return(0L)
  }
  seen <- matrix(0L, n_time, n_time)
  for (u in units) {
    seen[u$k, u$k] <- seen[u$k, u$k] + 1L
  }
  as.integer(min(seen[upper.tri(seen)]))
}

#' Refuse an unstructured covariance that a group's data cannot identify
#' @param prepared The groups, from \code{mmrm_tobit_prepare()}
#' @inheritParams mmrm_tobit
#' @return \code{NULL}, invisibly
#' @keywords internal
#' @noRd
mmrm_tobit_require_identifiable <- function(prepared, covariance) {
  if (!identical(covariance, "unstructured")) {
    return(invisible(NULL))
  }
  for (prep in prepared) {
    if (is.na(prep$status)) {
      tobit_check(prep$n_unit > prep$n_time && prep$min_pairs >= 3, "tobit_mean_error_unidentifiable")
    }
  }
  invisible(NULL)
}

# Parameterization ####

#' The covariance matrix of the modeled times from its unconstrained
#' parameters
#' @param theta The covariance parameters
#' @param n_time The number of modeled times
#' @inheritParams mmrm_tobit
#' @return An \code{n_time} by \code{n_time} matrix
#' @keywords internal
#' @noRd
mmrm_tobit_sigma <- function(theta, n_time, covariance) {
  if (identical(covariance, "unstructured")) {
    l <- matrix(0, n_time, n_time)
    l[lower.tri(l, diag=TRUE)] <- theta
    diag(l) <- exp(diag(l))
    return(tcrossprod(l))
  }
  heterogeneous <- covariance %in% c("ar1h", "csh")
  sd <- if (heterogeneous) exp(theta[seq_len(n_time)]) else rep(exp(theta[1]), n_time)
  eta <- theta[length(theta)]
  lag <- abs(outer(seq_len(n_time), seq_len(n_time), "-"))
  correlation <-
    if (covariance %in% c("ar1", "ar1h")) {
      tanh(eta)^lag
    } else {
      ifelse(lag == 0, 1, mmrm_tobit_cs_correlation(eta, n_time))
    }
  outer(sd, sd)*correlation
}

#' The common correlation of compound symmetry from its unconstrained
#' parameter
#'
#' The correlation ranges over \eqn{(-1/(k-1), 1)} for \eqn{k} times, where
#' the matrix is positive definite; its lower end makes the times sum to a
#' constant, so the boundary rule sees it as a variance of zero.
#'
#' @param eta The unconstrained parameter
#' @param n_time The number of modeled times, \eqn{k}
#' @return The correlation
#' @keywords internal
#' @noRd
mmrm_tobit_cs_correlation <- function(eta, n_time) {
  floor <- -1/(n_time - 1)
  floor + (1 - floor)*stats::plogis(eta)
}

#' The unconstrained parameter of a compound-symmetric correlation
#' @param rho The correlation
#' @inheritParams mmrm_tobit_cs_correlation
#' @return The parameter
#' @keywords internal
#' @noRd
mmrm_tobit_cs_eta <- function(rho, n_time) {
  floor <- -1/(n_time - 1)
  stats::qlogis((rho - floor)/(1 - floor))
}

#' Starting values of the parameters
#'
#' At each time, the mean and standard deviation of the censored normal fit to
#' that time's values alone (\code{mean_tobit()}, a concave problem with one
#' maximum), and a correlation of zero: the maximum of the likelihood with the
#' times independent, from which the optimizer can only improve.  A structure
#' with one variance starts from the mean of the variances.  A time whose
#' censored fit gives no finite estimate falls back to the mean and standard
#' deviation of its values with every censored value placed one unit beyond
#' its limit.
#'
#' @param units The units, from \code{mmrm_tobit_units()}, on the standardized
#'   scale
#' @param n_time The number of modeled times
#' @inheritParams mmrm_tobit
#' @return The starting parameters: the means, then the covariance parameters
#' @keywords internal
#' @noRd
mmrm_tobit_start <- function(units, n_time, covariance) {
  k <- unlist(lapply(X=units, FUN="[[", "k"))
  y <- unlist(lapply(X=units, FUN="[[", "y"))
  cens <- unlist(lapply(X=units, FUN="[[", "cens"))
  sign <- unlist(lapply(X=units, FUN="[[", "sign"))
  by_time <- split(seq_along(y), factor(k, levels=seq_len(n_time)))
  est <- vapply(X=by_time, FUN=mmrm_tobit_start_time, FUN.VALUE=numeric(2), y=y, cens=cens, sign=sign)
  mu <- unname(est[1, ])
  sd <- unname(est[2, ])
  cov <-
    switch(
      covariance,
      unstructured={
        l <- diag(log(sd), n_time)
        l[lower.tri(l, diag=TRUE)]
      },
      ar1=c(log(sqrt(mean(sd^2))), 0),
      ar1h=c(log(sd), 0),
      cs=c(log(sqrt(mean(sd^2))), mmrm_tobit_cs_eta(0, n_time)),
      csh=c(log(sd), mmrm_tobit_cs_eta(0, n_time))
    )
  c(mu, cov)
}

#' The starting mean and standard deviation of one time
#'
#' @param i The positions of the time's values in \code{y}
#' @param y,cens,sign The standardized values, whether each is censored, and
#'   its side (1 below a lower limit, -1 above an upper one), as in a unit
#' @return The mean and the standard deviation
#' @keywords internal
#' @noRd
mmrm_tobit_start_time <- function(i, y, cens, sign) {
  y <- y[i]
  cens <- cens[i]
  sign <- sign[i]
  fit <-
    mean_tobit(
      y, lower=ifelse(cens & sign > 0, y, -Inf), upper=ifelse(cens & sign < 0, y, Inf), distribution="norm"
    )
  mu <- as.numeric(fit)
  sd <- attr(fit, "sd")
  if (identical(attr(fit, "status"), "uncensored")) {
    # The maximum likelihood estimate, with divisor n
    sd <- sd*sqrt((length(y) - 1)/length(y))
  }
  if (is.finite(mu) && isTRUE(sd > 0)) {
    return(c(mu, sd))
  }
  z <- ifelse(cens, y - sign, y)
  sd <- if (length(z) > 1) stats::sd(z) else NA_real_
  c(mean(z), max(if (is.na(sd)) 0.5 else sd, 0.1))
}

# The likelihood ####

#' The negative log-likelihood of all units of a group
#'
#' A line search can step to a correlation so near one that the covariance is
#' singular in floating point.  That candidate is refused with an infinite
#' value, which \code{stats::optim()} answers by shortening the step.  The test
#' is on the whole matrix: no conditional variance of a subset of the times,
#' given any others, is smaller than the variance of one time given all the
#' rest, so one check covers every unit's conditional distribution.
#'
#' @param theta The parameters: the means, then the covariance parameters
#' @param blocks The units, from \code{mmrm_tobit_blocks()}
#' @param n_time The number of modeled times
#' @inheritParams mmrm_tobit
#' @return The negative log-likelihood
#' @keywords internal
#' @noRd
mmrm_tobit_nll <- function(theta, blocks, n_time, covariance) {
  mu <- theta[seq_len(n_time)]
  sigma <- mmrm_tobit_sigma(theta[-seq_len(n_time)], n_time, covariance)
  if (!mmrm_tobit_well_conditioned(sigma)) {
    return(Inf)
  }
  total <- 0
  for (b in blocks$quantified) {
    total <- total + mmrm_tobit_block_ll(b, mu, sigma)
  }
  for (u in blocks$censored) {
    total <- total + mmrm_tobit_unit_ll(u, mu, sigma)
  }
  -total
}

#' The units arranged for the likelihood
#'
#' Units with no censored value and the same quantified times share one
#' Cholesky factor, so they are kept together as the columns of one matrix.
#' The blocks are in the order their first unit appears, and the units within
#' a block in their own order, so the order of summation is fixed.
#'
#' @param units The units, from \code{mmrm_tobit_units()}
#' @return A list: \code{quantified}, a list of blocks, each a list of
#'   \code{q} (the indices of the times) and \code{y} (a matrix with one row
#'   per time and one column per unit); and \code{censored}, the units with a
#'   censored value
#' @keywords internal
#' @noRd
mmrm_tobit_blocks <- function(units) {
  has_censored <- lengths(lapply(X=units, FUN="[[", "c")) > 0
  quantified <- units[!has_censored]
  key <- vapply(X=lapply(X=quantified, FUN="[[", "q"), FUN=paste, FUN.VALUE=character(1), collapse=",")
  list(
    quantified=lapply(X=unique(key), FUN=mmrm_tobit_block, units=quantified, key=key),
    censored=units[has_censored]
  )
}

#' One block of units with the same quantified times and none censored
#' @param k The key of the block
#' @param units The units with no censored value
#' @param key The key of each unit
#' @return See \code{mmrm_tobit_blocks()}
#' @keywords internal
#' @noRd
mmrm_tobit_block <- function(k, units, key) {
  members <- units[key == k]
  q <- members[[1]]$q
  list(q=q, y=matrix(unlist(lapply(X=members, FUN="[[", "yq")), nrow=length(q)))
}

#' The log-likelihood of a block of units with every value quantified
#' @param b The block, from \code{mmrm_tobit_block()}
#' @inheritParams mmrm_tobit_unit_ll
#' @return The log-likelihood, summed over the units of the block
#' @keywords internal
#' @noRd
mmrm_tobit_block_ll <- function(b, mu, sigma) {
  r <- chol(sigma[b$q, b$q, drop=FALSE])
  z <- backsolve(r, b$y - mu[b$q], transpose=TRUE)
  -0.5*length(b$y)*log(2*pi) - ncol(b$y)*sum(log(diag(r))) - 0.5*sum(z^2)
}

#' Is a covariance matrix finite and far enough from singular?
#' @param sigma The matrix
#' @return \code{TRUE} or \code{FALSE}
#' @keywords internal
#' @noRd
mmrm_tobit_well_conditioned <- function(sigma) {
  if (!all(is.finite(sigma))) {
    return(FALSE)
  }
  r <- tryCatch(chol(sigma), error=mmrm_tobit_null)
  if (is.null(r)) {
    return(FALSE)
  }
  smallest <- 1/max(diag(chol2inv(r)))
  is.finite(smallest) && smallest > 1e-10*max(diag(sigma))
}

#' NULL, whatever the argument (a handler that turns a condition into NULL)
#' @param e The condition
#' @return \code{NULL}
#' @keywords internal
#' @noRd
mmrm_tobit_null <- function(e) {
  NULL
}

#' The log-likelihood of one unit
#' @param u The unit, from \code{mmrm_tobit_unit()}
#' @param mu,sigma The mean and covariance of the modeled times
#' @return The log-likelihood
#' @keywords internal
#' @noRd
mmrm_tobit_unit_ll <- function(u, mu, sigma) {
  ll <- 0
  z <- NULL
  r <- NULL
  if (length(u$q) > 0) {
    r <- chol(sigma[u$q, u$q, drop=FALSE])
    z <- backsolve(r, u$yq - mu[u$q], transpose=TRUE)
    ll <- -0.5*length(u$q)*log(2*pi) - sum(log(diag(r))) - 0.5*sum(z^2)
  }
  if (length(u$c) == 0) {
    return(ll)
  }
  cond <- mmrm_tobit_oriented(mmrm_tobit_conditional(u$c, u$q, z, r, mu, sigma), u$sc)
  ll + mmrm_tobit_log_prob_below(u$sc*u$yc, cond$mean, cond$sigma, precise=FALSE)
}

#' The mean and covariance of some times given quantified values at others
#' @param target The indices of the times of interest
#' @param given The indices of the times with quantified values
#' @param z The whitened residuals of the given values under \code{r}
#' @param r The Cholesky factor of the covariance of the given times
#' @param mu,sigma The mean and covariance of all modeled times
#' @return A list with \code{mean} and \code{sigma}
#' @keywords internal
#' @noRd
mmrm_tobit_conditional <- function(target, given, z, r, mu, sigma) {
  if (length(given) == 0) {
    return(list(mean=mu[target], sigma=sigma[target, target, drop=FALSE]))
  }
  a <- backsolve(r, sigma[given, target, drop=FALSE], transpose=TRUE)
  list(
    mean=mu[target] + drop(crossprod(a, z)),
    sigma=sigma[target, target, drop=FALSE] - crossprod(a)
  )
}

#' A distribution with some components negated
#'
#' A value censored at an upper limit b is \code{Y >= b}, which is
#' \code{-Y <= -b}; negating its component makes every censored value a
#' probability below a limit, \code{P(sign*Y <= sign*limit)}.
#'
#' @param cond A list with \code{mean} and \code{sigma}
#' @param sign -1 for each component to negate, 1 for the others
#' @return \code{cond}, with those components negated
#' @keywords internal
#' @noRd
mmrm_tobit_oriented <- function(cond, sign) {
  list(mean=sign*cond$mean, sigma=cond$sigma*outer(sign, sign))
}

#' log P(Y < upper) for a multivariate normal Y
#'
#' One dimension is exact; two and three use TVPACK and more use a fixed
#' lattice, both deterministic.  A probability too small to represent is
#' floored at the smallest positive double so its logarithm is finite.
#'
#' @param upper The upper limits
#' @param mean,sigma The mean and covariance of Y
#' @param precise Use the accuracy a small p-value needs (\code{TRUE}) rather
#'   than the accuracy an optimizer step needs (\code{FALSE})?
#' @return The log-probability
#' @keywords internal
#' @noRd
mmrm_tobit_log_prob_below <- function(upper, mean, sigma, precise) {
  k <- length(upper)
  if (k == 1) {
    return(stats::pnorm(upper, mean, sqrt(sigma[1, 1]), log.p=TRUE))
  }
  if (k <= 3) {
    p <- mvtnorm::pmvnorm(
      upper=upper, mean=mean, sigma=sigma,
      algorithm=mvtnorm::TVPACK(abseps=if (precise) 1e-12 else 1e-8)
    )
    return(log(max(as.numeric(p), .Machine$double.xmin)))
  }
  m <- if (precise) 20000L else 4000L
  l <- t(chol(sigma))
  log_p <- mvtnorm::lpmvnorm(
    lower=matrix(-Inf, k, 1), upper=matrix(upper - mean, k, 1),
    chol=mvtnorm::ltMatrices(l[lower.tri(l, diag=TRUE)], diag=TRUE, byrow=FALSE),
    w=mmrm_tobit_lattice(k - 1L, m), M=m
  )
  max(log_p, log(.Machine$double.xmin))
}

#' A rank-1 lattice on the unit cube
#'
#' The fractional parts of multiples of the square roots of the first primes.
#' Deterministic, so a probability computed on it is the same function of the
#' parameters at every evaluation.
#'
#' @param dim The dimension
#' @param m The number of points
#' @return A \code{dim} by \code{m} matrix
#' @keywords internal
#' @noRd
mmrm_tobit_lattice <- function(dim, m) {
  roots <- sqrt(mmrm_tobit_primes(dim))
  t(outer(seq_len(m), roots) %% 1)
}

#' The first prime numbers
#' @param n How many
#' @return An integer vector
#' @keywords internal
#' @noRd
mmrm_tobit_primes <- function(n) {
  found <- integer(0)
  candidate <- 2L
  while (length(found) < n) {
    if (all(candidate %% found[found <= sqrt(candidate)] != 0L)) {
      found <- c(found, candidate)
    }
    candidate <- candidate + 1L
  }
  found
}

# Fitting ####

#' Fit one group
#'
#' @param prep The group, from \code{mmrm_tobit_prepare()}
#' @inheritParams mmrm_tobit
#' @return A list: \code{fit} (a one-row data frame), \code{times} (the
#'   group's times with the fitted mean and standard deviation),
#'   \code{mean}, and \code{sigma}
#' @keywords internal
#' @noRd
mmrm_tobit_fit_group <- function(prep, covariance, control) {
  times <- prep$times
  times$mean <- rep(NA_real_, nrow(times))
  times$sd <- rep(NA_real_, nrow(times))
  fit <- data.frame(
    status=prep$status, n_unit=prep$n_unit, n_time=prep$n_time,
    n_value=prep$n_value, n_censored=prep$n_censored,
    n_parameter=NA_integer_, loglik=NA_real_, convergence=NA_integer_, n_evaluation=NA_integer_,
    message=NA_character_, boundary=NA_character_, assessed=FALSE
  )
  times$assessed <- rep(FALSE, nrow(times))
  labels <- as.character(times$time[times$modeled])
  if (identical(prep$status, "single_value")) {
    times$mean[times$modeled] <- prep$level
    sigma <- matrix(NA_real_, length(labels), length(labels), dimnames=list(labels, labels))
    return(list(fit=fit, times=times, mean=stats::setNames(prep$level, labels), sigma=sigma))
  }
  if (!is.na(prep$status)) {
    return(list(fit=fit, times=times, mean=NULL, sigma=NULL))
  }
  n_time <- prep$n_time
  # The likelihood is location-scale equivariant: fitting the standardized
  # values and back-transforming gives the same estimate, with the
  # log-likelihood shifted by the Jacobian of the quantified values.
  yq <- unlist(lapply(X=prep$units, FUN="[[", "yq"))
  center <- mean(yq)
  scale <- if (length(yq) > 1) stats::sd(yq) else NA_real_
  if (!isTRUE(scale > 0)) {
    scale <- 1
  }
  units <- lapply(X=prep$units, FUN=mmrm_tobit_standardize, center=center, scale=scale)
  start <- mmrm_tobit_start(units, n_time, covariance)
  opt <- mmrm_tobit_optim(start, mmrm_tobit_blocks(units), n_time, covariance, control)
  fit$n_parameter <- length(start)
  fit$message <- if (is.null(opt$message)) NA_character_ else as.character(opt$message)
  fit$convergence <- as.integer(opt$convergence)
  fit$n_evaluation <- as.integer(opt$counts[["function"]])
  mu <- stats::setNames(rep(NA_real_, n_time), labels)
  sigma <- matrix(NA_real_, n_time, n_time, dimnames=list(labels, labels))
  if (!is.null(opt$failure)) {
    fit$status <- "optim_error"
    fit$boundary <- opt$failure
  } else {
    fit$loglik <- -opt$value - length(yq)*log(scale)
    sigma_std <- mmrm_tobit_sigma(opt$par[-seq_len(n_time)], n_time, covariance)
    fit$boundary <- mmrm_tobit_boundary(sigma_std, labels)
    fit$status <-
      if (!is.na(fit$boundary)) {
        "boundary"
      } else if (opt$convergence != 0) {
        "not_converged"
      } else {
        "converged"
      }
    if (fit$status != "not_converged") {
      mu[] <- center + scale*opt$par[seq_len(n_time)]
      sigma[] <- scale^2*sigma_std
    }
  }
  fit$assessed <- fit$status == "converged"
  times$mean[times$modeled] <- mu
  times$sd[times$modeled] <- sqrt(diag(sigma))
  times$assessed <- times$modeled & fit$assessed
  list(fit=fit, times=times, mean=mu, sigma=sigma)
}

#' A unit's values standardized
#' @param u The unit, from \code{mmrm_tobit_unit()}
#' @param center,scale The location and scale
#' @return The unit with \code{y}, \code{yq}, and \code{yc} standardized
#' @keywords internal
#' @noRd
mmrm_tobit_standardize <- function(u, center, scale) {
  u$y <- (u$y - center)/scale
  u$yq <- (u$yq - center)/scale
  u$yc <- (u$yc - center)/scale
  u
}

#' Messages of the errors from stats::optim() that are a numerical failure of
#' the fit rather than a bug: a non-finite objective at the start ("initial
#' value in 'vmmin' is not finite"), the one such error BFGS raises when it is
#' given the gradient
#' @keywords internal
#' @noRd
mmrm_tobit_optim_failure_pattern <- "not finite"

#' stats::optim() on one group
#'
#' A covariance the data cannot identify is reached either on the boundary,
#' which \code{mmrm_tobit_boundary()} sees, or, depending on the platform's
#' arithmetic, as a numerical failure on the way there: a non-finite
#' objective, which stops \code{stats::optim()} with an error, or a gradient
#' that overflows, which \code{mmrm_tobit_nll_gradient()} reports through the
#' restart established here.  A numerical failure becomes a result whose
#' \code{failure} carries its message; any other error propagates unchanged.
#'
#' @param start The starting parameters
#' @inheritParams mmrm_tobit_nll
#' @inheritParams mmrm_tobit
#' @return The result of \code{stats::optim()}, or the list of
#'   \code{mmrm_tobit_optim_failed()}
#' @keywords internal
#' @noRd
mmrm_tobit_optim <- function(start, blocks, n_time, covariance, control) {
  opt <- withRestarts(
    withCallingHandlers(
      stats::optim(
        par=start, fn=mmrm_tobit_nll, gr=mmrm_tobit_nll_gradient, method="BFGS",
        control=control, blocks=blocks, n_time=n_time, covariance=covariance
      ),
      error=mmrm_tobit_optim_handler
    ),
    mmrm_tobit_optim_failed=mmrm_tobit_optim_failed
  )
  # BFGS refuses a non-finite objective at every step, so this guards
  # stats::optim() rather than any data that can be constructed.
  if (is.null(opt$failure) && !is.finite(opt$value)) {
    opt$failure <- sprintf("the optimizer stopped at a non-finite log-likelihood (%s)", format(-opt$value)) # nocov
  }
  opt
}

#' Divert a numerical failure of stats::optim() to its restart
#'
#' Any other error is left alone, so it continues as it would without the
#' handler.
#'
#' @param e The error
#' @return \code{NULL} for an error that is not a numerical failure
#' @keywords internal
#' @noRd
mmrm_tobit_optim_handler <- function(e) {
  if (grepl(mmrm_tobit_optim_failure_pattern, conditionMessage(e))) {
    invokeRestart("mmrm_tobit_optim_failed", conditionMessage(e))
  }
  NULL
}

#' The result of stats::optim() that failed numerically
#' @param message The message of the error
#' @return A list shaped like the parts of the \code{stats::optim()} result
#'   that \code{mmrm_tobit_fit_group()} uses, with \code{failure}
#' @keywords internal
#' @noRd
mmrm_tobit_optim_failed <- function(message) {
  list(
    par=NULL, value=NA_real_, convergence=NA_integer_,
    counts=c(`function`=NA_integer_, gradient=NA_integer_),
    message=message,
    failure=sprintf("the optimizer failed numerically: %s", message)
  )
}

#' Relative distance from the boundary of the parameter space
#' @keywords internal
#' @noRd
mmrm_tobit_boundary_factor <- 1e-6

#' What of a fitted covariance lies on the boundary of the parameter space
#'
#' A time is degenerate when its variance given the others is below
#' \code{mmrm_tobit_boundary_factor} of the largest variance, within a factor
#' of 1e4 of the floor that \code{mmrm_tobit_well_conditioned()} refuses, and
#' a pair of times when their correlation is within the same factor of plus or
#' minus one.
#'
#' @param sigma The fitted covariance
#' @param times The labels of the modeled times
#' @return One string naming what lies on the boundary, or \code{NA}
#' @keywords internal
#' @noRd
mmrm_tobit_boundary <- function(sigma, times) {
  scale <- max(diag(sigma))
  r <- tryCatch(chol(sigma), error=mmrm_tobit_null)
  conditional <- if (is.null(r)) rep(0, nrow(sigma)) else 1/diag(chol2inv(r))
  found <- character(0)
  low <- which(conditional < mmrm_tobit_boundary_factor*scale)
  if (length(low) > 0) {
    found <- sprintf(
      "variance at time %s given the others is %s",
      times[low], as.character(signif(conditional[low]/scale, 4))
    )
  }
  correlation <- stats::cov2cor(sigma)
  pairs <- which(upper.tri(correlation) & abs(correlation) > 1 - mmrm_tobit_boundary_factor, arr.ind=TRUE)
  if (nrow(pairs) > 0) {
    found <- c(
      found,
      sprintf(
        "correlation of times %s and %s is %s",
        times[pairs[, 1]], times[pairs[, 2]], as.character(signif(correlation[pairs], 4))
      )
    )
  }
  if (length(found) == 0) NA_character_ else paste(found, collapse="; ")
}

#' Warn about groups whose fit cannot be assessed
#' @param status The status of every group
#' @return \code{NULL}, invisibly
#' @keywords internal
#' @noRd
mmrm_tobit_warn_fits <- function(status) {
  if (any(status %in% c("boundary", "optim_error"))) {
    tobit_warn("tobit_mean_warning_boundary", call=sys.call(-1))
  }
  if (any(status %in% "not_converged")) {
    tobit_warn("tobit_mean_warning_not_converged", call=sys.call(-1))
  }
  invisible(NULL)
}

#' One group's rows of the times data frame
#' @param g The number of the group
#' @param fitted The fitted groups, from \code{mmrm_tobit_fit_group()}
#' @param group_values The groups' values, one row per group
#' @return A data frame
#' @keywords internal
#' @noRd
mmrm_tobit_times_rows <- function(g, fitted, group_values) {
  times <- fitted[[g]]$times
  cbind(list2DF(list(fit=rep(g, nrow(times))), nrow=nrow(times)), group_values[rep(g, nrow(times)), , drop=FALSE], times)
}
