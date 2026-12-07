#' Names a grouping of mmrm_tobit() may not have: the other columns of its
#' results and of those of outlier_tobit()
#'
#' Defined here, before the table of condition classes, because the message of
#' tobit_mean_error_group_name_reserved lists them.
#' @keywords internal
#' @noRd
mmrm_tobit_reserved_names <- c(
  # fits
  "status", "covariance", "n_unit", "n_time", "n_value", "n_censored", "n_parameter", "loglik", "convergence",
  "n_evaluation", "message", "boundary", "assessed",
  # times
  "fit", "time", "n_quantified", "modeled", "mean", "sd",
  # outlier_tobit()
  "unit", "x", "censored", "above_upper", "reference", "p_value", "p_adjusted", "flagged"
)

#' Classes of the errors and warnings of the censored statistics
#'
#' Every error and warning the package raises has a class from this table,
#' so a caller can handle one without matching its message. The classes
#' follow one pattern: \code{tobit_mean_error_<what>} for an error and
#' \code{tobit_mean_warning_<what>} for a warning, and every error also has
#' the class \code{"tobit_mean_error"} (every warning
#' \code{"tobit_mean_warning"}) before the classes \code{stop()} and
#' \code{warning()} gave in 0.1.0: \code{"simpleError"}, \code{"error"},
#' and \code{"condition"} (\code{"simpleWarning"}, \code{"warning"}, and
#' \code{"condition"}). The classes are added in front, and the messages
#' and calls are unchanged from 0.1.0, so \code{tryCatch(..., error = )},
#' \code{inherits(e, "simpleError")}, and code that matches the message keep
#' working. A printed condition shows its first class, so it begins with the
#' new class name.
#'
#' @eval tobit_condition_rd()
#' @format A data.frame with one row per class: \code{class}, \code{type}
#'   (\code{"error"} or \code{"warning"}), \code{message} (the message, or
#'   \code{NA} for \code{"tobit_mean_error_internal"}, whose message names the
#'   check that failed), and \code{meaning}
#' @family Censored Descriptive Statistics
#' @examples
#' tobit_condition_classes
#' tryCatch(
#'   mean_tobit(1:3, lower = 2, upper = 2),
#'   tobit_mean_error_limits_not_ordered = function(e) conditionMessage(e)
#' )
#' @export
tobit_condition_classes <-
  rbind(
    data.frame(
      class="tobit_mean_error_mu_not_scalar", type="error", message="'mu' must be a scalar",
      meaning="The mean given to a constructor such as as_mean_tobit() is not one value."
    ),
    data.frame(
      class="tobit_mean_error_sd_not_scalar", type="error", message="'sd' must be a scalar",
      meaning="The standard deviation given to a constructor such as as_mean_tobit() is not one value."
    ),
    data.frame(
      class="tobit_mean_error_mu_not_numeric", type="error", message="'mu' must be numeric",
      meaning="The mean given to a constructor such as as_mean_tobit() is not a number."
    ),
    data.frame(
      class="tobit_mean_error_sd_not_numeric", type="error", message="'sd' must be numeric",
      meaning="The standard deviation given to a constructor such as as_mean_tobit() is not a number."
    ),
    data.frame(
      class="tobit_mean_error_sd_without_mu", type="error", message="'sd' must be NA when 'mu' is NA",
      meaning="A standard deviation was given with a missing mean."
    ),
    data.frame(
      class="tobit_mean_error_status_invalid", type="error",
      message="'status' must be NULL or one of tobit_status_codes$status",
      meaning="The status given to a constructor such as as_mean_tobit() is not one of tobit_status_codes."
    ),
    data.frame(
      class="tobit_mean_error_convert_not_na", type="error",
      message="mean_tobit can only be converted to a geomean_tobit if it is NA",
      meaning="A mean_tobit with a value was given to as_geomean_tobit()."
    ),
    data.frame(
      class="tobit_mean_error_x_is_mean_tobit", type="error", message="'x' may not have class 'mean_tobit'",
      meaning="A result of the package was given as the values."
    ),
    data.frame(
      class="tobit_mean_error_lower_not_numeric", type="error", message="lower must be a numeric",
      meaning="The lower limit is not numeric."
    ),
    data.frame(
      class="tobit_mean_error_lower_missing", type="error", message="lower may not have missing values",
      meaning="The lower limit has a missing value."
    ),
    data.frame(
      class="tobit_mean_error_lower_length", type="error", message="lower must be a scalar or the same length as x",
      meaning="The lower limit is neither one value nor one per value."
    ),
    data.frame(
      class="tobit_mean_error_upper_not_numeric", type="error", message="upper must be a numeric",
      meaning="The upper limit is not numeric."
    ),
    data.frame(
      class="tobit_mean_error_upper_missing", type="error", message="upper may not have missing values",
      meaning="The upper limit has a missing value."
    ),
    data.frame(
      class="tobit_mean_error_upper_length", type="error", message="upper must be a scalar or the same length as x",
      meaning="The upper limit is neither one value nor one per value."
    ),
    data.frame(
      class="tobit_mean_error_limits_not_ordered", type="error", message="each lower must be less than upper",
      meaning="A lower limit is not below its upper limit."
    ),
    data.frame(
      class="tobit_mean_error_x_not_finite", type="error",
      message="'x' must be finite unless it is censored at a finite limit",
      meaning="A value that is not censored, or a limit a censored value takes, is not finite."
    ),
    data.frame(
      class="tobit_mean_error_geomean_nonpositive", type="error",
      message="'x' and 'lower' cannot both be <= 0 at the same time",
      meaning="geomean_tobit() has a value and its lower limit both at or below zero."
    ),
    data.frame(
      class="tobit_mean_error_geomean_upper_nonpositive", type="error",
      message="some 'upper' values were at or below zero",
      meaning="geomean_tobit() has an upper limit at or below zero."
    ),
    data.frame(
      class="tobit_mean_error_x_not_numeric", type="error", message="'x' must be numeric",
      meaning="The values given to mmrm_tobit() are not numeric."
    ),
    data.frame(
      class="tobit_mean_error_no_values", type="error", message="'x' must have at least one value",
      meaning="No values were given to mmrm_tobit()."
    ),
    data.frame(
      class="tobit_mean_error_keys_invalid", type="error",
      message="'unit', 'time', and each grouping must be atomic vectors the same length as 'x'",
      meaning="A unit, time, or grouping given to mmrm_tobit() is not a vector of one element per value."
    ),
    data.frame(
      class="tobit_mean_error_unit_missing", type="error", message="'unit' may not have missing values",
      meaning="A unit given to mmrm_tobit() is missing."
    ),
    data.frame(
      class="tobit_mean_error_time_missing", type="error", message="'time' may not have missing values",
      meaning="A time given to mmrm_tobit() is missing."
    ),
    data.frame(
      class="tobit_mean_error_group_missing", type="error", message="'group' may not have missing values",
      meaning="A grouping value given to mmrm_tobit() is missing."
    ),
    data.frame(
      class="tobit_mean_error_group_name_reserved", type="error",
      message=paste(
        "a grouping may not have the name of a column of the results:",
        paste0("'", mmrm_tobit_reserved_names, "'", collapse=", ")
      ),
      meaning="A grouping given to mmrm_tobit() has the name of another column of its results."
    ),
    data.frame(
      class="tobit_mean_error_flag_invalid", type="error",
      message="'log_x', 'include_equal', and 'na.rm' must each be TRUE or FALSE",
      meaning="A logical argument of mmrm_tobit() is not a single TRUE or FALSE."
    ),
    data.frame(
      class="tobit_mean_error_min_quantified_invalid", type="error",
      message="'min_quantified' must be a single whole number of at least 1",
      meaning="The number of quantified values a time of mmrm_tobit() needs is not a positive whole number."
    ),
    data.frame(
      class="tobit_mean_error_min_fraction_invalid", type="error",
      message="'min_fraction' must be a single number from 0 to 1",
      meaning="The fraction of quantified values a time of mmrm_tobit() needs is not a number from 0 to 1."
    ),
    data.frame(
      class="tobit_mean_error_control_invalid", type="error",
      message=paste(
        "'control' must be a named list of at most 'maxit' (a whole number of at least 1),",
        "'reltol' (a number above zero), and 'abstol' (a number)"
      ),
      meaning="The control of stats::optim() given to mmrm_tobit() has another entry or an invalid value."
    ),
    data.frame(
      class="tobit_mean_error_log_nonpositive", type="error",
      message="with log_x = TRUE, every value that is not censored, and the limit of every value that is, must be above zero",
      meaning="mmrm_tobit() with log_x = TRUE has a quantified value, or the limit of a censored value, at or below zero."
    ),
    data.frame(
      class="tobit_mean_error_duplicate_time", type="error",
      message="a unit may have only one value at each time of a group",
      meaning="mmrm_tobit() has two values that are not NA for one unit at one time in one group."
    ),
    data.frame(
      class="tobit_mean_error_unidentifiable", type="error",
      message=paste(
        "an unstructured covariance cannot be identified for some groups:",
        "it needs more units than modeled times, and every pair of modeled times observed together in at least",
        "three units; choose covariance = \"ar1h\" or \"csh\" (or \"ar1\" or \"cs\"),",
        "or model fewer times with 'min_quantified' and 'min_fraction'"
      ),
      meaning="mmrm_tobit() was asked for an unstructured covariance that the data of a group cannot identify."
    ),
    data.frame(
      class="tobit_mean_error_mvtnorm_missing", type="error",
      message="the mvtnorm package, version 1.5-0 or later, is required; install it with install.packages(\"mvtnorm\")",
      meaning="mmrm_tobit() or outlier_tobit() was called without mvtnorm 1.5-0 or later installed."
    ),
    data.frame(
      class="tobit_mean_error_not_mmrm_tobit", type="error", message="'object' must be the result of mmrm_tobit()",
      meaning="Something other than a result of mmrm_tobit() was given to outlier_tobit()."
    ),
    data.frame(
      class="tobit_mean_error_alpha_invalid", type="error", message="'alpha' must be a single number from 0 to 1",
      meaning="The level given to outlier_tobit() is not a number from 0 to 1."
    ),
    data.frame(
      class="tobit_mean_error_internal", type="error", message=NA_character_,
      meaning="A check inside the package failed; its message names the check. Please report it as a bug."
    ),
    data.frame(
      class="tobit_mean_warning_sd_ignored", type="warning",
      message="'sd' is ignored for object conversion (sd is taken from the object)",
      meaning="A standard deviation was given to the conversion of a result, which keeps its own."
    ),
    data.frame(
      class="tobit_mean_warning_message_ignored", type="warning",
      message="'message' is ignored for object conversion (message is taken from the object)",
      meaning="A message was given to the conversion of a result, which keeps its own."
    ),
    data.frame(
      class="tobit_mean_warning_status_ignored", type="warning",
      message="'status' is ignored for object conversion (status is taken from the object)",
      meaning="A status was given to the conversion of a result, which keeps its own."
    ),
    data.frame(
      class="tobit_mean_warning_x_negative", type="warning",
      message="some 'x' values were below zero, setting to zero",
      meaning="geomean_tobit() set values below zero to zero."
    ),
    data.frame(
      class="tobit_mean_warning_lower_negative", type="warning",
      message="some 'lower' values were below zero, setting to zero",
      meaning="geomean_tobit() set lower limits below zero to zero."
    ),
    data.frame(
      class="tobit_mean_warning_boundary", type="warning",
      message=paste(
        "the fitted covariance of some groups is on the boundary of its parameter space, or the optimizer failed",
        "numerically on the way there; their values are not assessed (see the 'boundary' column of 'fits')"
      ),
      meaning="mmrm_tobit() has a group with status \"boundary\" or \"optim_error\"."
    ),
    data.frame(
      class="tobit_mean_warning_not_converged", type="warning",
      message=paste(
        "the fit of some groups did not converge; their values are not assessed",
        "(raise 'control = list(maxit = )', or choose a covariance structure with fewer parameters)"
      ),
      meaning="mmrm_tobit() has a group with status \"not_converged\"."
    )
  )

#' The documentation of the condition classes, from the table itself
#'
#' @return Roxygen lines: a section listing \code{tobit_condition_classes}
#' @keywords internal
#' @noRd
tobit_condition_rd <- function() {
  message <- ifelse(is.na(tobit_condition_classes$message), "", sprintf(" (\"%s\")", tobit_condition_classes$message))
  c(
    "@section Classes:",
    "\\describe{",
    sprintf(
      "  \\item{\\code{%s}}{%s: %s%s}",
      tobit_condition_classes$class, tobit_condition_classes$type, tobit_condition_classes$meaning,
      gsub("([{}\\\\%])", "\\\\\\1", message)
    ),
    "}"
  )
}

#' Raise an error of one of the package's classes
#'
#' The message is that of the class in \code{tobit_condition_classes}, so the
#' table and the raised error cannot disagree.
#'
#' @param class A class of \code{tobit_condition_classes} with type
#'   \code{"error"}
#' @param detail The description of the failed check, given only for
#'   \code{"tobit_mean_error_internal"} (the one class without a fixed message)
#' @param call The call the error is reported in: that of the function that
#'   raises it, as \code{stop()} gives
#' @return Does not return
#' @keywords internal
#' @noRd
tobit_abort <- function(class, detail=NULL, call=sys.call(-1)) {
  message <- tobit_condition_message(class, "error", detail)
  stop(
    structure(class=c(class, "tobit_mean_error", "simpleError", "error", "condition"), list(message=message, call=call))
  )
}

#' Raise a warning of one of the package's classes
#'
#' The message is that of the class in \code{tobit_condition_classes}.
#'
#' @param class A class of \code{tobit_condition_classes} with type
#'   \code{"warning"}
#' @inheritParams tobit_abort
#' @return The message, invisibly, as \code{warning()} returns it
#' @keywords internal
#' @noRd
tobit_warn <- function(class, call=sys.call(-1)) {
  message <- tobit_condition_message(class, "warning", detail=NULL)
  warning(
    structure(
      class=c(class, "tobit_mean_warning", "simpleWarning", "warning", "condition"), list(message=message, call=call)
    )
  )
}

#' Raise an error of one of the package's classes unless a check holds
#'
#' As \code{stopifnot()}: the check holds when it is logical, has no
#' \code{NA}, and is all \code{TRUE}.
#'
#' @param check The check
#' @inheritParams tobit_abort
#' @return \code{NULL}, invisibly, when the check holds
#' @keywords internal
#' @noRd
tobit_check <- function(check, class, detail=NULL) {
  if (!(is.logical(check) && !anyNA(check) && all(check))) {
    tobit_abort(class, detail=detail, call=sys.call(-1))
  }
  invisible(NULL)
}

#' The message of one of the package's condition classes
#'
#' Refuses a class that is not in \code{tobit_condition_classes} with the
#' given type, a \code{detail} for a class with a fixed message, and a missing
#' \code{detail} for the class without one.
#'
#' @inheritParams tobit_abort
#' @param type \code{"error"} or \code{"warning"}
#' @return The message: the one in \code{tobit_condition_classes}, or
#'   \code{detail} for the class without a fixed message
#' @keywords internal
#' @noRd
tobit_condition_message <- function(class, type, detail) {
  row <-
    if (is.character(class) && length(class) == 1) {
      tobit_condition_classes$class %in% class & tobit_condition_classes$type == type
    } else {
      FALSE
    }
  problem <-
    if (sum(row) != 1) {
      paste("Unknown", type, "class:", paste(class, collapse=", "))
    } else if (is.na(tobit_condition_classes$message[row])) {
      if (!(is.character(detail) && length(detail) == 1 && !is.na(detail))) {
        paste("The", class, "condition needs a detail")
      }
    } else if (!is.null(detail)) {
      paste("The", class, "condition has a fixed message and takes no detail")
    }
  if (!is.null(problem)) {
    stop(
      structure(
        class=c("tobit_mean_error_internal", "tobit_mean_error", "simpleError", "error", "condition"),
        list(message=paste0(problem, ", please report this as a bug"), call=NULL)
      )
    )
  }
  if (is.na(tobit_condition_classes$message[row])) {
    detail
  } else {
    tobit_condition_classes$message[row]
  }
}
