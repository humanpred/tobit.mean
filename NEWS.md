# tobit.mean 0.1.0.9000

* `mean_tobit()`, `geomean_tobit()`, and `sd_tobit()` results have a `"status"`
  attribute saying how the result was reached, one of the codes in the new
  exported `tobit_status_codes` (for example `"converged"`, `"not_converged"`,
  `"all_below_lower"`). The `"message"` attribute is unchanged.
* `as_mean_tobit()`, `as_geomean_tobit()`, and `as_sd_tobit()` take a `status`
  argument (`NULL` by default, giving no attribute, as before).
* Every error and warning has a class, listed in the new exported
  `tobit_condition_classes` (`tobit_mean_error_<what>` or
  `tobit_mean_warning_<what>`, with the parent class `tobit_mean_error` or
  `tobit_mean_warning`), so it can be handled without matching its message.
  The classes are added in front of those `stop()` and `warning()` gave
  (`simpleError` or `simpleWarning`, then `error` or `warning`, and
  `condition`), so code that tests for those keeps working; a printed
  condition now begins with its new class name.
  The messages are unchanged.
* New `mmrm_tobit()` fits a censored mixed model for repeated measures: within
  each group, a mean at every time and a multivariate normal covariance of a
  unit's values across the times (unstructured, AR(1) or compound symmetric,
  each with one variance or a variance per time), by exact maximum likelihood
  with values at or below their lower limit left-censored there and values at
  or above their upper limit right-censored there, giving the optimizer the
  analytic gradient of the likelihood and starting it from each time's own
  censored fit with the times independent.  `log_x = TRUE`
  models `log(x)`, as `geomean_tobit()` does.  Each group's fit has a status
  from `tobit_status_codes`, which gains `"boundary"`, `"too_few_units"`, and
  `"too_few_times"`.  A group whose values are all equal (at each time, with
  no censored value's limit below it) has the status `"single_value"`: its
  likelihood has no maximum, so the mean is stated as that value and nothing
  is fitted.
* New `outlier_tobit()` judges each value of a converged `mmrm_tobit()` fit
  against the rest of its unit and flags those improbable after a Holm,
  Bonferroni, or no adjustment within each group.
* `mmrm_tobit()` and `outlier_tobit()` need the mvtnorm package (1.5-0 or
  later), which is suggested rather than imported; when a fit or an assessment
  needs it and it is not installed, they stop with an error of class
  `tobit_mean_error_mvtnorm_missing`.

# tobit.mean 0.1.0

* Initial CRAN submission.
