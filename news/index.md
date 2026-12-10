# Changelog

## tobit.mean 0.1.0.9000

- [`mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md),
  [`geomean_tobit()`](https://humanpred.github.io/tobit.mean/reference/geomean_tobit.md),
  and
  [`sd_tobit()`](https://humanpred.github.io/tobit.mean/reference/sd_tobit.md)
  take an `interval` argument (`FALSE` by default; one value or one per
  value): where it is `TRUE`, the value is known only to lie between
  `lower` and `upper`, and `x` is ignored there, even when it is `NA`.
  When no value is quantified and one value lies within every interval
  and censored range, the likelihood has no maximum and the result is
  `NA` with the new status `"intervals_overlap"`. New error classes:
  `tobit_mean_error_interval_not_logical`,
  `tobit_mean_error_interval_length`, and
  `tobit_mean_error_interval_unbounded`.
- When the quantified values are all equal and every censored value’s
  range includes that value,
  [`mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md)
  gives that value with the status `"single_value"`. It compared the
  censored values as recorded, so
  `mean_tobit(c(5, 5, 3), lower = c(-Inf, -Inf, 6))`, where the value
  censored below 6 is recorded as 3, ran the optimizer toward a standard
  deviation of zero and returned `"not_converged"`.
- [`mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md),
  [`geomean_tobit()`](https://humanpred.github.io/tobit.mean/reference/geomean_tobit.md),
  and
  [`sd_tobit()`](https://humanpred.github.io/tobit.mean/reference/sd_tobit.md)
  results have a `"status"` attribute saying how the result was reached,
  one of the codes in the new exported `tobit_status_codes` (for example
  `"converged"`, `"not_converged"`, `"all_below_lower"`). The
  `"message"` attribute is unchanged.
- [`as_mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/as_mean_tobit.md),
  [`as_geomean_tobit()`](https://humanpred.github.io/tobit.mean/reference/as_geomean_tobit.md),
  and
  [`as_sd_tobit()`](https://humanpred.github.io/tobit.mean/reference/as_sd_tobit.md)
  take a `status` argument (`NULL` by default, giving no attribute, as
  before).
- Every error and warning has a class, listed in the new exported
  `tobit_condition_classes` (`tobit_mean_error_<what>` or
  `tobit_mean_warning_<what>`, with the parent class `tobit_mean_error`
  or `tobit_mean_warning`), so it can be handled without matching its
  message. The classes are added in front of those
  [`stop()`](https://rdrr.io/r/base/stop.html) and
  [`warning()`](https://rdrr.io/r/base/warning.html) gave (`simpleError`
  or `simpleWarning`, then `error` or `warning`, and `condition`), so
  code that tests for those keeps working; a printed condition now
  begins with its new class name. The messages are unchanged.
- [`mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md),
  [`geomean_tobit()`](https://humanpred.github.io/tobit.mean/reference/geomean_tobit.md),
  and
  [`sd_tobit()`](https://humanpred.github.io/tobit.mean/reference/sd_tobit.md)
  give [`stats::optim()`](https://rdrr.io/r/stats/optim.html) the
  analytic gradient of the censored log-likelihood instead of letting it
  use finite differences. Some fits that converged stopped instead with
  `ABNORMAL_TERMINATION_IN_LNSRCH` and returned `NA` (for example
  `mean_tobit(c(6.7, 2.1, 1.4, 1.7, 0.6), lower = 1.4, distribution = "norm")`,
  and the
  [`geomean_tobit()`](https://humanpred.github.io/tobit.mean/reference/geomean_tobit.md)
  test on R built without long doubles, which CRAN reported). `gr` can
  no longer be given in `...`, and the documentation of `...` no longer
  lists the [`stats::optim()`](https://rdrr.io/r/stats/optim.html)
  arguments that
  [`mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md)
  sets itself.

## tobit.mean 0.1.0

CRAN release: 2026-12-05

- Initial CRAN submission.
