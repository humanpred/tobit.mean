# Calculate a censored mean

Calculate a censored mean

## Usage

``` r
mean_tobit(
  x,
  lower = -Inf,
  upper = Inf,
  include_equal = TRUE,
  include_equal_lower = include_equal,
  include_equal_upper = include_equal,
  distribution = c("t", "norm"),
  na.rm = TRUE,
  interval = FALSE,
  ...
)
```

## Arguments

- x:

  A numeric vector

- lower, upper:

  The lower and upper bounds for censoring `x`

- include_equal, include_equal_lower, include_equal_upper:

  Should the bounds consider `x <= lower` and `x >= upper` (if `TRUE`)
  or `x < lower` and `x > upper` (if `FALSE`) to be censored?
  (`include_equal` is overridden by setting `include_equal_lower` or
  `include_equal_upper`.)

- distribution:

  What distribution (Student `"t"`, the default, or normal, `"norm"`)
  should be used. If `"t"`, the degrees of freedom are the number of
  non-`NA` values in `x`, and the reported standard deviation is that of
  the fitted t distribution (`scale*sqrt(df/(df - 2))`), which is `NA`
  when there are two or fewer values.

- na.rm:

  A logical value indicating whether `NA` values should be stripped from
  `x` before the computation proceeds.

- interval:

  Is the value known only to lie between `lower` and `upper`
  (interval-censored)? One logical value, or one per value of `x`. The
  value of `x` is ignored where `interval` is `TRUE`, and may be `NA`;
  `include_equal` does not apply. An interval with an infinite end is
  censored at its finite end.

- ...:

  Arguments passed on to
  [`stats::optim`](https://rdrr.io/r/stats/optim.html)

  `control`

  :   a [`list`](https://rdrr.io/r/base/list.html) of control
      parameters. See ‘Details’.

  `hessian`

  :   Logical. Should a numerically differentiated Hessian matrix be
      returned?

## Value

A 'mean_tobit' object which is a number with attributes for the standard
deviation (sd), convergence information in the "message" attribute, and
how the result was reached in the "status" attribute, one of
`tobit_status_codes$status`.

## Details

When no values are censored, the ordinary
[`mean()`](https://rdrr.io/r/base/mean.html) and
[`sd()`](https://rdrr.io/r/stats/sd.html) are returned. When there are
no uncensored values, the mean cannot be estimated and `NA` is returned,
unless some are intervals and no value lies within every interval and
censored range. When the uncensored values are all equal, and every
censored range and interval includes that value, the likelihood has no
maximum: the mean is that value and the standard deviation is `NA`.

Values of `x` must be finite unless they are censored at a finite limit
(for example, `-Inf` with `lower = 0`).

With the normal distribution, the log-likelihood of an interval, like
that of a censored value, is concave in the parameters of Olsen (1978),
so the estimate is unique.

## References

Tobin J. Estimation of Relationships for Limited Dependent Variables.
Econometrica. 1958;26(1):24-36.
[doi:10.2307/1907382](https://doi.org/10.2307/1907382)

Olsen RJ. Note on the Uniqueness of the Maximum Likelihood Estimator for
the Tobit Model. Econometrica. 1978;46(5):1211-1215.
[doi:10.2307/1911445](https://doi.org/10.2307/1911445)

## See also

Other Censored Descriptive Statistics:
[`geomean_tobit()`](https://humanpred.github.io/tobit.mean/reference/geomean_tobit.md),
[`sd_tobit()`](https://humanpred.github.io/tobit.mean/reference/sd_tobit.md),
[`tobit_condition_classes`](https://humanpred.github.io/tobit.mean/reference/tobit_condition_classes.md),
[`tobit_status_codes`](https://humanpred.github.io/tobit.mean/reference/tobit_status_codes.md)

## Examples

``` r
# Values at or below 2 are censored (for example, below a limit of
# quantification)
mean_tobit(c(2, 2, 3, 5, 6, 8), lower = 2, distribution = "norm")
#> [1] 3.682552
#> attr(,"sd")
#> [1] 3.100172
#> attr(,"message")
#> [1] "Successful convergence.  message from stats::optim(): CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"
#> attr(,"status")
#> [1] "converged"
#> attr(,"class")
#> [1] "mean_tobit"
# Titers known only to lie between two dilutions
mean_tobit(
  rep(NA, 5), lower = c(2, 4, 4, 8, 16), upper = c(4, 8, 8, 16, 32),
  interval = TRUE, distribution = "norm"
)
#> [1] 9.148311
#> attr(,"sd")
#> [1] 5.820846
#> attr(,"message")
#> [1] "Successful convergence.  message from stats::optim(): CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"
#> attr(,"status")
#> [1] "converged"
#> attr(,"class")
#> [1] "mean_tobit"
```
