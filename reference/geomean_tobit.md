# Calculate the censored geometric mean

The geometric mean is calculated as the exponential of the censored mean
of `log(x)`.

## Usage

``` r
geomean_tobit(x, lower = 0, upper = Inf, na.rm = TRUE, interval = FALSE, ...)
```

## Arguments

- x:

  A numeric vector

- lower, upper:

  The lower and upper bounds for censoring `x`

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
  [`mean_tobit`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md)

  `lower,upper`

  :   The lower and upper bounds for censoring `x`

  `include_equal,include_equal_lower,include_equal_upper`

  :   Should the bounds consider `x <= lower` and `x >= upper` (if
      `TRUE`) or `x < lower` and `x > upper` (if `FALSE`) to be
      censored? (`include_equal` is overridden by setting
      `include_equal_lower` or `include_equal_upper`.)

  `distribution`

  :   What distribution (Student `"t"`, the default, or normal,
      `"norm"`) should be used. If `"t"`, the degrees of freedom are the
      number of non-`NA` values in `x`, and the reported standard
      deviation is that of the fitted t distribution
      (`scale*sqrt(df/(df - 2))`), which is `NA` when there are two or
      fewer values.

## Value

A "geomean_tobit" class object (which also has the "mean_tobit" class)
which is a number with attributes for the standard deviation of `log(x)`
(sd), convergence information in the "message" attribute, and how the
result was reached in the "status" attribute, one of
`tobit_status_codes$status`.

## See also

Other Censored Descriptive Statistics:
[`mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md),
[`sd_tobit()`](https://humanpred.github.io/tobit.mean/reference/sd_tobit.md),
[`tobit_condition_classes`](https://humanpred.github.io/tobit.mean/reference/tobit_condition_classes.md),
[`tobit_status_codes`](https://humanpred.github.io/tobit.mean/reference/tobit_status_codes.md)

## Examples

``` r
geomean_tobit(c(2, 2, 3, 5, 6, 8), lower = 2, distribution = "norm")
#> [1] 3.235746
#> attr(,"sd")
#> [1] 0.758505
#> attr(,"message")
#> [1] "Successful convergence.  message from stats::optim(): CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"
#> attr(,"status")
#> [1] "converged"
#> attr(,"class")
#> [1] "geomean_tobit" "mean_tobit"   
```
