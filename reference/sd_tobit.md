# Calculate the censored standard deviation

Since the standard deviation is almost always desired with the mean, it
is more efficient to use
[`as_sd_tobit()`](https://humanpred.github.io/tobit.mean/reference/as_sd_tobit.md)
on the mean object instead of calculating the standard deviation
separately.

## Usage

``` r
sd_tobit(...)
```

## Arguments

- ...:

  Arguments passed on to
  [`mean_tobit`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md)

  `x`

  :   A numeric vector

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

  `na.rm`

  :   A logical value indicating whether `NA` values should be stripped
      from `x` before the computation proceeds.

  `interval`

  :   Is the value known only to lie between `lower` and `upper`
      (interval-censored)? One logical value, or one per value of `x`.
      The value of `x` is ignored where `interval` is `TRUE`, and may be
      `NA`; `include_equal` does not apply. An interval with an infinite
      end is censored at its finite end.

## Value

A "sd_tobit" class object

## See also

Other Censored Descriptive Statistics:
[`geomean_tobit()`](https://humanpred.github.io/tobit.mean/reference/geomean_tobit.md),
[`mean_tobit()`](https://humanpred.github.io/tobit.mean/reference/mean_tobit.md),
[`tobit_condition_classes`](https://humanpred.github.io/tobit.mean/reference/tobit_condition_classes.md),
[`tobit_status_codes`](https://humanpred.github.io/tobit.mean/reference/tobit_status_codes.md)

## Examples

``` r
sd_tobit(c(2, 2, 3, 5, 6, 8), lower = 2, distribution = "norm")
#> [1] 3.100172
#> attr(,"mu")
#> [1] 3.682552
#> attr(,"message")
#> [1] "Successful convergence.  message from stats::optim(): CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"
#> attr(,"status")
#> [1] "converged"
#> attr(,"class")
#> [1] "sd_tobit"   "mean_tobit"
```
