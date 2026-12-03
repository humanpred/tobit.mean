# tobit.mean

<!-- badges: start -->
[![R-CMD-check](https://github.com/humanpred/tobit.mean/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/humanpred/tobit.mean/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/humanpred/tobit.mean/graph/badge.svg)](https://app.codecov.io/gh/humanpred/tobit.mean)
<!-- badges: end -->

The goal of tobit.mean is to calculate descriptive statistics of censored
vectors (for example, concentrations below a limit of quantification).  The
arithmetic mean, geometric mean, standard deviation, and coefficient of
variation are estimated by maximum likelihood with the Tobit model, so censored
values are accounted for rather than dropped or replaced.

## Installation

You can install the development version of tobit.mean from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("humanpred/tobit.mean")
```

## Example

Calculate the mean of a vector where values at or below 0.5 are censored:

``` r
library(tobit.mean)
tobit.mean::mean_tobit(c(0, 1, 4, 10), lower = 0.5, distribution = "t")
```

## Censored repeated measures

`mmrm_tobit()` fits a censored mixed model for repeated measures (a mean at
every time and a covariance across the times within a unit, such as a
subject), and `outlier_tobit()` flags values that are improbable given the
rest of their unit.  Both need the [mvtnorm](https://cran.r-project.org/package=mvtnorm)
package.

``` r
fit <- mmrm_tobit(conc, unit = subject, time = nominal_time, lower = lloq,
                  log_x = TRUE, covariance = "csh")
outliers <- outlier_tobit(fit)
outliers[which(outliers$flagged), ]
```
