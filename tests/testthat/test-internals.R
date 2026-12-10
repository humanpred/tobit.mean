# The tests are run via the main code to confirm that the internals are working
# as expected when there is a simple, direct test for the internal function from
# the main code.

test_that("negLogLik_tobit", {
  # Upper-censored values contribute P(X >= upper), lower-censored values
  # P(X <= lower), and observed values the density.
  expect_error(
    negLogLik_tobit(distribution="foo")
  )
  expect_error(
    negLogLik_tobit(x=1:2, lower_limit=1:3),
    regexp="length(x) == length(lower_limit) is not TRUE",
    fixed=TRUE
  )
  expect_error(
    negLogLik_tobit(x=1:2, lower_limit=1:2, upper_limit=3:5),
    regexp="length(x) == length(upper_limit) is not TRUE",
    fixed=TRUE
  )
  expect_error(
    negLogLik_tobit(x=1:2, lower_limit=1:2, upper_limit=3:4, mask_lower=c(TRUE, FALSE, FALSE)),
    regexp="length(x) == length(mask_lower) is not TRUE",
    fixed=TRUE
  )
  expect_error(
    negLogLik_tobit(x=1:2, lower_limit=1:2, upper_limit=3:4, mask_lower=c(TRUE, FALSE), mask_between=c(FALSE, FALSE, FALSE)),
    regexp="length(x) == length(mask_between) is not TRUE",
    fixed=TRUE
  )
  expect_error(
    negLogLik_tobit(x=1:2, lower_limit=1:2, upper_limit=3:4, mask_lower=c(TRUE, FALSE), mask_between=c(FALSE, FALSE), mask_upper=c(FALSE, FALSE, FALSE)),
    regexp="length(x) == length(mask_upper) is not TRUE",
    fixed=TRUE
  )
  expect_error(
    negLogLik_tobit(
      x=1:2, lower_limit=1:2, upper_limit=3:4,
      mask_lower=c(FALSE, TRUE), mask_between=c(FALSE, TRUE), mask_upper=c(FALSE, TRUE)
    ),
    regexp="mask_lower, mask_between, mask_upper, and mask_interval may not overlap"
  )
  expect_error(
    negLogLik_tobit(
      x=1:2, lower_limit=1:2, upper_limit=3:4,
      mask_lower=c(TRUE, TRUE), mask_between=c(FALSE, TRUE), mask_upper=c(FALSE, TRUE)
    ),
    regexp="mask_lower, mask_between, mask_upper, and mask_interval may not overlap"
  )
  expect_error(
    negLogLik_tobit(
      param=c(1, log(2), 1),
      x=1:3,
      lower_limit=rep(1.5, 3), upper_limit=rep(4, 3),
      mask_lower=c(TRUE, FALSE, FALSE),
      mask_between=c(FALSE, TRUE, FALSE),
      mask_upper=c(FALSE, FALSE, TRUE)
    ),
    regexp="param must have exactly 2 values"
  )
  expect_equal(
    negLogLik_tobit(
      param=c(2, 3),
      x=1:3,
      lower_limit=rep(1.5, 3), upper_limit=rep(4, 3),
      mask_lower=c(TRUE, FALSE, FALSE),
      mask_between=c(FALSE, TRUE, FALSE),
      mask_upper=c(FALSE, FALSE, TRUE),
      distribution="t"
    ),
    -sum(
      c(
        log(exp(2)) + dt(exp(2)*2 - 3, df=3, log=TRUE),
        pt(exp(2)*1.5 - 3, df=3, log.p=TRUE),
        pt(exp(2)*4 - 3, df=3, lower.tail=FALSE, log.p=TRUE)
      )
    )
  )
  expect_equal(
    negLogLik_tobit(
      param=c(1, log(2)),
      x=1:3,
      lower_limit=rep(1.5, 3), upper_limit=rep(4, 3),
      mask_lower=c(TRUE, FALSE, FALSE),
      mask_between=c(FALSE, TRUE, FALSE),
      mask_upper=c(FALSE, FALSE, TRUE)
    ),
    -sum(
      c(
        log(exp(1)) + dt(exp(1)*2 - log(2), df=3, log=TRUE),
        pt(exp(1)*1.5 - log(2), df=3, log.p=TRUE),
        pt(exp(1)*4 - log(2), df=3, lower.tail=FALSE, log.p=TRUE)
      )
    )
  )
})

test_that("negLogLik_tobit for the normal distribution", {
  # param = c(log(1/sigma), mu/sigma) with mu = 2, sigma = 0.5
  expect_equal(
    negLogLik_tobit(
      param=c(log(2), 4),
      x=1:3,
      lower_limit=rep(1.5, 3), upper_limit=rep(2.5, 3),
      mask_lower=c(TRUE, FALSE, FALSE),
      mask_between=c(FALSE, TRUE, FALSE),
      mask_upper=c(FALSE, FALSE, TRUE),
      distribution="norm"
    ),
    -sum(
      c(
        dnorm(2, mean=2, sd=0.5, log=TRUE),
        pnorm(1.5, mean=2, sd=0.5, log.p=TRUE),
        pnorm(2.5, mean=2, sd=0.5, lower.tail=FALSE, log.p=TRUE)
      )
    )
  )
})

test_that("gradNegLogLik_tobit is the gradient of negLogLik_tobit", {
  # Values below, between, and above the limits, including one far into the
  # lower tail, at a point away from the optimum
  args <-
    list(
      x=c(-3, 0.5, 1, 2, 4),
      lower_limit=c(-2, 0, 0, 0, 0), upper_limit=rep(3, 5),
      mask_lower=c(TRUE, FALSE, FALSE, FALSE, FALSE),
      mask_between=c(FALSE, TRUE, TRUE, TRUE, FALSE),
      mask_upper=c(FALSE, FALSE, FALSE, FALSE, TRUE)
    )
  central_difference <- function(param, distribution, h=1e-6) {
    vapply(
      1:2,
      function(i) {
        step <- c(0, 0)
        step[i] <- h
        (do.call(negLogLik_tobit, c(list(param + step), args, distribution=distribution)) -
           do.call(negLogLik_tobit, c(list(param - step), args, distribution=distribution)))/(2*h)
      },
      numeric(1)
    )
  }
  for (distribution in c("norm", "t")) {
    for (param in list(c(0, 0), c(0.7, -0.4), c(-1.2, 2.5))) {
      expect_equal(
        do.call(gradNegLogLik_tobit, c(list(param), args, distribution=distribution)),
        central_difference(param, distribution),
        tolerance=1e-7
      )
    }
  }
})

test_that("gradNegLogLik_tobit is finite far into the censored tails", {
  # pnorm() and pt() underflow to 0 here without log.p
  for (distribution in c("norm", "t")) {
    expect_true(all(is.finite(
      gradNegLogLik_tobit(
        param=c(0, 0), x=c(-50, 1, 2, 50),
        lower_limit=rep(-40, 4), upper_limit=rep(40, 4),
        mask_lower=c(TRUE, FALSE, FALSE, FALSE),
        mask_between=c(FALSE, TRUE, TRUE, FALSE),
        mask_upper=c(FALSE, FALSE, FALSE, TRUE),
        distribution=distribution
      )
    )))
  }
})

test_that("negLogLik_tobit gives an interval the probability between its limits", {
  # Two quantified values and intervals in the middle, low, and high
  param <- c(log(0.8), 0.3)
  gamma <- 0.8
  sigma <- 1/gamma
  mu <- 0.3/gamma
  x <- c(0.2, 1.1, 0, 0, 0)
  lower <- c(-Inf, -Inf, -0.5, -4, 2)
  upper <- c(Inf, Inf, 0.5, -3, 3.5)
  interval <- c(FALSE, FALSE, TRUE, TRUE, TRUE)
  direct <-
    sum(stats::dnorm(x[1:2], mu, sigma, log=TRUE)) +
    sum(log(stats::pnorm(upper[3:5], mu, sigma) - stats::pnorm(lower[3:5], mu, sigma)))
  # The density of x is that of gamma*x - delta times gamma.
  expect_equal(
    -negLogLik_tobit(
      param, x=x, lower_limit=lower, upper_limit=upper,
      mask_lower=rep(FALSE, 5), mask_between=!interval, mask_upper=rep(FALSE, 5),
      distribution="norm", mask_interval=interval
    ),
    direct
  )
  expect_error(
    negLogLik_tobit(
      param, x=x, lower_limit=lower, upper_limit=upper,
      mask_lower=rep(FALSE, 5), mask_between=rep(TRUE, 5), mask_upper=rep(FALSE, 5),
      distribution="norm", mask_interval=interval
    ),
    class="tobit_mean_error_internal"
  )
  expect_error(
    negLogLik_tobit(
      param, x=x, lower_limit=lower, upper_limit=upper,
      mask_lower=rep(FALSE, 5), mask_between=!interval, mask_upper=rep(FALSE, 5),
      distribution="norm", mask_interval=interval[-1]
    ),
    class="tobit_mean_error_internal"
  )
})

test_that("gradNegLogLik_tobit is the gradient of negLogLik_tobit with intervals", {
  # Every kind of value, with intervals narrow, wide, and far in each tail
  args <-
    list(
      x=c(-3, 0.5, 1, 4, 0, 0, 0, 0),
      lower_limit=c(-2, 0, 0, 0, 0.2, -1, -9, 6), upper_limit=c(3, 3, 3, 3, 0.3, 2, -8, 7),
      mask_lower=c(TRUE, rep(FALSE, 7)),
      mask_between=c(FALSE, TRUE, TRUE, rep(FALSE, 5)),
      mask_upper=c(FALSE, FALSE, FALSE, TRUE, rep(FALSE, 4)),
      mask_interval=c(rep(FALSE, 4), rep(TRUE, 4))
    )
  central_difference <- function(param, distribution, h=1e-6) {
    vapply(
      1:2,
      function(i) {
        step <- c(0, 0)
        step[i] <- h
        (do.call(negLogLik_tobit, c(list(param + step), args, distribution=distribution)) -
           do.call(negLogLik_tobit, c(list(param - step), args, distribution=distribution)))/(2*h)
      },
      numeric(1)
    )
  }
  for (distribution in c("norm", "t")) {
    for (param in list(c(0, 0), c(0.7, -0.4), c(-1.2, 2.5))) {
      expect_equal(
        do.call(gradNegLogLik_tobit, c(list(param), args, distribution=distribution)),
        central_difference(param, distribution),
        tolerance=1e-7, info=distribution
      )
    }
  }
})

test_that("the log-probability of an interval keeps its precision in the tails and when narrow", {
  # Integrated on the log scale, relative to the density at one end, so that
  # nothing underflows: pnorm(-40) does.
  by_integration <- function(a, b, distribution, df=5) {
    log_density <- function(z) tobit_log_density(z, distribution=distribution, df=df)
    anchor <- max(log_density(a), log_density(b))
    anchor + log(stats::integrate(function(z) exp(log_density(z) - anchor), a, b, rel.tol=1e-12)$value)
  }
  cases <- list(c(-0.5, 1), c(40, 41), c(-41, -40), c(0.1, 0.1 + 1e-6), c(-30, 30), c(8, 9))
  for (distribution in c("norm", "t")) {
    for (ab in cases) {
      expect_equal(
        tobit_log_prob_interval(ab[1], ab[2], distribution=distribution, df=5),
        by_integration(ab[1], ab[2], distribution),
        tolerance=1e-9, info=paste(distribution, ab[1], ab[2])
      )
    }
  }
  # Vectorized, choosing the tail per interval
  expect_equal(
    tobit_log_prob_interval(c(-41, 40), c(-40, 41), distribution="norm", df=5),
    c(by_integration(-41, -40, "norm"), by_integration(40, 41, "norm")),
    tolerance=1e-9
  )
})

test_that("tobit_log1mexp is log(1 - exp(x)) at both ends", {
  expect_equal(tobit_log1mexp(c(-0.1, -1, -5)), log(1 - exp(c(-0.1, -1, -5))))
  # Near zero, 1 - exp(x) is -x; far below, log(1 - exp(x)) is -exp(x).
  expect_equal(tobit_log1mexp(-1e-20), log(1e-20))
  expect_equal(tobit_log1mexp(-50), -exp(-50))
  expect_equal(tobit_log1mexp(0), -Inf)
})

test_that("a single value bounds nothing only when every range includes it", {
  # Quantified 5, 5; then a range per mask
  x <- c(5, 5, 0)
  mask <- function(i) replace(rep(FALSE, 3), i, TRUE)
  # Censored below 6, then below 4
  expect_true(tobit_single_value(x, c(0, 0, 6), rep(Inf, 3), mask(3), mask(0), mask(0)))
  expect_false(tobit_single_value(x, c(0, 0, 4), rep(Inf, 3), mask(3), mask(0), mask(0)))
  # At its limit, the range still includes the value.
  expect_true(tobit_single_value(x, c(0, 0, 5), rep(Inf, 3), mask(3), mask(0), mask(0)))
  # Censored above 4, then above 6
  expect_true(tobit_single_value(x, rep(-Inf, 3), c(9, 9, 4), mask(0), mask(3), mask(0)))
  expect_false(tobit_single_value(x, rep(-Inf, 3), c(9, 9, 6), mask(0), mask(3), mask(0)))
  # An interval from 4 to 6, then from 6 to 7
  expect_true(tobit_single_value(x, c(0, 0, 4), c(9, 9, 6), mask(0), mask(0), mask(3)))
  expect_false(tobit_single_value(x, c(0, 0, 6), c(9, 9, 7), mask(0), mask(0), mask(3)))
  # Two quantified values that differ
  expect_false(tobit_single_value(c(5, 6, 0), c(0, 0, 6), rep(Inf, 3), mask(3), mask(0), mask(0)))
})

test_that("ranges overlap when one value lies within all of them, their ends included", {
  overlap <- function(lower, upper, kind) {
    tobit_ranges_overlap(lower, upper, kind == "lower", kind == "upper", kind == "interval")
  }
  expect_true(overlap(c(8, 8), c(16, 16), c("interval", "interval")))
  # Touching at 2
  expect_true(overlap(c(1, 2), c(2, 3), c("interval", "interval")))
  expect_false(overlap(c(1, 2.5), c(2, 3), c("interval", "interval")))
  # An interval from 1 to 3 within a range censored below 5, then below 0.5
  expect_true(overlap(c(1, 5), c(3, Inf), c("interval", "lower")))
  expect_false(overlap(c(1, 0.5), c(3, Inf), c("interval", "lower")))
  # Censored above 2 with an interval from 1 to 3, then above 4
  expect_true(overlap(c(1, -Inf), c(3, 2), c("interval", "upper")))
  expect_false(overlap(c(1, -Inf), c(3, 4), c("interval", "upper")))
})

test_that("tobit_standardization", {
  # Censored values are replaced by their limits: c(5, 5, 6, 10)
  expect_equal(
    tobit_standardization(
      x=c(1, 5, 6, 12), lower=rep(5, 4), upper=rep(10, 4),
      mask_lower=c(TRUE, TRUE, FALSE, FALSE), mask_upper=c(FALSE, FALSE, FALSE, TRUE)
    ),
    list(center=mean(c(5, 5, 6, 10)), scale=sd(c(5, 5, 6, 10)))
  )
  # Intervals are replaced by their midpoints: c(5, 6, 7.5)
  expect_equal(
    tobit_standardization(
      x=c(1, 6, 0), lower=c(5, 5, 7), upper=c(10, 10, 8),
      mask_lower=c(TRUE, FALSE, FALSE), mask_upper=c(FALSE, FALSE, FALSE), mask_interval=c(FALSE, FALSE, TRUE)
    ),
    list(center=mean(c(5, 6, 7.5)), scale=sd(c(5, 6, 7.5)))
  )
  # All equal after replacement uses a unit scale
  expect_equal(
    tobit_standardization(
      x=c(4, 5), lower=c(5, 5), upper=c(Inf, Inf),
      mask_lower=c(TRUE, FALSE), mask_upper=c(FALSE, FALSE)
    ),
    list(center=5, scale=1)
  )
})

test_that("tobit_optim_error", {
  expect_equal(
    tobit_optim_error(simpleError("foo")),
    list(convergence=-1L, message="foo", error=TRUE)
  )
})

test_that("tobit_sd_from_scale", {
  expect_equal(tobit_sd_from_scale(2, distribution="norm", df=1), 2)
  expect_equal(tobit_sd_from_scale(2, distribution="t", df=10), 2*sqrt(10/8))
  expect_equal(tobit_sd_from_scale(2, distribution="t", df=2), NA_real_)
  # df is not used (or checked) for the normal distribution
  expect_equal(tobit_sd_from_scale(2, distribution="norm", df=NA), 2)
  expect_error(
    tobit_sd_from_scale(2, distribution="foo", df=10),
    regexp="'arg' should be one of"
  )
  msg_df <- "'df' must be a single, positive, non-NA number"
  expect_error(tobit_sd_from_scale(2, distribution="t", df=NA), regexp=msg_df)
  expect_error(tobit_sd_from_scale(2, distribution="t", df=0), regexp=msg_df)
  expect_error(tobit_sd_from_scale(2, distribution="t", df=c(3, 4)), regexp=msg_df)
})
