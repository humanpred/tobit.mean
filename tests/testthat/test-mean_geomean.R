# Reference values are maximum likelihood estimates from
# survival::survreg(Surv(t1, t2, type = "interval2") ~ 1) with
# rel.tolerance = 1e-12, where censored values are open-ended intervals at
# their limit.  For dist = "t" (parms = df = length(x)), the standard deviation
# is scale*sqrt(df/(df - 2)).  The tolerance reflects stats::optim()'s default
# convergence criterion.
tol_mle <- 1e-5

expect_tobit <- function(object, mu, sd, message = NULL, tolerance = tol_mle) {
  expect_s3_class(object, "mean_tobit")
  expect_equal(as.numeric(object), mu, tolerance = tolerance)
  expect_equal(attr(object, "sd", exact = TRUE), sd, tolerance = tolerance)
  if (!is.null(message)) {
    expect_equal(attr(object, "message", exact = TRUE), message)
  }
}

# The message stats::optim() gives when L-BFGS-B converges by relative
# reduction of the objective, taken from a quadratic that always converges so
# that the expected text follows any change in stats::optim().
msg_converged <-
  paste(
    "Successful convergence.  message from stats::optim():",
    stats::optim(c(0, 0), function(p) sum((p - c(1, 2))^2), method="L-BFGS-B")$message
  )

test_that("mean_tobit without censoring is the ordinary mean and sd", {
  expect_equal(
    mean_tobit(1:10, distribution="norm"),
    structure(
      5.5, sd = stats::sd(1:10),
      message = "All values between lower and upper, standard mean/sd calculated",
      status = "uncensored",
      class = "mean_tobit"
    )
  )
  # The distribution does not matter without censoring
  expect_equal(mean_tobit(1:10, distribution="t"), mean_tobit(1:10, distribution="norm"))
})

test_that("mean_tobit matches survreg for the normal distribution", {
  expect_tobit(
    mean_tobit(1:10, lower=5, distribution="norm"),
    mu=5.276773312, sd=3.188993582, message=msg_converged
  )
  expect_tobit(
    mean_tobit(1:10, upper=7, distribution="norm"),
    mu=5.800342405, sd=3.311776726, message=msg_converged
  )
  expect_tobit(
    mean_tobit(1:10, lower=3, upper=8, distribution="norm"),
    mu=5.5, sd=4.651107723, message=msg_converged
  )
  # Per-element limits
  expect_tobit(
    mean_tobit(c(0.5, 1, 2, 3, 4, 6), lower=c(1, 1, 1, 2.5, 0, 0), distribution="norm"),
    mu=2.309658957, sd=2.479604377, message=msg_converged
  )
})

test_that("mean_tobit matches survreg for the t distribution and reports its sd", {
  expect_tobit(
    mean_tobit(1:10, lower=5, distribution="t"),
    mu=5.323688428, sd=3.450330040, message=msg_converged
  )
  expect_tobit(
    mean_tobit(1:10, lower=3, upper=8, distribution="t"),
    mu=5.5, sd=5.016194530, message=msg_converged
  )
})

test_that("mean_tobit defaults to the t distribution and checks distribution", {
  expect_equal(
    mean_tobit(1:10, lower=5),
    mean_tobit(1:10, lower=5, distribution="t")
  )
  expect_error(
    mean_tobit(1:10, lower=5, distribution="foo"),
    regexp="'arg' should be one of"
  )
})

test_that("mean_tobit sd is NA for the t distribution with df <= 2", {
  result <- mean_tobit(c(1, 2), lower=1.5, distribution="t")
  expect_false(is.na(as.numeric(result)))
  expect_true(is.na(attr(result, "sd", exact=TRUE)))
  # With df = 3 the sd is estimable
  expect_false(is.na(attr(mean_tobit(c(1, 2, 3), lower=1.5, distribution="t"), "sd", exact=TRUE)))
})

test_that("mean_tobit include_equal arguments control censoring at the limit", {
  # With include_equal=FALSE, 5 is observed and 1 to 4 are censored below 5
  expect_tobit(
    mean_tobit(1:10, lower=5, include_equal=FALSE, distribution="norm"),
    mu=5.734342486, sd=2.707546943
  )
  expect_equal(
    mean_tobit(1:10, lower=5, include_equal_lower=FALSE, distribution="norm"),
    mean_tobit(1:10, lower=5, include_equal=FALSE, distribution="norm")
  )
  # 7 is observed and 8 to 10 are censored above 7
  expect_tobit(
    mean_tobit(1:10, upper=7, include_equal_upper=FALSE, distribution="norm"),
    mu=5.446710726, sd=2.887928701
  )
})

test_that("mean_tobit handles NA values", {
  expect_equal(
    mean_tobit(c(NA, 1:10), lower=5, distribution="norm"),
    mean_tobit(1:10, lower=5, distribution="norm")
  )
  # Per-element limits drop the elements matching NA values of x
  expect_equal(
    mean_tobit(c(NA, 1:10), lower=c(100, rep(5, 10)), distribution="norm"),
    mean_tobit(1:10, lower=5, distribution="norm")
  )
  expect_equal(
    mean_tobit(c(NA, 1:10), lower=5, na.rm=FALSE),
    as_mean_tobit(NA_real_, NA_real_, "Some values were NA, and na.rm=FALSE", "na_not_removed")
  )
  expect_equal(
    mean_tobit(c(NA, NA)),
    as_mean_tobit(NA_real_, NA_real_, "All values were NA", "all_na")
  )
  expect_equal(
    mean_tobit(numeric(0)),
    as_mean_tobit(NA_real_, NA_real_, "No values were given", "no_values")
  )
})

test_that("mean_tobit degenerate censoring patterns", {
  expect_equal(
    mean_tobit(1:3, upper=1),
    as_mean_tobit(NA_real_, NA_real_, "all values above upper", "all_above_upper")
  )
  expect_equal(
    mean_tobit(1:3, lower=3),
    as_mean_tobit(NA_real_, NA_real_, "all values below lower", "all_below_lower")
  )
  expect_equal(
    mean_tobit(c(1, 10), lower=1, upper=10),
    as_mean_tobit(NA_real_, NA_real_, "no values between lower and upper", "none_between")
  )
  expect_equal(
    mean_tobit(c(1, 1, 1), lower=c(1, 0, 0)),
    as_mean_tobit(1, NA_real_, "single unique value", "single_value")
  )
  expect_equal(
    mean_tobit(5),
    as_mean_tobit(5, NA_real_, "All values between lower and upper, standard mean/sd calculated", "uncensored")
  )
})

test_that("mean_tobit with intervals matches survreg", {
  # Titers known only to lie between dilutions
  expect_tobit(
    mean_tobit(rep(NA, 5), lower=c(2, 4, 4, 8, 16), upper=c(4, 8, 8, 16, 32), interval=TRUE, distribution="norm"),
    mu=9.148304456, sd=5.820842275, message=msg_converged
  )
  # Quantified values, one censored below 1, one above 9, and intervals from 1
  # to 3 and from 4 to 7
  x <- c(2, 3.5, 5, 6, 0.5, 10, NA, NA)
  lower <- c(rep(-Inf, 4), 1, -Inf, 1, 4)
  upper <- c(rep(Inf, 5), 9, 3, 7)
  interval <- c(rep(FALSE, 6), TRUE, TRUE)
  expect_tobit(
    mean_tobit(x, lower=lower, upper=upper, interval=interval, distribution="norm"),
    mu=4.213413783, sd=3.206287433, message=msg_converged
  )
  expect_tobit(
    mean_tobit(x, lower=lower, upper=upper, interval=interval, distribution="t"),
    mu=4.081252916, sd=3.342908009, message=msg_converged
  )
  # sd_tobit() passes interval on.
  expect_equal(
    as.numeric(sd_tobit(x, lower=lower, upper=upper, interval=interval, distribution="norm")),
    3.206287433, tolerance=tol_mle
  )
})

test_that("the value of an interval is ignored, even when it is NA", {
  lower <- c(-Inf, -Inf, 1, 4)
  upper <- c(Inf, Inf, 3, 7)
  interval <- c(FALSE, FALSE, TRUE, TRUE)
  reference <- mean_tobit(c(2, 5, NA, NA), lower=lower, upper=upper, interval=interval, distribution="norm")
  expect_equal(attr(reference, "status"), "converged")
  expect_identical(
    mean_tobit(c(2, 5, -100, Inf), lower=lower, upper=upper, interval=interval, distribution="norm"),
    reference
  )
  # Not dropped, and not a missing value when na.rm is FALSE
  expect_identical(
    mean_tobit(c(2, 5, NA, NA), lower=lower, upper=upper, interval=interval, distribution="norm", na.rm=FALSE),
    reference
  )
  # A missing value that is not an interval is still dropped.
  expect_identical(
    mean_tobit(
      c(2, 5, NA, NA, NA), lower=c(lower, 0), upper=c(upper, 1), interval=c(interval, FALSE), distribution="norm"
    ),
    reference
  )
  # include_equal does not apply to an interval.
  expect_identical(
    mean_tobit(c(2, 5, 1, 7), lower=lower, upper=upper, interval=interval, distribution="norm", include_equal=FALSE),
    reference
  )
})

test_that("an interval with an infinite end is censored at its finite end", {
  x <- c(2, 3, 5, 6)
  expect_identical(
    mean_tobit(c(x, NA), lower=c(rep(-Inf, 4), -Inf), upper=c(rep(Inf, 4), 2.5), interval=c(rep(FALSE, 4), TRUE),
               distribution="norm"),
    mean_tobit(c(x, 1), lower=c(rep(-Inf, 4), 2.5), distribution="norm")
  )
  expect_identical(
    mean_tobit(c(x, NA), lower=c(rep(-Inf, 4), 5.5), upper=Inf, interval=c(rep(FALSE, 4), TRUE),
               distribution="norm"),
    mean_tobit(c(x, 7), upper=c(rep(Inf, 4), 5.5), distribution="norm")
  )
  # Every value open below is all censored below.
  expect_equal(
    attr(mean_tobit(c(NA, NA), lower=-Inf, upper=c(2, 3), interval=TRUE), "status"),
    "all_below_lower"
  )
})

test_that("intervals with a common value, and a single value, have no estimate to fit", {
  # Identical titers
  expect_equal(
    mean_tobit(rep(NA, 3), lower=8, upper=16, interval=TRUE),
    as_mean_tobit(NA_real_, NA_real_, "one value lies within every interval and censored range", "intervals_overlap")
  )
  # Intervals touching at 2, and an interval inside a range censored below 5
  expect_equal(
    attr(mean_tobit(c(NA, NA), lower=c(1, 2), upper=c(2, 3), interval=TRUE), "status"),
    "intervals_overlap"
  )
  expect_equal(
    attr(mean_tobit(c(NA, 0), lower=c(1, 5), upper=c(3, Inf), interval=c(TRUE, FALSE)), "status"),
    "intervals_overlap"
  )
  # Apart, they are fitted.
  expect_equal(
    attr(mean_tobit(c(NA, NA), lower=c(1, 2.5), upper=c(2, 3), interval=TRUE, distribution="norm"), "status"),
    "converged"
  )
  # Only ranges open at one end, censored below and above, are none_between,
  # as without intervals.
  expect_equal(
    attr(mean_tobit(c(NA, NA), lower=c(-Inf, 5), upper=c(2, Inf), interval=TRUE), "status"),
    "none_between"
  )
  # Quantified values all 5, with an interval and a censored range including
  # 5, are 5; an interval that excludes 5 is fitted.
  expect_equal(
    mean_tobit(c(5, 5, NA, 0), lower=c(-Inf, -Inf, 4, 6), upper=c(Inf, Inf, 6, Inf), interval=c(FALSE, FALSE, TRUE, FALSE)),
    as_mean_tobit(5, NA_real_, "single unique value", "single_value")
  )
  expect_equal(
    attr(
      mean_tobit(c(5, 5, NA), lower=c(-Inf, -Inf, 6), upper=c(Inf, Inf, 7), interval=c(FALSE, FALSE, TRUE),
                 distribution="norm"),
      "status"
    ),
    "converged"
  )
})

test_that("a single value is the mean when every censored range includes it, whatever the censored values", {
  # The value censored below 6 is recorded as 3, but its range includes 5.
  expect_equal(
    mean_tobit(c(5, 5, 3), lower=c(-Inf, -Inf, 6), distribution="norm"),
    as_mean_tobit(5, NA_real_, "single unique value", "single_value")
  )
  # Censored below 4, which excludes 5, it is fitted.
  expect_equal(
    attr(mean_tobit(c(5, 5, 3), lower=c(-Inf, -Inf, 4), distribution="norm"), "status"),
    "converged"
  )
  # Censored above 4, which includes 5
  expect_equal(
    mean_tobit(c(5, 5, 9), upper=c(Inf, Inf, 4), distribution="norm"),
    as_mean_tobit(5, NA_real_, "single unique value", "single_value")
  )
})

test_that("mean_tobit reports failed convergence", {
  result <- mean_tobit(1:10, lower=5, distribution="norm", control=list(maxit=1))
  expect_s3_class(result, "mean_tobit")
  expect_true(is.na(as.numeric(result)))
  expect_true(is.na(attr(result, "sd", exact=TRUE)))
  expect_match(
    attr(result, "message", exact=TRUE),
    "^Failed convergence\\.  message from stats::optim\\(\\): "
  )
})

test_that("mean_tobit is stable for data with a small spread and a large offset", {
  # Without standardization, the optimizer stepped to non-finite likelihoods
  # here and stats::optim() raised an error.
  expect_tobit(
    mean_tobit(
      c(4.997, 5.005, 5.014, 5.006, 5.005, 5.012, 5.011, 5.001),
      lower=5.011718, distribution="norm"
    ),
    mu=5.010303394339, sd=0.002111172294, message=msg_converged,
    tolerance=1e-4
  )
  # Shifting and scaling the data shifts and scales the estimate
  base <- mean_tobit(1:10, lower=5, upper=8, distribution="norm")
  shifted <- mean_tobit(1e5 + (1:10)/1e3, lower=1e5 + 5/1e3, upper=1e5 + 8/1e3, distribution="norm")
  expect_equal(as.numeric(shifted), 1e5 + as.numeric(base)/1e3, tolerance=1e-10)
  expect_equal(attr(shifted, "sd", exact=TRUE), attr(base, "sd", exact=TRUE)/1e3, tolerance=1e-4)
})

test_that("mean_tobit requires finite x unless censored at a finite limit", {
  msg <- "'x' must be finite unless it is censored at a finite limit"
  expect_error(mean_tobit(c(1, Inf, 3), lower=0), regexp=msg)
  expect_error(mean_tobit(c(-Inf, 2, 3), lower=-Inf, upper=2.5), regexp=msg)
  expect_error(mean_tobit(c(1, 2, Inf), lower=1.5, upper=Inf), regexp=msg)
  # -Inf censored at a finite lower limit is an ordinary censored value
  expect_equal(
    mean_tobit(c(-Inf, 2, 3, 4), lower=1, distribution="norm"),
    mean_tobit(c(0, 2, 3, 4), lower=1, distribution="norm")
  )
})

test_that("mean_tobit input checks", {
  expect_error(mean_tobit(as_mean_tobit(1, 1)), regexp="'x' may not have class 'mean_tobit'")
  expect_error(mean_tobit(1:3, lower="A"), regexp="lower must be a numeric")
  expect_error(mean_tobit(1:3, lower=NA_real_), regexp="lower may not have missing values")
  expect_error(mean_tobit(1:3, lower=1:2), regexp="lower must be a scalar or the same length as x")
  expect_error(mean_tobit(1:3, upper="A"), regexp="upper must be a numeric")
  expect_error(mean_tobit(1:3, upper=NA_real_), regexp="upper may not have missing values")
  expect_error(mean_tobit(1:3, upper=1:2), regexp="upper must be a scalar or the same length as x")
  expect_error(mean_tobit(1:3, lower=2, upper=2), regexp="each lower must be less than upper")
})

test_that("sd_tobit", {
  expect_equal(
    sd_tobit(1:10, lower=5, distribution="norm"),
    as_sd_tobit(mean_tobit(1:10, lower=5, distribution="norm"))
  )
  expect_equal(
    as.numeric(sd_tobit(1:10, lower=5, distribution="norm")),
    3.188993582,
    tolerance=tol_mle
  )
})

test_that("geomean_tobit matches survreg on the log scale", {
  result <- geomean_tobit(c(2, 2, 3, 5, 6, 8), lower=2, distribution="norm")
  expect_s3_class(result, "geomean_tobit")
  expect_tobit(result, mu=3.2357458781, sd=0.7585050401, message=msg_converged)
  # Equivalent to exponentiating the censored mean of the log values
  log_result <- mean_tobit(log(c(2, 2, 3, 5, 6, 8)), lower=log(2), distribution="norm")
  expect_equal(as.numeric(result), exp(as.numeric(log_result)))
  # No censoring gives the ordinary geometric mean
  expect_equal(
    as.numeric(geomean_tobit(c(1, 10, 100))),
    10
  )
})

test_that("mean_tobit converges where a finite-difference gradient stopped in the line search", {
  # With optim()'s finite-difference gradient, L-BFGS-B stopped with
  # ABNORMAL_TERMINATION_IN_LNSRCH on this normal fit (and on the geomean_tobit()
  # example above when R is built without long doubles).
  x <- c(6.7, 2.1, 1.4, 1.7, 0.6)
  expect_tobit(
    mean_tobit(x, lower=1.4, distribution="norm"),
    mu=1.7648702827, sd=2.9648674630, message=msg_converged
  )
  expect_tobit(
    mean_tobit(x, lower=1.4, distribution="t"),
    mu=1.6141966098, sd=3.1309731662, message=msg_converged
  )
})

test_that("geomean_tobit with intervals matches survreg on the log scale", {
  # Quantified 3 and 5, intervals from 1 to 2 and from 2 to 4, and one from 0
  # to 1, which on the log scale is censored below 0.
  result <-
    geomean_tobit(
      c(3, 5, NA, NA, NA), lower=c(0, 0, 1, 2, 0), upper=c(Inf, Inf, 2, 4, 1),
      interval=c(FALSE, FALSE, TRUE, TRUE, TRUE), distribution="norm"
    )
  expect_s3_class(result, "geomean_tobit")
  expect_tobit(result, mu=exp(0.7484385835), sd=0.7035874667, message=msg_converged)
})

test_that("geomean_tobit with zeros below a positive lower limit", {
  expect_equal(
    geomean_tobit(c(0, 0.5, 1, 3, 4, 9), lower=0.8, distribution="norm"),
    geomean_tobit(c(0.1, 0.5, 1, 3, 4, 9), lower=0.8, distribution="norm")
  )
})

test_that("geomean_tobit NA results keep the geomean_tobit class", {
  expect_equal(
    geomean_tobit(c(NA, NA)),
    as_geomean_tobit(NA_real_, NA_real_, "All values were NA", "all_na")
  )
  expect_equal(
    geomean_tobit(c(1, 2), upper=1),
    as_geomean_tobit(NA_real_, NA_real_, "all values above upper", "all_above_upper")
  )
})

test_that("geomean_tobit checks for values at or below zero", {
  expect_error(
    geomean_tobit(c(0, 1, 2)),
    regexp="'x' and 'lower' cannot both be <= 0 at the same time"
  )
  expect_warning(
    result <- geomean_tobit(c(-1, 1, 2, 3), lower=0.5, distribution="norm"),
    regexp="some 'x' values were below zero, setting to zero"
  )
  expect_equal(result, geomean_tobit(c(0, 1, 2, 3), lower=0.5, distribution="norm"))
  expect_warning(
    result <- geomean_tobit(c(1, 2, 3), lower=c(-1, 1.5, 1.5), distribution="norm"),
    regexp="some 'lower' values were below zero, setting to zero"
  )
  expect_equal(result, geomean_tobit(c(1, 2, 3), lower=c(0, 1.5, 1.5), distribution="norm"))
  # A non-positive upper limit implies a negative lower limit, which also warns
  expect_error(
    suppressWarnings(geomean_tobit(c(1, 2, 3), lower=-2, upper=0)),
    regexp="some 'upper' values were at or below zero"
  )
})
