# Judging values against the rest of their unit.  The p-values are held to
# independent computations first, then the flags to planted outliers.

skip_if_not_installed("mvtnorm")

tol_fit <- 1e-4

# The p-value of one value ####

test_that("a value's p-value given only quantified values is the normal tail", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6), 0.5)
  mu <- c(1, 2, 1.5)
  y <- c(1.2, 0.9, 1.9)
  got <- outlier_tobit_one_test(unit_of(y, c(FALSE, FALSE, FALSE)), 2, mu, sigma)
  others <- c(1, 3)
  m <- mu[2] + sigma[2, others] %*% solve(sigma[others, others]) %*% (y[others] - mu[others])
  v <- sigma[2, 2] - sigma[2, others] %*% solve(sigma[others, others]) %*% sigma[others, 2]
  expect_equal(got$expected, drop(m))
  expect_equal(got$p, 2*stats::pnorm(-abs(y[2] - drop(m))/sqrt(drop(v))))
})

test_that("a censored value's p-value is its probability of being below its limit", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6), 0.5)
  mu <- c(1, 2, 1.5)
  y <- c(1.2, 0.3, 1.9)
  got <- outlier_tobit_one_test(unit_of(y, c(FALSE, TRUE, FALSE)), 2, mu, sigma)
  others <- c(1, 3)
  m <- mu[2] + sigma[2, others] %*% solve(sigma[others, others]) %*% (y[others] - mu[others])
  v <- sigma[2, 2] - sigma[2, others] %*% solve(sigma[others, others]) %*% sigma[others, 2]
  expect_equal(got$p, stats::pnorm(y[2], drop(m), sqrt(drop(v))))
})

test_that("a value censored at an upper limit has its probability of being above it", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6), 0.5)
  mu <- c(1, 2, 1.5)
  y <- c(1.2, 2.6, 1.9)
  got <- outlier_tobit_one_test(unit_of(y, c(FALSE, TRUE, FALSE), above=c(FALSE, TRUE, FALSE)), 2, mu, sigma)
  others <- c(1, 3)
  m <- mu[2] + sigma[2, others] %*% solve(sigma[others, others]) %*% (y[others] - mu[others])
  v <- sigma[2, 2] - sigma[2, others] %*% solve(sigma[others, others]) %*% sigma[others, 2]
  expect_equal(got$p, stats::pnorm(y[2], drop(m), sqrt(drop(v)), lower.tail=FALSE))
})

test_that("given neighbors censored at each limit, the p-value is a ratio of multivariate probabilities", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6), 0.6)
  mu <- c(1, 2, 1.5)
  # Value 2 is quantified at 1.2; value 1 is censored below 0.4 and value 3
  # above 2.4.
  y <- c(0.4, 1.2, 2.4)
  got <- outlier_tobit_one_test(
    unit_of(y, c(TRUE, FALSE, TRUE), above=c(FALSE, FALSE, TRUE)), 2, mu, sigma
  )
  # Miwa's algorithm is deterministic, and with this many steps accurate to
  # about 1e-10 here.
  miwa <- mvtnorm::Miwa(steps=4096)
  joint_lower <- mvtnorm::pmvnorm(
    lower=c(-Inf, -Inf, 2.4), upper=c(0.4, 1.2, Inf), mean=mu, sigma=sigma, algorithm=miwa
  )
  joint_upper <- mvtnorm::pmvnorm(
    lower=c(-Inf, 1.2, 2.4), upper=c(0.4, Inf, Inf), mean=mu, sigma=sigma, algorithm=miwa
  )
  rest <- mvtnorm::pmvnorm(lower=c(-Inf, 2.4), upper=c(0.4, Inf), mean=mu[-2], sigma=sigma[-2, -2])
  expect_equal(got$p, as.numeric(2*min(joint_lower, joint_upper)/rest), tolerance=1e-6)
  # Value 3, censored above 2.4, given value 1 censored below 0.4
  got <- outlier_tobit_one_test(
    unit_of(y, c(TRUE, FALSE, TRUE), above=c(FALSE, FALSE, TRUE)), 3, mu, sigma
  )
  s <- sigma[-2, -2] - outer(sigma[-2, 2], sigma[-2, 2])/sigma[2, 2]
  m <- mu[c(1, 3)] + sigma[c(1, 3), 2]/sigma[2, 2]*(y[2] - mu[2])
  both <- mvtnorm::pmvnorm(lower=c(-Inf, 2.4), upper=c(0.4, Inf), mean=m, sigma=s)
  first <- stats::pnorm(0.4, m[1], sqrt(s[1, 1]))
  expect_equal(got$p, as.numeric(both/first), tolerance=1e-6)
})

test_that("given a censored neighbor, the p-value is a ratio of multivariate probabilities", {
  sigma <- ar1h_sigma(c(0.5, 0.4), 0.6)
  mu <- c(1, 2)
  # Value 2 is quantified at 1.2; value 1 is censored below 0.4.
  y <- c(0.4, 1.2)
  got <- outlier_tobit_one_test(unit_of(y, c(TRUE, FALSE)), 2, mu, sigma)
  joint_lower <- mvtnorm::pmvnorm(upper=c(0.4, 1.2), mean=mu, sigma=sigma)
  joint_upper <- mvtnorm::pmvnorm(lower=c(-Inf, 1.2), upper=c(0.4, Inf), mean=mu, sigma=sigma)
  below <- stats::pnorm(0.4, 1, 0.5)
  expect_equal(got$p, as.numeric(2*min(joint_lower, joint_upper)/below), tolerance=1e-6)
})

test_that("a value already flagged is left out of the values its neighbors are judged against", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6), 0.5)
  mu <- c(1, 2, 1.5)
  y <- c(1.2, 0.9, 1.9)
  u <- unit_of(y, c(FALSE, FALSE, FALSE))
  got <- outlier_tobit_one_test(u, 2, mu, sigma, excluded=c(TRUE, FALSE, FALSE))
  m <- mu[2] + sigma[2, 3]/sigma[3, 3]*(y[3] - mu[3])
  v <- sigma[2, 2] - sigma[2, 3]^2/sigma[3, 3]
  expect_equal(got$expected, m)
  expect_equal(got$p, 2*stats::pnorm(-abs(y[2] - m)/sqrt(v)))
})

# The adjustment ####

test_that("adjusted p-values follow the order the values were tested", {
  p <- c(0.001, 0.2, 0.004, 0.5)
  expect_equal(outlier_tobit_adjusted(p, c(1L, 3L), "holm"), c(0.004, 0.4, 0.012, 0.5))
  expect_equal(outlier_tobit_adjusted(p, c(1L, 3L), "holm"), stats::p.adjust(p, "holm"))
  # A value flagged later with a smaller p-value keeps the running maximum.
  expect_equal(outlier_tobit_adjusted(c(0.01, 0.001), c(1L, 2L), "holm"), c(0.02, 0.02))
  expect_equal(outlier_tobit_adjusted(p, integer(0), "bonferroni"), c(0.004, 0.8, 0.016, 1))
  expect_equal(outlier_tobit_adjusted(p, integer(0), "none"), p)
})

test_that("p-values are adjusted within each group, which is the family", {
  skip_on_cran()
  a <- sim_data(n=15, seed=1)
  b <- sim_data(n=15, seed=2)
  d <- rbind(a, b)
  d$arm <- rep(c("A", "B"), each=nrow(a))
  fit <- fit_sim(d, covariance="csh", group=d$arm)
  out <- outlier_tobit(fit, adjust="bonferroni")
  expect_equal(out$group, d$arm)
  for (arm in c("A", "B")) {
    here <- out$group == arm
    expect_equal(out$p_adjusted[here], pmin(1, out$p_value[here]*sum(here)))
  }
  none <- outlier_tobit(fit, adjust="none", alpha=0.2)
  expect_equal(none$p_adjusted, none$p_value)
  expect_equal(none$flagged, none$p_value < 0.2)
  # Holm's adjusted values are p.adjust()'s when nothing is flagged.
  holm <- outlier_tobit(fit)
  expect_false(any(holm$flagged))
  for (arm in c("A", "B")) {
    here <- holm$group == arm
    expect_equal(holm$p_adjusted[here], stats::p.adjust(holm$p_value[here], "holm"))
  }
})

test_that("with no adjustment and alpha of one, every value is flagged in turn", {
  out <- outlier_tobit(fit_sim(sim_data(n=10), covariance="cs"), adjust="none", alpha=1)
  expect_true(all(out$flagged))
})

# Planted outliers ####

test_that("clean data at the default level raises no flag", {
  skip_on_cran()
  d <- sim_data(n=40)
  out <- outlier_tobit(fit_sim(d, covariance="ar1h"))
  expect_equal(nrow(out), nrow(d))
  expect_true(all(out$assessed))
  expect_false(any(out$flagged))
  expect_equal(out$x, d$x)
  expect_equal(out$censored, d$x == 0)
})

test_that("a planted low value and a planted censored value are flagged, and nothing else", {
  skip_on_cran()
  d <- sim_data(n=40)
  low <- which(d$unit == "U010" & d$time == 4)
  d$x[low] <- signif(d$x[low]/20, 4)
  censored <- which(d$unit == "U020" & d$time == 2)
  d$x[censored] <- 0
  fit <- fit_sim(d, covariance="ar1h")
  out <- outlier_tobit(fit)
  expect_equal(which(out$flagged), sort(c(censored, low)))
  expect_true(all(out$p_adjusted[c(low, censored)] < 0.05))
  # The model expected what the unit's other values implied, not what was
  # planted: the conditional median is near the unplanted concentration.
  expect_gt(out$reference[low], 20*d$x[low]/3)
  expect_gt(out$reference[censored], 2)
  expect_equal(out$above_upper, rep(FALSE, nrow(d)))
  # The planted value's neighbors are judged without it once it is flagged,
  # so it does not make them look high.
  neighbors <- out$unit == "U010" & out$time %in% c(2, 8)
  expect_true(all(out$p_adjusted[neighbors] > 0.05))
})

test_that("the reference is on the scale of x", {
  d <- two_times
  plain <- outlier_tobit(mmrm_tobit(log(d$x), unit=d$unit, time=d$time, covariance="cs"))
  logged <- outlier_tobit(mmrm_tobit(d$x, unit=d$unit, time=d$time, log_x=TRUE, covariance="cs"))
  expect_equal(logged$reference, exp(plain$reference), tolerance=tol_fit)
  expect_equal(logged$p_value, plain$p_value, tolerance=tol_fit)
})

test_that("values that were not assessed have no p-value", {
  skip_on_cran()
  d <- sim_data(n=20, lower=1)
  d$x[5] <- NA
  fit <- fit_sim(d, covariance="ar1h")
  out <- outlier_tobit(fit)
  expect_equal(out$assessed, fit$values$modeled)
  expect_false(out$assessed[5])
  expect_true(all(is.na(out[!out$assessed, c("reference", "p_value", "p_adjusted", "flagged")])))
  expect_false(anyNA(out[out$assessed, c("reference", "p_value", "p_adjusted", "flagged")]))
})

# Refusals ####

test_that("each invalid input is refused with its class", {
  fit <- fit_sim(sim_data(n=10), covariance="cs")
  expect_error(outlier_tobit(list()), class="tobit_mean_error_not_mmrm_tobit")
  for (bad in list(-0.1, 1.1, NA, "0.05", c(0.05, 0.1))) {
    expect_error(outlier_tobit(fit, alpha=bad), class="tobit_mean_error_alpha_invalid")
  }
  expect_error(outlier_tobit(fit, adjust="sidak"), regexp="should be one of")
  expect_error(
    testthat::with_mocked_bindings(outlier_tobit(fit), mmrm_tobit_has_mvtnorm=function() FALSE),
    class="tobit_mean_error_mvtnorm_missing"
  )
})
