# The censored mixed model.  The probability and likelihood code is held to
# independent computations first, then the fitted model to estimates that can
# be computed by hand, then to the parameters that generated simulated data.

skip_if_not_installed("mvtnorm")

# Optimizer outputs are held to the optimizer's convergence; values that are
# not optimizer outputs are held exactly or to floating point.
tol_fit <- 1e-4
# The default relative tolerance of stats::optim(), 1e-8 on the objective,
# leaves the parameters about 1e-4 from the optimum; the comparisons with
# estimates computed by hand converge further so that 1e-4 holds.
tight <- list(reltol=1e-12)

# The probability of lying below the limits ####

test_that("the probability below a limit agrees with an independent computation", {
  sigma <- ar1h_sigma(c(0.5, 0.8, 1, 0.6, 0.7), 0.6)
  mean <- c(0.2, -0.1, 0.4, 0, 0.3)
  upper <- c(0.5, 0.2, 1, -0.3, 0.6)
  expect_equal(
    mmrm_tobit_log_prob_below(upper[1], mean[1], sigma[1, 1, drop=FALSE], precise=FALSE),
    stats::pnorm(upper[1], mean[1], 0.5, log.p=TRUE)
  )
  for (k in c(2, 3, 5)) {
    i <- seq_len(k)
    reference <- with_seed_tobit(1, mvtnorm::pmvnorm(
      upper=upper[i], mean=mean[i], sigma=sigma[i, i],
      algorithm=mvtnorm::GenzBretz(maxpts=2e5, abseps=1e-6, releps=0)
    ))
    for (precise in c(FALSE, TRUE)) {
      got <- exp(mmrm_tobit_log_prob_below(upper[i], mean[i], sigma[i, i], precise=precise))
      expect_equal(got, as.numeric(reference), tolerance=1e-3, label=sprintf("k = %d, precise = %s", k, precise))
    }
  }
})

test_that("the probability is the same at every evaluation, whatever the random seed", {
  sigma <- ar1h_sigma(rep(1, 6), 0.5)
  a <- mmrm_tobit_log_prob_below(rep(0.2, 6), rep(0, 6), sigma, precise=FALSE)
  b <- with_seed_tobit(99, mmrm_tobit_log_prob_below(rep(0.2, 6), rep(0, 6), sigma, precise=FALSE))
  expect_identical(a, b)
})

test_that("a probability too small to represent is floored rather than infinite", {
  expect_equal(mmrm_tobit_log_prob_below(c(-60, -60), c(0, 0), diag(2), precise=FALSE), log(.Machine$double.xmin))
})

test_that("the lattice is deterministic and inside the unit cube", {
  w <- mmrm_tobit_lattice(3, 10)
  expect_equal(dim(w), c(3L, 10L))
  expect_true(all(w > 0 & w < 1))
  expect_equal(w[, 1], sqrt(c(2, 3, 5)) %% 1)
  expect_equal(mmrm_tobit_primes(10), c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L, 23L, 29L))
})

# The likelihood ####

test_that("a unit with every value quantified contributes its normal density", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6), 0.5)
  mu <- c(1, 2, 1.5)
  y <- c(1.2, 1.7, 1.9)
  expect_equal(
    mmrm_tobit_unit_ll(unit_of(y, c(FALSE, FALSE, FALSE)), mu, sigma),
    mvtnorm::dmvnorm(y, mu, sigma, log=TRUE)
  )
})

test_that("units with every value quantified are summed in blocks to the same likelihood", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6), 0.5)
  mu <- c(1, 2, 1.5)
  units <- list(
    unit_of(c(1.2, 1.7, 1.9), c(FALSE, FALSE, FALSE)),
    unit_of(c(0.2, 1.7, 1.9), c(TRUE, FALSE, FALSE)),
    unit_of(c(0.8, 2.2, 1.1), c(FALSE, FALSE, FALSE)),
    unit_of(c(0.8, 2.2), c(FALSE, FALSE))
  )
  blocks <- mmrm_tobit_blocks(units)
  expect_length(blocks$quantified, 2)
  expect_equal(blocks$quantified[[1]]$y, cbind(c(1.2, 1.7, 1.9), c(0.8, 2.2, 1.1)))
  expect_equal(blocks$quantified[[2]]$q, 1:2)
  expect_identical(blocks$censored, units[2])
  theta <- c(mu, log(c(0.5, 0.4, 0.6)), atanh(0.5))
  expect_equal(
    mmrm_tobit_nll(theta, blocks, 3, "ar1h"),
    -sum(vapply(X=units, FUN=mmrm_tobit_unit_ll, FUN.VALUE=numeric(1), mu=mu, sigma=sigma))
  )
})

test_that("censored values contribute their conditional probability given the rest", {
  sigma <- ar1h_sigma(c(0.5, 0.4, 0.6, 0.5), 0.5)
  mu <- c(1, 2, 1.5, 0.5)
  y <- c(1.2, 1.7, 0.2, 0.1)
  cens <- c(FALSE, FALSE, TRUE, TRUE)
  q <- 1:2
  cc <- 3:4
  s_qq_inv <- solve(sigma[q, q])
  mean <- mu[cc] + sigma[cc, q] %*% s_qq_inv %*% (y[q] - mu[q])
  cov <- sigma[cc, cc] - sigma[cc, q] %*% s_qq_inv %*% sigma[q, cc]
  expected <- mvtnorm::dmvnorm(y[q], mu[q], sigma[q, q], log=TRUE) +
    log(as.numeric(with_seed_tobit(1, mvtnorm::pmvnorm(
      upper=y[cc], mean=drop(mean), sigma=cov,
      algorithm=mvtnorm::GenzBretz(maxpts=1e6, abseps=1e-8)
    ))))
  expect_equal(mmrm_tobit_unit_ll(unit_of(y, cens), mu, sigma), expected, tolerance=1e-6)
  # With nothing quantified it is the marginal probability.
  expect_equal(
    mmrm_tobit_unit_ll(unit_of(c(0.2, 0.1), c(TRUE, TRUE)), mu[1:2], sigma[1:2, 1:2]),
    log(as.numeric(mvtnorm::pmvnorm(upper=c(0.2, 0.1), mean=mu[1:2], sigma=sigma[1:2, 1:2]))),
    tolerance=1e-6
  )
})

test_that("each covariance structure builds the matrix it names", {
  expect_equal(mmrm_tobit_sigma(c(log(2), atanh(0.5)), 3, "ar1"), 4*0.5^abs(outer(1:3, 1:3, "-")))
  expect_equal(
    mmrm_tobit_sigma(c(log(c(1, 2, 3)), atanh(0.5)), 3, "ar1h"),
    outer(1:3, 1:3)*0.5^abs(outer(1:3, 1:3, "-"))
  )
  expect_equal(mmrm_tobit_sigma(c(log(2), stats::qlogis(0.3)), 3, "cs"), 4*(0.3 + 0.7*diag(3)))
  expect_equal(
    mmrm_tobit_sigma(c(log(c(1, 2, 3)), stats::qlogis(0.3)), 3, "csh"),
    outer(1:3, 1:3)*(0.3 + 0.7*diag(3))
  )
  l <- matrix(c(2, 0.5, -0.3, 0, 1.5, 0.2, 0, 0, 1), 3)
  theta <- l[lower.tri(l, diag=TRUE)]
  theta[c(1, 4, 6)] <- log(theta[c(1, 4, 6)])
  expect_equal(mmrm_tobit_sigma(theta, 3, "unstructured"), tcrossprod(l))
})

test_that("a singular or non-finite covariance is refused before any unit is scored", {
  expect_false(mmrm_tobit_well_conditioned(matrix(1, 2, 2)))
  expect_false(mmrm_tobit_well_conditioned(matrix(c(1, NA, NA, 1), 2)))
  expect_false(mmrm_tobit_well_conditioned(matrix(c(1, 2, 2, 1), 2)))
  expect_true(mmrm_tobit_well_conditioned(diag(2)))
  expect_equal(mmrm_tobit_nll(c(0, 0, 0, 20), mmrm_tobit_blocks(list()), 2, "ar1"), Inf)
})

# Estimates that can be computed by hand ####

two_times_y <- matrix(two_times$x, ncol=2)
two_times_s <- crossprod(sweep(two_times_y, 2, colMeans(two_times_y)))/6

test_that("without censoring, every structure that can hold the sample covariance gives it", {
  # The sample correlation is positive, so with two times the unstructured,
  # ar1h, and csh structures all contain the sample covariance.
  expect_gt(two_times_s[1, 2], 0)
  for (cv in c("unstructured", "ar1h", "csh")) {
    fit <- mmrm_tobit(two_times$x, unit=two_times$unit, time=two_times$time, covariance=cv, control=tight)
    expect_equal(fit$fits$status, "converged", info=cv)
    expect_equal(unname(fit$mean[[1]]), colMeans(two_times_y), tolerance=tol_fit, info=cv)
    expect_equal(unname(fit$sigma[[1]]), unname(two_times_s), tolerance=tol_fit, info=cv)
    expect_equal(names(fit$mean[[1]]), c("1", "2"))
    expect_equal(dimnames(fit$sigma[[1]]), list(c("1", "2"), c("1", "2")))
    expect_equal(
      fit$fits$loglik,
      sum(mvtnorm::dmvnorm(two_times_y, colMeans(two_times_y), two_times_s, log=TRUE)),
      tolerance=tol_fit, info=cv
    )
  }
})

test_that("without censoring, a single variance is the mean of the two and the correlation matches", {
  # With equal variances the model is an exponential family whose estimates
  # match the moments: sigma^2 = (S11 + S22)/2 and rho = S12/sigma^2.
  v <- (two_times_s[1, 1] + two_times_s[2, 2])/2
  expected <- matrix(c(v, two_times_s[1, 2], two_times_s[1, 2], v), 2)
  for (cv in c("ar1", "cs")) {
    fit <- mmrm_tobit(two_times$x, unit=two_times$unit, time=two_times$time, covariance=cv, control=tight)
    expect_equal(unname(fit$mean[[1]]), colMeans(two_times_y), tolerance=tol_fit, info=cv)
    expect_equal(unname(fit$sigma[[1]]), expected, tolerance=tol_fit, info=cv)
    expect_equal(fit$fits$n_parameter, 4L, info=cv)
  }
})

test_that("with one censored value, the log-likelihood is the one computed directly", {
  d <- two_times
  # Unit U3 at time 1 (x = 0.4) is censored at 0.5.
  fit <- mmrm_tobit(d$x, unit=d$unit, time=d$time, lower=0.5, covariance="unstructured")
  expect_equal(fit$fits$status, "converged")
  expect_equal(fit$fits$n_censored, 1L)
  expect_equal(fit$values$censored, d$x <= 0.5)
  expect_equal(fit$values$y, ifelse(d$x <= 0.5, 0.5, d$x))
  mu <- unname(fit$mean[[1]])
  sigma <- unname(fit$sigma[[1]])
  y <- two_times_y
  complete <- c(1, 2, 4, 5, 6)
  cond_mean <- mu[1] + sigma[1, 2]/sigma[2, 2]*(y[3, 2] - mu[2])
  cond_sd <- sqrt(sigma[1, 1] - sigma[1, 2]^2/sigma[2, 2])
  direct <- sum(mvtnorm::dmvnorm(y[complete, ], mu, sigma, log=TRUE)) +
    stats::dnorm(y[3, 2], mu[2], sqrt(sigma[2, 2]), log=TRUE) +
    stats::pnorm(0.5, cond_mean, cond_sd, log.p=TRUE)
  # The same function at the same parameters: floating point, not the optimizer.
  expect_equal(fit$fits$loglik, direct, tolerance=1e-10)
  # The censored value pulls the mean at time 1 below that of the five
  # quantified values.
  expect_lt(mu[1], mean(y[complete, 1]))
})

test_that("with log_x, the logarithms of the values and limits are modeled", {
  d <- two_times
  plain <- mmrm_tobit(log(d$x), unit=d$unit, time=d$time, lower=log(0.5), covariance="cs")
  logged <- mmrm_tobit(d$x, unit=d$unit, time=d$time, lower=0.5, log_x=TRUE, covariance="cs")
  expect_equal(logged$mean, plain$mean, tolerance=tol_fit)
  expect_equal(logged$sigma, plain$sigma, tolerance=tol_fit)
  expect_equal(logged$values$y, plain$values$y)
  expect_true(logged$log_x)
  expect_false(plain$log_x)
})

test_that("a richer structure never fits worse than one nested in it", {
  d <- sim_data(n=30)
  d <- d[d$time %in% c(1, 2, 4, 8), ]
  fits <- lapply(X=mmrm_tobit_structures, FUN=function(cv) fit_sim(d, covariance=cv)$fits)
  loglik <- stats::setNames(vapply(X=fits, FUN="[[", FUN.VALUE=numeric(1), "loglik"), mmrm_tobit_structures)
  # The optimizer's own tolerance is the slack.
  expect_gte(loglik[["ar1h"]], loglik[["ar1"]] - 1e-3)
  expect_gte(loglik[["csh"]], loglik[["cs"]] - 1e-3)
  expect_gte(loglik[["unstructured"]], loglik[["ar1h"]] - 1e-3)
  expect_gte(loglik[["unstructured"]], loglik[["csh"]] - 1e-3)
  expect_equal(
    vapply(X=fits, FUN="[[", FUN.VALUE=integer(1), "n_parameter"),
    c(14L, 6L, 9L, 6L, 9L)
  )
})

# Recovering known parameters ####

test_that("the model recovers the parameters that generated censored data", {
  skip_on_cran()
  d <- sim_data(n=200)
  expect_gt(mean(d$x == 0), 0.04)
  fit <- fit_sim(d, covariance="ar1h")
  expect_equal(fit$fits$status, "converged")
  expect_equal(fit$fits$n_time, 6L)
  mu <- fit$mean[[1]]
  sigma <- fit$sigma[[1]]
  expect_equal(names(mu), as.character(sim_times))
  # Against the truth, the tolerances are about three standard errors at 200
  # units; against the same sample before censoring, what censoring alone
  # costs.
  expect_lt(max(abs(mu - sim_mu)), 0.1)
  expect_lt(max(abs(sqrt(diag(sigma)) - sim_sd)), 0.1)
  expect_lt(abs(stats::cov2cor(sigma)[1, 2] - sim_rho), 0.07)
  complete <- attr(d, "log_x", exact=TRUE)
  expect_lt(max(abs(mu - colMeans(complete))), 0.04)
  expect_lt(max(abs(sqrt(diag(sigma)) - apply(complete, 2, stats::sd))), 0.05)
  # At the most censored time the censored mean is nearer the truth than the
  # mean of the quantified values alone, which is biased upwards.
  last <- d[d$time == 12 & d$x > 0, ]
  expect_lt(abs(mu[["12"]] - sim_mu[6]), abs(mean(log(last$x)) - sim_mu[6])/2)
})

# Which times are modeled ####

test_that("a time with too few quantified values is not modeled", {
  d <- sim_data(n=20, lower=1)
  d <- d[d$time %in% c(0.5, 1, 2, 12), ]
  fit <- fit_sim(d, covariance="cs")
  times <- fit$times
  expect_equal(times$time, c(0.5, 1, 2, 12))
  expect_equal(times$n_value, rep(20L, 4))
  expect_equal(times$n_quantified, as.integer(tapply(d$x > 0, d$time, sum)))
  expect_equal(times$modeled, times$n_quantified >= 10)
  expect_false(all(times$modeled))
  expect_true(all(is.na(times$mean[!times$modeled])))
  expect_equal(times$assessed, times$modeled)
  expect_equal(fit$fits$n_time, sum(times$modeled))
  expect_equal(fit$values$modeled, d$time %in% times$time[times$modeled])
  # Lowering the bar models it again.
  looser <- fit_sim(d, covariance="cs", min_fraction=0.1)
  expect_true(all(looser$times$modeled))
  # Raising the count needed leaves too few times.
  stricter <- fit_sim(d, covariance="cs", min_quantified=21)
  expect_equal(stricter$fits$status, "too_few_times")
})

# Reproducibility ####

test_that("a fit does not depend on the order of the values", {
  d <- sim_data(n=20, seed=11)
  d$x[d$unit == "U005" & d$time == 4] <- 20
  shuffled <- d[with_seed_tobit(5, sample(nrow(d))), ]
  a <- fit_sim(d, covariance="ar1h")
  b <- fit_sim(shuffled, covariance="ar1h")
  expect_identical(b$fits, a$fits)
  expect_identical(b$times, a$times)
  expect_identical(b$mean, a$mean)
  expect_identical(b$sigma, a$sigma)
  out_a <- outlier_tobit(a)
  out_b <- outlier_tobit(b)
  in_order <- function(o) {
    o <- o[order(o$unit, o$time, method="radix"), ]
    row.names(o) <- NULL
    o
  }
  expect_identical(in_order(out_b), in_order(out_a))
})

test_that("groups are fitted separately, in an order that does not depend on the locale", {
  a <- sim_data(n=15, seed=1)
  b <- sim_data(n=15, seed=2)
  d <- rbind(b, a)
  # "b" sorts before "a" in no locale; "B" before "a" in the C locale only.
  d$arm <- rep(c("a", "B"), each=nrow(a))
  d$period <- 1L
  fit <- fit_sim(d, covariance="cs", group=d[, c("arm", "period")])
  expect_equal(fit$fits$arm, c("B", "a"))
  expect_equal(fit$fits$period, c(1L, 1L))
  expect_equal(fit$group_names, c("arm", "period"))
  alone <- fit_sim(a, covariance="cs")
  expect_equal(fit$mean[[1]], alone$mean[[1]], tolerance=tol_fit)
  expect_equal(unique(fit$times$fit), 1:2)
  expect_equal(unique(fit$times$arm), c("B", "a"))
  # A vector names its column "group", and unnamed list elements are numbered.
  expect_named(fit_sim(d, covariance="cs", group=d$arm)$fits[1], "group")
  expect_equal(fit_sim(d, covariance="cs", group=list(d$arm, x=d$period))$group_names, c("group1", "x"))
})

# Outcomes that are not a converged fit ####

# Four times, twenty units: the data the degenerate fits are made from.
degenerate_base <- function() {
  mmrm_sim(20, c(1, 2, 4, 8), log(c(5, 8, 6, 3)), ar1h_sigma(c(0.3, 0.3, 0.3, 0.35), 0.6), lower=0.5, seed=2)
}

# The optimizer reaches the boundary on one platform and fails numerically on
# the way there on another; both are this outcome.
expect_not_assessed_on_boundary <- function(fit, pattern) {
  expect_true(fit$fits$status %in% c("boundary", "optim_error"))
  expect_match(fit$fits$boundary, paste0(pattern, "|^the optimizer failed numerically: "))
  expect_false(fit$fits$assessed)
  expect_equal(fit$times$assessed, rep(FALSE, 4))
  out <- outlier_tobit(fit)
  expect_false(any(out$assessed))
  expect_true(all(is.na(out$p_value)))
}

test_that("a fit with a time of no variance is not assessed, and says why", {
  d <- degenerate_base()
  d$x[d$time == 2] <- 8
  expect_warning(fit <- fit_sim(d, covariance="ar1h"), class="tobit_mean_warning_boundary")
  expect_not_assessed_on_boundary(fit, "^variance at time 2 given the others is")
  expect_equal(fit$times$modeled, rep(TRUE, 4))
})

test_that("a fit with times correlated at one is not assessed, and says why", {
  d <- degenerate_base()
  first <- log(d$x[d$time == 1])
  for (k in 2:4) {
    at <- d$time == c(1, 2, 4, 8)[k]
    d$x[at] <- round(exp(first + k*0.3), 4)
  }
  expect_warning(fit <- fit_sim(d, covariance="cs"), class="tobit_mean_warning_boundary")
  expect_not_assessed_on_boundary(fit, "correlation of times 1 and 2 is 1")
})

test_that("all values equal is on the boundary", {
  d <- degenerate_base()
  d$x <- 3
  expect_warning(fit <- fit_sim(d, covariance="cs"), class="tobit_mean_warning_boundary")
  expect_true(fit$fits$status %in% c("boundary", "optim_error"))
  expect_false(fit$fits$assessed)
})

test_that("the boundary is named: a time of no variance given the others, or a correlation of one", {
  expect_equal(mmrm_tobit_boundary(ar1h_sigma(c(1, 2, 3), 0.5), c("1", "2", "4")), NA_character_)
  # Time 2 is the mean of times 1 and 4, so its variance given them is zero.
  a <- rbind(c(1, 0), c(0.5, 0.5), c(0, 1))
  sigma <- a %*% diag(c(1, 2)) %*% t(a)
  expect_match(mmrm_tobit_boundary(sigma, c("1", "2", "4")), "^variance at time 1 given the others is")
  expect_match(mmrm_tobit_boundary(sigma, c("1", "2", "4")), "variance at time 2 given the others is")
  sigma <- matrix(c(1, 2, 2, 4), 2)
  expect_match(mmrm_tobit_boundary(sigma, c("1", "2")), "correlation of times 1 and 2 is 1$")
  sigma <- matrix(c(1, -2, -2, 4), 2)
  expect_match(mmrm_tobit_boundary(sigma, c("a", "b")), "correlation of times a and b is -1$")
})

test_that("a converged fit on the boundary keeps its estimates and is not assessed", {
  d <- degenerate_base()
  expect_warning(
    fit <- testthat::with_mocked_bindings(
      fit_sim(d, covariance="cs"),
      mmrm_tobit_boundary=function(sigma, times) "correlation of times 1 and 2 is 1"
    ),
    class="tobit_mean_warning_boundary"
  )
  expect_equal(fit$fits$status, "boundary")
  expect_equal(fit$fits$boundary, "correlation of times 1 and 2 is 1")
  expect_equal(fit$fits$convergence, 0L)
  expect_false(fit$fits$assessed)
  expect_false(anyNA(fit$mean[[1]]))
  expect_false(anyNA(fit$times$mean))
  expect_equal(fit$times$assessed, rep(FALSE, 4))
  expect_false(any(outlier_tobit(fit)$assessed))
})

test_that("a numerical failure of the optimizer is an outcome, and any other error is not", {
  failed <- mmrm_tobit_optim_failed("non-finite finite-difference value [6]")
  expect_equal(failed$failure, "the optimizer failed numerically: non-finite finite-difference value [6]")
  expect_equal(failed$message, "non-finite finite-difference value [6]")
  expect_null(failed$par)
  expect_equal(failed$convergence, NA_integer_)
  d <- degenerate_base()
  # An objective that is not finite at the start stops stats::optim() before
  # its first step.
  expect_warning(
    fit <- testthat::with_mocked_bindings(
      fit_sim(d, covariance="cs"),
      mmrm_tobit_nll=function(theta, blocks, n_time, covariance) Inf
    ),
    class="tobit_mean_warning_boundary"
  )
  expect_equal(fit$fits$status, "optim_error")
  expect_equal(fit$fits$boundary, "the optimizer failed numerically: initial value in 'vmmin' is not finite")
  expect_equal(fit$fits$loglik, NA_real_)
  expect_equal(fit$times$mean, rep(NA_real_, 4))
  expect_equal(unname(fit$mean[[1]]), rep(NA_real_, 4))
  # Any other error is not caught.
  expect_error(
    testthat::with_mocked_bindings(
      fit_sim(d, covariance="cs"),
      mmrm_tobit_nll=function(theta, blocks, n_time, covariance) stop("object 'q' not found")
    ),
    regexp="object 'q' not found"
  )
})

test_that("a fit that does not converge is not assessed, with a warning", {
  expect_warning(
    fit <- fit_sim(sim_data(n=20), covariance="ar1h", control=list(maxit=2)),
    class="tobit_mean_warning_not_converged"
  )
  expect_equal(fit$fits$status, "not_converged")
  expect_equal(fit$fits$convergence, 1L)
  expect_false(fit$fits$assessed)
  expect_equal(unname(fit$mean[[1]]), rep(NA_real_, 6))
  expect_true(is.finite(fit$fits$loglik))
  expect_false(any(outlier_tobit(fit)$assessed))
})

test_that("mmrm_tobit() reaches each status it gives, and each is the one its case gives", {
  d <- sim_data(n=10)
  cases <- list(
    converged=d,
    na_not_removed=within(d, x[3] <- NA),
    all_na=within(d, x <- NA_real_),
    all_below_lower=within(d, x <- 0),
    too_few_units=d[d$unit == "U001", ],
    too_few_times=d[d$time == 2, ]
  )
  for (code in names(cases)) {
    fit <- fit_sim(cases[[code]], covariance="cs", na.rm=code != "na_not_removed")
    expect_equal(fit$fits$status, code, info=code)
    expect_equal(fit$fits$assessed, code == "converged", info=code)
    if (code != "converged") {
      expect_null(fit$mean[[1]])
      expect_null(fit$sigma[[1]])
      expect_false(any(fit$values$modeled))
      expect_false(any(outlier_tobit(fit)$assessed))
    }
  }
  # Two units with values, but at the modeled times only one.
  two <- d[d$unit %in% c("U001", "U002"), ]
  two <- two[two$unit == "U001" | two$time == 12, ]
  # Nothing is quantified at time 12, so it is not modeled.
  two$x[two$time == 12] <- 0
  fit <- fit_sim(two, covariance="cs", min_quantified=1)
  expect_equal(fit$fits$status, "too_few_units")
  # The other codes are reached by the tests of the boundary and of
  # convergence above.
  expect_setequal(
    c(names(cases), "boundary", "optim_error", "not_converged"),
    setdiff(tobit_status_codes$status, c("no_values", "uncensored", "all_above_upper", "none_between", "single_value"))
  )
})

test_that("missing values are dropped with na.rm, and their unit is still fitted", {
  d <- sim_data(n=10)
  d$x[3] <- NA
  fit <- fit_sim(d, covariance="cs")
  expect_equal(fit$fits$status, "converged")
  expect_equal(fit$fits$n_value, 59L)
  expect_false(fit$values$modeled[3])
  expect_equal(fit$fits$n_unit, 10L)
  # A missing value does not count as a second value at its time.
  dup <- rbind(sim_data(n=10), within(sim_data(n=10)[1, ], x <- NA))
  expect_equal(fit_sim(dup, covariance="cs")$fits$n_value, 60L)
})

# Refusals ####

test_that("an unstructured covariance that cannot be identified is refused, naming the alternatives", {
  d <- sim_data(n=5)
  err <- expect_error(fit_sim(d), class="tobit_mean_error_unidentifiable")
  expect_match(conditionMessage(err), "ar1h", fixed=TRUE)
  expect_match(conditionMessage(err), "csh", fixed=TRUE)
  # More units than times, but two times observed together in fewer than three.
  d <- sim_data(n=10)
  d <- d[!(d$time == 0.5 & d$unit %in% sprintf("U%03d", 3:10)), ]
  expect_error(fit_sim(d, min_quantified=2, min_fraction=0), class="tobit_mean_error_unidentifiable")
  # The same data fits under a structure with fewer parameters.
  expect_no_error(fit_sim(sim_data(n=5), covariance="cs"))
})

test_that("each invalid input is refused with its class", {
  d <- sim_data(n=10)
  expect_error(fit_sim(d, covariance="toeplitz"), regexp="should be one of")
  expect_error(mmrm_tobit(as.character(d$x), d$unit, d$time), class="tobit_mean_error_x_not_numeric")
  expect_error(mmrm_tobit(numeric(0), character(0), numeric(0)), class="tobit_mean_error_no_values")
  expect_error(mmrm_tobit(d$x, d$unit[-1], d$time), class="tobit_mean_error_keys_invalid")
  expect_error(mmrm_tobit(d$x, d$unit, as.list(d$time)), class="tobit_mean_error_keys_invalid")
  expect_error(mmrm_tobit(d$x, d$unit, d$time, group=d$time[-1]), class="tobit_mean_error_keys_invalid")
  expect_error(mmrm_tobit(d$x, d$unit, d$time, group=sum), class="tobit_mean_error_keys_invalid")
  expect_error(mmrm_tobit(d$x, replace(d$unit, 2, NA), d$time), class="tobit_mean_error_unit_missing")
  expect_error(mmrm_tobit(d$x, d$unit, replace(d$time, 2, NA)), class="tobit_mean_error_time_missing")
  expect_error(
    mmrm_tobit(d$x, d$unit, d$time, group=replace(d$time, 2, NA)),
    class="tobit_mean_error_group_missing"
  )
  expect_error(mmrm_tobit(d$x, d$unit, d$time, lower="a"), class="tobit_mean_error_lower_not_numeric")
  # A missing limit is refused whether or not its value would be censored.
  expect_error(mmrm_tobit(d$x, d$unit, d$time, lower=replace(d$lower, 1, NA)), class="tobit_mean_error_lower_missing")
  expect_error(mmrm_tobit(d$x, d$unit, d$time, lower=c(1, 2)), class="tobit_mean_error_lower_length")
  expect_error(mmrm_tobit(replace(d$x, 2, Inf), d$unit, d$time), class="tobit_mean_error_x_not_finite")
  expect_error(mmrm_tobit(replace(d$x, 2, -Inf), d$unit, d$time), class="tobit_mean_error_x_not_finite")
  # With log_x, a quantified value or a censored value's limit at or below zero
  expect_error(fit_sim(within(d, lower <- 0)), class="tobit_mean_error_log_nonpositive")
  expect_error(
    mmrm_tobit(replace(d$x, 2, -1), d$unit, d$time, lower=-2, log_x=TRUE),
    class="tobit_mean_error_log_nonpositive"
  )
  expect_error(fit_sim(rbind(d, d[1, ])), class="tobit_mean_error_duplicate_time")
  for (flag in c("log_x", "include_equal", "na.rm")) {
    args <- list(d$x, d$unit, d$time)
    args[[flag]] <- NA
    expect_error(do.call(mmrm_tobit, args), class="tobit_mean_error_flag_invalid", info=flag)
    args[[flag]] <- c(TRUE, FALSE)
    expect_error(do.call(mmrm_tobit, args), class="tobit_mean_error_flag_invalid", info=flag)
  }
  for (bad in list(0, 1.5, NA, "3", c(3, 4))) {
    expect_error(fit_sim(d, min_quantified=bad), class="tobit_mean_error_min_quantified_invalid")
  }
  for (bad in list(-0.1, 1.1, NA, "0.5", c(0.1, 0.2))) {
    expect_error(fit_sim(d, min_fraction=bad), class="tobit_mean_error_min_fraction_invalid")
  }
  for (bad in list(1, list(1), list(maxit=10, 2))) {
    expect_error(fit_sim(d, control=bad), class="tobit_mean_error_control_invalid")
  }
})

test_that("include_equal says whether a value at its limit is censored", {
  d <- two_times
  expect_equal(mmrm_tobit(d$x, d$unit, d$time, lower=1.1, covariance="cs")$values$censored, d$x <= 1.1)
  expect_equal(
    mmrm_tobit(d$x, d$unit, d$time, lower=1.1, covariance="cs", include_equal=FALSE)$values$censored,
    d$x < 1.1
  )
})

test_that("without mvtnorm, the model is refused with the command to install it", {
  d <- sim_data(n=10)
  err <- expect_error(
    testthat::with_mocked_bindings(fit_sim(d, covariance="cs"), mmrm_tobit_has_mvtnorm=function() FALSE),
    class="tobit_mean_error_mvtnorm_missing"
  )
  expect_match(conditionMessage(err), "install.packages(\"mvtnorm\")", fixed=TRUE)
})
