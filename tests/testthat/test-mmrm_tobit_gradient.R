# The gradient of the censored mixed model's negative log-likelihood, held to
# central differences of the likelihood it differentiates.

skip_if_not_installed("mvtnorm")

central_difference <- function(f, x, h=1e-5) {
  vapply(
    seq_along(x),
    function(i) {
      step <- numeric(length(x))
      step[i] <- h
      (f(x + step) - f(x - step))/(2*h)
    },
    numeric(1)
  )
}

# The gradient in a symmetric matrix moves sigma[i, j] and sigma[j, i]
# together, so an off-diagonal element's difference is twice its gradient.
central_difference_sigma <- function(f, sigma, h=1e-5) {
  k <- nrow(sigma)
  out <- matrix(0, k, k)
  for (i in seq_len(k)) {
    for (j in seq_len(i)) {
      step <- matrix(0, k, k)
      step[i, j] <- step[j, i] <- h
      d <- (f(sigma + step) - f(sigma - step))/(2*h)
      out[i, j] <- out[j, i] <- if (i == j) d else d/2
    }
  }
  out
}

# Units with no censored value, and with 1, 2, 3, 4, and 6 censored values,
# with and without quantified values, censored at lower limits, upper limits,
# and both: every path of the gradient.
gradient_units <- list(
  unit_of(c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2), rep(FALSE, 6), k=1:6),
  unit_of(c(0.1, 0.4, -0.3), rep(FALSE, 3), k=c(1, 3, 6)),
  unit_of(c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2), c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE), k=1:6),
  unit_of(c(0.1, -0.5, 0.2), c(TRUE, TRUE, FALSE), k=c(1, 3, 4)),
  unit_of(c(0, -0.3, 0.4, 0.1, -0.6, 0.2), c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE), k=1:6),
  unit_of(c(-0.2, -0.3, 0.1, 0.1, -0.6, 0.2), c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE), k=1:6),
  unit_of(c(-0.2, -0.3, 0.1, 0.1, -0.6, -0.1), rep(TRUE, 6), k=1:6),
  unit_of(c(-0.1, 0.3), c(TRUE, TRUE), k=c(2, 5)),
  unit_of(-0.2, TRUE, k=4),
  # Censored at an upper limit, alone and beside values censored at a lower one
  unit_of(0.9, TRUE, above=TRUE, k=2),
  unit_of(c(0.7, -0.3), c(TRUE, TRUE), above=c(TRUE, FALSE), k=c(3, 6)),
  unit_of(c(0.2, 0.8, -0.5, 0.1), c(FALSE, TRUE, TRUE, TRUE), above=c(FALSE, TRUE, FALSE, TRUE), k=c(1, 2, 4, 5)),
  unit_of(
    c(-0.2, 0.9, 0.1, 0.8, -0.6, 0.2), c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE),
    above=c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE), k=1:6
  ),
  unit_of(c(0.1, 0.8, 0.9, -0.4, -0.5, 0.95), rep(TRUE, 6), above=c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE), k=1:6)
)

test_that("the gradient of the negative log-likelihood agrees with central differences for every structure", {
  blocks <- mmrm_tobit_blocks(gradient_units)
  start <- mmrm_tobit_start(gradient_units, 6, "unstructured")
  # Away from the starting values, so no element of the gradient is near zero
  shift <- c(0.2, -0.1, 0.15, -0.25, 0.1, 0.05)
  cov_theta <-
    list(
      unstructured=start[-(1:6)] + rep(c(0.1, -0.15, 0.05), 7),
      ar1=c(-0.3, 0.6), ar1h=c(-0.4, -0.2, -0.3, -0.1, -0.5, -0.2, 0.5),
      cs=c(-0.3, 0.4), csh=c(-0.4, -0.2, -0.3, -0.1, -0.5, -0.2, -0.3)
    )
  expect_setequal(names(cov_theta), mmrm_tobit_structures)
  for (cv in names(cov_theta)) {
    theta <- c(start[1:6] + shift, cov_theta[[cv]])
    expect_equal(
      mmrm_tobit_nll_gradient(theta, blocks, 6, cv),
      central_difference(function(p) mmrm_tobit_nll(p, blocks, 6, cv), theta),
      tolerance=1e-7, info=cv
    )
  }
})

test_that("the AR(1) gradient is finite at a correlation of zero", {
  # rho^(lag - 1) at lag 0 is 1/0 there.
  blocks <- mmrm_tobit_blocks(gradient_units)
  thetas <- list(ar1=c(rep(0, 6), -0.2, 0), ar1h=c(rep(0, 6), rep(-0.2, 6), 0))
  for (cv in names(thetas)) {
    theta <- thetas[[cv]]
    expect_equal(
      mmrm_tobit_nll_gradient(theta, blocks, 6, cv),
      central_difference(function(p) mmrm_tobit_nll(p, blocks, 6, cv), theta),
      tolerance=1e-7, info=cv
    )
  }
})

test_that("the gradient of the probability below the limits agrees with central differences", {
  sigma <- ar1h_sigma(c(0.5, 0.8, 1, 0.6, 0.7), 0.6)
  mean <- c(0.2, -0.1, 0.4, 0, 0.3)
  upper <- c(0.5, 0.2, 1, -0.3, 0.6)
  for (k in c(1, 2, 3, 5)) {
    i <- seq_len(k)
    score <- mmrm_tobit_prob_below_score(upper[i], mean[i], sigma[i, i, drop=FALSE])
    expect_equal(
      score$mean,
      central_difference(
        function(m) mmrm_tobit_log_prob_below(upper[i], m, sigma[i, i, drop=FALSE], precise=FALSE),
        mean[i]
      ),
      tolerance=1e-6, info=k
    )
    expect_equal(
      score$sigma,
      central_difference_sigma(
        function(s) mmrm_tobit_log_prob_below(upper[i], mean[i], s, precise=FALSE),
        sigma[i, i, drop=FALSE]
      ),
      tolerance=1e-6, info=k
    )
  }
})

test_that("the gradient of a probability floored at the smallest double is zero", {
  # The floored log-probability does not change with the parameters.  Here the
  # density at the first limit, over the floor, would give a score of about
  # 1e-13 rather than 0.
  expect_identical(
    mmrm_tobit_prob_below_score(c(-38.4, 5), c(0, 0), diag(2)),
    list(mean=c(0, 0), sigma=matrix(0, 2, 2))
  )
  # On the lattice
  expect_identical(
    mmrm_tobit_prob_below_score(rep(-40, 4), numeric(4), diag(4)),
    list(mean=numeric(4), sigma=matrix(0, 4, 4))
  )
})

test_that("a gradient that is not finite is a numerical failure of the fit", {
  blocks <- mmrm_tobit_blocks(gradient_units)
  theta <- mmrm_tobit_start(gradient_units, 6, "cs")
  failed <- withRestarts(
    testthat::with_mocked_bindings(
      mmrm_tobit_nll_gradient(theta, blocks, 6, "cs"),
      mmrm_tobit_sigma_chain=function(g_sigma, theta, n_time, covariance) c(NaN, 0)
    ),
    mmrm_tobit_optim_failed=mmrm_tobit_optim_failed
  )
  expect_equal(failed$failure, "the optimizer failed numerically: the gradient of the log-likelihood is not finite")
})
