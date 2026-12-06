# The gradient of mmrm_tobit_nll().
#
# Each unit's log-likelihood is differentiated with respect to the mean
# vector and the covariance matrix of the modeled times; those are then
# carried to the parameters of the covariance structure.  A matrix gradient
# here is the symmetric G with d(loglik) = sum(G * dSigma) for every symmetric
# change dSigma.
#
# A censored unit's likelihood is the density of its quantified values times
# P(Yc <= b) under the conditional mean m and covariance S of its censored
# times, with a value censored at an upper limit negated (see
# mmrm_tobit_oriented()).  For one censored value that probability is pnorm(); for two or three
# the derivatives of P with respect to b are one- and two-dimensional
# probabilities (Plackett's identity), and the derivative with respect to S is
# half its Hessian in b; for four or more, mvtnorm::slpmvnorm() differentiates
# the same lattice approximation that mvtnorm::lpmvnorm() evaluates.

#' The gradient of the negative log-likelihood of all units of a group
#'
#' \code{stats::optim()} evaluates the gradient only where the objective is
#' finite.  Where the likelihood grows without bound as a variance goes to
#' zero (all values equal, say), the optimizer follows it until the precision
#' matrix overflows while the objective is still finite.  That is a numerical
#' failure on the way to the boundary, as a non-finite objective is, so it
#' takes the restart \code{mmrm_tobit_optim()} establishes around
#' \code{stats::optim()}, which does not check a gradient it is given.
#'
#' @inheritParams mmrm_tobit_nll
#' @return The gradient with respect to \code{theta}
#' @keywords internal
#' @noRd
mmrm_tobit_nll_gradient <- function(theta, blocks, n_time, covariance) {
  cov_theta <- theta[-seq_len(n_time)]
  mu <- theta[seq_len(n_time)]
  sigma <- mmrm_tobit_sigma(cov_theta, n_time, covariance)
  g_mu <- numeric(n_time)
  g_sigma <- matrix(0, n_time, n_time)
  for (b in blocks$quantified) {
    s <- mmrm_tobit_block_score(b, mu, sigma)
    g_mu[b$q] <- g_mu[b$q] + s$mean
    g_sigma[b$q, b$q] <- g_sigma[b$q, b$q] + s$sigma
  }
  for (u in blocks$censored) {
    s <- mmrm_tobit_unit_score(u, mu, sigma)
    g_mu[u$k] <- g_mu[u$k] + s$mean
    g_sigma[u$k, u$k] <- g_sigma[u$k, u$k] + s$sigma
  }
  gradient <- -c(g_mu, mmrm_tobit_sigma_chain(g_sigma, cov_theta, n_time, covariance))
  if (!all(is.finite(gradient))) {
    invokeRestart("mmrm_tobit_optim_failed", "the gradient of the log-likelihood is not finite")
  }
  gradient
}

#' The gradient of the log-likelihood of a block of quantified units
#' @inheritParams mmrm_tobit_block_ll
#' @return A list: \code{mean}, the gradient for the means of the block's
#'   times, and \code{sigma}, for their covariance
#' @keywords internal
#' @noRd
mmrm_tobit_block_score <- function(b, mu, sigma) {
  precision <- chol2inv(chol(sigma[b$q, b$q, drop=FALSE]))
  pe <- precision %*% (b$y - mu[b$q])
  list(mean=rowSums(pe), sigma=0.5*(tcrossprod(pe) - ncol(b$y)*precision))
}

#' The gradient of the log-likelihood of one unit
#'
#' With \code{r = yq - mu[q]}, \code{A = sigma[c, q] \%*\% solve(sigma[q, q])},
#' the censored values have conditional mean \code{m = mu[c] + A r} and
#' covariance \code{S = sigma[c, c] - A sigma[q, c]}; the gradient of
#' \code{log P(sc*Yc <= sc*yc)} in \code{m} and \code{S} is carried back to
#' \code{mu} and \code{sigma} through them.
#'
#' @inheritParams mmrm_tobit_unit_ll
#' @return A list: \code{mean}, the gradient for the means of the unit's
#'   times \code{u$k}, and \code{sigma}, for their covariance
#' @keywords internal
#' @noRd
mmrm_tobit_unit_score <- function(u, mu, sigma) {
  n <- length(u$k)
  qi <- match(u$q, u$k)
  ci <- match(u$c, u$k)
  g_mu <- numeric(n)
  g_sigma <- matrix(0, n, n)
  z <- NULL
  r <- NULL
  if (length(u$q) > 0) {
    r <- chol(sigma[u$q, u$q, drop=FALSE])
    z <- backsolve(r, u$yq - mu[u$q], transpose=TRUE)
    precision <- chol2inv(r)
    w <- drop(precision %*% (u$yq - mu[u$q]))
    g_mu[qi] <- w
    g_sigma[qi, qi] <- 0.5*(tcrossprod(w) - precision)
  }
  cond <- mmrm_tobit_oriented(mmrm_tobit_conditional(u$c, u$q, z, r, mu, sigma), u$sc)
  # The score in the negated components, carried back to the others by the
  # same negation
  s <- mmrm_tobit_oriented(mmrm_tobit_prob_below_score(u$sc*u$yc, cond$mean, cond$sigma), u$sc)
  g_mu[ci] <- g_mu[ci] + s$mean
  g_sigma[ci, ci] <- g_sigma[ci, ci] + s$sigma
  if (length(u$q) > 0) {
    a <- sigma[u$c, u$q, drop=FALSE] %*% precision
    g_mu[qi] <- g_mu[qi] - drop(crossprod(a, s$mean))
    # m depends on sigma[c, q] and sigma[q, q] through A; S through both and
    # sigma[c, c].
    cross <- tcrossprod(w, s$mean) - 2*crossprod(a, s$sigma)
    g_sigma[qi, ci] <- g_sigma[qi, ci] + 0.5*cross
    g_sigma[ci, qi] <- g_sigma[ci, qi] + 0.5*t(cross)
    through_a <- -tcrossprod(w, s$mean) %*% a
    g_sigma[qi, qi] <- g_sigma[qi, qi] + 0.5*(through_a + t(through_a)) + crossprod(a, s$sigma %*% a)
  }
  list(mean=g_mu, sigma=g_sigma)
}

#' The gradient of mmrm_tobit_log_prob_below() in its mean and covariance
#'
#' Zero where that probability is floored at the smallest positive double,
#' where the floored value does not change.
#'
#' @param upper,mean,sigma As for \code{mmrm_tobit_log_prob_below()}, with
#'   \code{precise = FALSE}
#' @return A list: \code{mean}, a vector, and \code{sigma}, a symmetric matrix
#' @keywords internal
#' @noRd
mmrm_tobit_prob_below_score <- function(upper, mean, sigma) {
  k <- length(upper)
  if (k == 1) {
    s <- sqrt(sigma[1, 1])
    t <- (upper - mean)/s
    h <- exp(stats::dnorm(t, log=TRUE) - stats::pnorm(t, log.p=TRUE))
    return(list(mean=-h/s, sigma=matrix(-h*t/(2*sigma[1, 1]), 1, 1)))
  }
  if (k <= 3) {
    return(mmrm_tobit_prob_below_score_exact(upper, mean, sigma))
  }
  mmrm_tobit_prob_below_score_lattice(upper, mean, sigma)
}

#' mmrm_tobit_prob_below_score() for two or three dimensions
#'
#' With \code{P = P(Y <= upper)}, \code{dP/d upper[i]} is the density of
#' \code{Y[i]} at \code{upper[i]} times the probability of the others below
#' their limits given it, and the off-diagonal second derivatives are the
#' density of the pair times the probability of the rest given them.  The
#' diagonal follows from those: differentiating \code{dP/d upper[i]} in
#' \code{upper[i]} moves the conditional means of the others by
#' \code{sigma[-i, i]/sigma[i, i]}.  The gradient in \code{sigma} is half the
#' Hessian in \code{upper}, divided by \code{P}.
#'
#' @inheritParams mmrm_tobit_prob_below_score
#' @return See \code{mmrm_tobit_prob_below_score()}
#' @keywords internal
#' @noRd
mmrm_tobit_prob_below_score_exact <- function(upper, mean, sigma) {
  k <- length(upper)
  log_p <- mmrm_tobit_log_prob_below(upper, mean, sigma, precise=FALSE)
  # Compared on the log scale: exp(log(xmin)) rounds above xmin.
  if (log_p <= log(.Machine$double.xmin)) {
    return(list(mean=numeric(k), sigma=matrix(0, k, k)))
  }
  p <- exp(log_p)
  d <- upper - mean
  grad <- numeric(k)
  hess <- matrix(0, k, k)
  for (i in seq_len(k)) {
    grad[i] <-
      stats::dnorm(upper[i], mean[i], sqrt(sigma[i, i])) *
      mmrm_tobit_prob_rest(upper, mean, sigma, i)
  }
  for (i in seq_len(k - 1)) {
    for (j in (i + 1):k) {
      ij <- c(i, j)
      r <- chol(sigma[ij, ij])
      zij <- backsolve(r, d[ij], transpose=TRUE)
      density <- exp(-log(2*pi) - sum(log(diag(r))) - 0.5*sum(zij^2))
      hess[i, j] <- hess[j, i] <- density*mmrm_tobit_prob_rest(upper, mean, sigma, ij)
    }
  }
  for (i in seq_len(k)) {
    hess[i, i] <- -(d[i]/sigma[i, i])*grad[i] - sum(sigma[-i, i]/sigma[i, i]*hess[-i, i])
  }
  list(mean=-grad/p, sigma=0.5*hess/p)
}

#' The probability that the times other than \code{given} lie below their
#' limits, given that the times \code{given} are at theirs
#' @inheritParams mmrm_tobit_prob_below_score
#' @param given The indices of the times held at their limits
#' @return The probability; 1 when no time is left
#' @keywords internal
#' @noRd
mmrm_tobit_prob_rest <- function(upper, mean, sigma, given) {
  rest <- seq_along(upper)[-given]
  if (length(rest) == 0) {
    return(1)
  }
  r <- chol(sigma[given, given, drop=FALSE])
  z <- backsolve(r, upper[given] - mean[given], transpose=TRUE)
  cond <- mmrm_tobit_conditional(rest, given, z, r, mean, sigma)
  exp(mmrm_tobit_log_prob_below(upper[rest], cond$mean, cond$sigma, precise=FALSE))
}

#' mmrm_tobit_prob_below_score() for four or more dimensions
#'
#' \code{mvtnorm::slpmvnorm()} on the lattice and Cholesky factor that
#' \code{mmrm_tobit_log_prob_below()} gives \code{mvtnorm::lpmvnorm()}, so the
#' gradient is that of the same approximation.  Its gradient in the Cholesky
#' factor \code{L} becomes one in \code{sigma = L L'} by the reverse of the
#' Cholesky decomposition: \code{L^-T Phi(L' Lbar) L^-1}, made symmetric,
#' where \code{Phi} keeps the lower triangle and halves the diagonal.
#'
#' @inheritParams mmrm_tobit_prob_below_score
#' @return See \code{mmrm_tobit_prob_below_score()}
#' @keywords internal
#' @noRd
mmrm_tobit_prob_below_score_lattice <- function(upper, mean, sigma) {
  k <- length(upper)
  m <- 4000L
  l <- t(chol(sigma))
  s <- mvtnorm::slpmvnorm(
    lower=matrix(-Inf, k, 1), upper=matrix(upper - mean, k, 1),
    chol=mvtnorm::ltMatrices(l[lower.tri(l, diag=TRUE)], diag=TRUE, byrow=FALSE),
    w=mmrm_tobit_lattice(k - 1L, m), M=m, logLik=TRUE
  )
  if (s$logLik <= log(.Machine$double.xmin)) {
    return(list(mean=numeric(k), sigma=matrix(0, k, k)))
  }
  l_bar <- matrix(0, k, k)
  l_bar[lower.tri(l_bar, diag=TRUE)] <- as.numeric(mvtnorm::Lower_tri(s$chol, diag=TRUE))
  phi <- crossprod(l, l_bar)
  phi[upper.tri(phi)] <- 0
  diag(phi) <- diag(phi)/2
  inner <- backsolve(t(l), t(backsolve(t(l), 0.5*(phi + t(phi)))))
  list(mean=-as.numeric(s$upper), sigma=0.5*(inner + t(inner)))
}

#' Carry a gradient in the covariance matrix to the covariance parameters
#' @param g_sigma The gradient in the covariance matrix (symmetric)
#' @inheritParams mmrm_tobit_sigma
#' @return The gradient with respect to \code{theta}
#' @keywords internal
#' @noRd
mmrm_tobit_sigma_chain <- function(g_sigma, theta, n_time, covariance) {
  if (identical(covariance, "unstructured")) {
    l <- matrix(0, n_time, n_time)
    l[lower.tri(l, diag=TRUE)] <- theta
    diag(l) <- exp(diag(l))
    g_l <- 2*g_sigma %*% l
    diag(g_l) <- diag(g_l)*diag(l)
    return(g_l[lower.tri(g_l, diag=TRUE)])
  }
  heterogeneous <- covariance %in% c("ar1h", "csh")
  sd <- if (heterogeneous) exp(theta[seq_len(n_time)]) else rep(exp(theta[1]), n_time)
  eta <- theta[length(theta)]
  lag <- abs(outer(seq_len(n_time), seq_len(n_time), "-"))
  if (covariance %in% c("ar1", "ar1h")) {
    rho <- tanh(eta)
    correlation <- rho^lag
    # lag*rho^(lag - 1) is 0/0 at lag 0 when rho is 0.
    d_correlation <- ifelse(lag == 0, 0, lag*rho^pmax(lag - 1, 0))*(1 - rho^2)
  } else {
    floor <- -1/(n_time - 1)
    correlation <- ifelse(lag == 0, 1, mmrm_tobit_cs_correlation(eta, n_time))
    d_correlation <- ifelse(lag == 0, 0, (1 - floor)*stats::dlogis(eta))
  }
  # d(loglik)/d(sd) is 2 (G * correlation) sd; the parameters are log(sd).
  g_log_sd <- sd*drop(2*(g_sigma*correlation) %*% sd)
  g_eta <- sum(g_sigma*outer(sd, sd)*d_correlation)
  c(if (heterogeneous) g_log_sd else sum(g_log_sd), g_eta)
}
