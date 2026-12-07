# Simulated data for the censored mixed model of mmrm_tobit().

# Evaluate `expr` with the random seed set to `seed`, restoring the caller's
# random number state afterwards.
with_seed_tobit <- function(seed, expr) {
  env <- globalenv()
  had_seed <- exists(".Random.seed", envir=env, inherits=FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir=env, inherits=FALSE)
  on.exit(
    if (had_seed) assign(".Random.seed", old_seed, envir=env) else rm(".Random.seed", envir=env)
  )
  set.seed(seed)
  expr
}

# Rows of a multivariate normal sample.
mvrnorm_tobit <- function(n, mu, sigma) {
  z <- matrix(stats::rnorm(n*length(mu)), n, length(mu))
  sweep(z %*% chol(sigma), 2, mu, "+")
}

ar1h_sigma <- function(sd, rho) {
  lag <- abs(outer(seq_along(sd), seq_along(sd), "-"))
  outer(sd, sd)*rho^lag
}

# Concentrations whose logarithms are drawn from a known multivariate normal,
# censored at `lower` (set to zero): the data the model assumes, so its
# estimates can be held to the parameters that generated them.  Units are
# `U001`, `U002`, ...; the rows are ordered by time, then unit.
mmrm_sim <- function(n, times, mu, sigma, lower, seed) {
  y <- with_seed_tobit(seed, mvrnorm_tobit(n, mu, sigma))
  x <- signif(exp(as.vector(y)), 4)
  censored <- x < lower
  d <- data.frame(
    unit=rep(sprintf("U%03d", seq_len(n)), times=length(times)),
    time=rep(times, each=n),
    x=ifelse(censored, 0, x),
    lower=lower
  )
  attr(d, "log_x") <- y
  d
}

sim_times <- c(0.5, 1, 2, 4, 8, 12)
sim_mu <- log(c(1, 5, 8, 6, 3, 0.8))
sim_sd <- c(0.6, 0.5, 0.4, 0.35, 0.4, 0.5)
sim_rho <- 0.7

# The default simulation: six times under an AR(1) correlation with a
# variance per time, some values at the first and last times censored.
sim_data <- function(n=40, seed=20260929, lower=0.5) {
  mmrm_sim(n, sim_times, sim_mu, ar1h_sigma(sim_sd, sim_rho), lower=lower, seed=seed)
}

# The data's `upper` column, when it has one, gives the upper limits.
fit_sim <- function(d, ...) {
  upper <- if ("upper" %in% names(d)) d[["upper"]] else Inf
  mmrm_tobit(d$x, unit=d$unit, time=d$time, lower=d$lower, upper=upper, log_x=TRUE, ...)
}

# A unit's values as mmrm_tobit_unit() gives them, at the times k (1, 2, ...
# by default); above marks values censored at an upper limit.
unit_of <- function(y, cens, above=rep(FALSE, length(y)), k=seq_along(y)) {
  mmrm_tobit_unit(seq_along(y), rows=seq_along(y), k=k, y=y, censored=cens, above=above)
}

# Six units at two times, nothing censored at a limit below 0.4: the maximum
# likelihood estimates are the sample means and the covariance with divisor n.
two_times <- data.frame(
  unit=rep(sprintf("U%d", 1:6), times=2),
  time=rep(c(1, 2), each=6),
  x=c(1.1, 2.3, 0.4, 1.9, 1.5, 2.8, 2.0, 2.9, 1.1, 2.2, 2.6, 3.9)
)
