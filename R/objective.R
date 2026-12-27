# Fitting objective, AICc and the bootstrap noise models.
# method1: 0 least squares, 1 Poisson, 3/4/5 negative binomial with
#   variance mean + alpha*mean, mean + alpha*mean^2, mean + alpha*mean^d

# Full negative log-likelihoods are used (log(y!) included), so AICc needs no
# extra adjustment. The toolbox reports count objectives without that constant.
growth_objective <- function(mu, y, method1, alpha = 1, d = 1) {
  if (!all(is.finite(mu)) || any(mu < 0)) return(Inf)
  if (method1 == 0) return(sum((y - mu)^2))
  zero <- mu == 0
  if (any(y[zero] > 0)) return(Inf)
  mu <- mu[!zero]; y <- y[!zero]
  if (method1 == 1) return(-sum(dpois(y, mu, log = TRUE)))
  power <- switch(as.character(method1), "3" = 1, "4" = 2, "5" = d)
  # var = mu + mu^2/size  =>  size = mu^(2 - power) / alpha
  v <- -sum(dnbinom(y, size = mu^(2 - power) / alpha, mu = mu, log = TRUE))
  if (is.finite(v)) v else Inf
}

growth_aicc <- function(fval, n, nfree, method1, conditioned) {
  k <- nfree + (method1 == 0)               # least squares also estimates a variance
  neff <- n - conditioned                   # the pinned first point carries no information
  if (neff <= k + 1)
    stop("AICc needs at least k + 2 informative points: n = ", neff, ", k = ", k, ".")
  part1 <- if (method1 == 0) neff * (log(fval / neff) + log(2 * pi) + 1) else 2 * fval
  part2 <- 2 * k + 2 * k * (k + 1) / (neff - k - 1)
  c(AICc = part1 + part2, part1 = part1, part2 = part2, numparams = k)
}

# n_draws noisy copies of an incidence curve, one per column.
# dist1: 0 normal (sd = factor1), 1 Poisson, 2 NB with var = factor1*mean,
#        3/4/5 NB as for method1.
add_noise <- function(mu, n_draws, dist1, factor1, d = 1, conditioned = TRUE) {
  n <- length(mu); N <- n * n_draws
  m <- rep(mu, n_draws)
  if (dist1 == 0) {
    x <- rnorm(N, m, factor1)
  } else if (dist1 == 1) {
    x <- rpois(N, m)
  } else {
    v <- switch(as.character(dist1), "2" = m * factor1, "3" = m + factor1 * m,
                "4" = m + factor1 * m^2, "5" = m + factor1 * m^d,
                stop("dist1 = ", dist1, " is not supported."))
    over <- v > m * (1 + 1e-10)
    x <- numeric(N)
    if (any(over))  x[over]  <- rnbinom(sum(over), size = m[over]^2 / (v[over] - m[over]), mu = m[over])
    if (any(!over)) x[!over] <- rpois(sum(!over), m[!over])
  }
  x <- matrix(x, n, n_draws)
  if (conditioned) x[1, ] <- mu[1]
  if (any(!is.finite(x))) stop("Non-finite bootstrap draws (dist1 = ", dist1, ").")
  x
}

# Pearson dispersion around the fitted curve, for dist1 = 2
pearson_dispersion <- function(y, mu, ncurve, conditioned) {
  use <- mu >= 0.5
  if (conditioned) use[1] <- FALSE
  dof <- sum(use) - ncurve
  if (dof < 1) NA_real_ else sum((y[use] - mu[use])^2 / mu[use]) / dof
}
