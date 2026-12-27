# Growth models in R: cumulative curve C(t) and incidence. Fits use the same models in C (src/growth.h);
# the tests check that both agree.
# Codes match the toolbox: EXP -1, GGM 0, GLM 1, GRM 2, LM 3, RICH 4, GOM 5.

EXP <- -1; GGM <- 0; GLM <- 1; GRM <- 2; LM <- 3; RICH <- 4; GOM <- 5

model_name <- function(flag1) {
  nm <- c("EXP", "GGM", "GLM", "GRM", "LM", "RICH", "GOM")
  if (!flag1 %in% -1:5) stop("flag1 = ", flag1, " is not a supported model (-1 to 5).")
  nm[flag1 + 2]
}

PARAM_NAMES <- c("r", "p", "a", "K", "I0", "alpha", "d")

# GLM and GRM, dC/dt = r C^p (1 - (C/K)^a), have no closed form for C(t), but the
# time to reach a given size is an integral. With l = log(K/C) and
# s = -log(expm1(a*l)), which runs from the start to infinity as C goes to K,
#     dt = K^(1-p) / (r*a) * exp(-(1-p)*l) ds
# The integrand is smooth and bounded, so 8-point Gauss-Legendre quadrature on a
# fixed grid is accurate. C(t) follows by Newton steps. Every step works on whole
# vectors, which is much faster in R than an ODE solver calling an R function.
.GLX <- c(0.01985507175123191, 0.1016667612931866, 0.2372337950418355, 0.4082826787521751, 0.5917173212478248, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681)
.GLW <- c(0.05061426814518853, 0.1111905172266872, 0.1568533229389434, 0.1813418916891808, 0.1813418916891808, 0.1568533229389434, 0.1111905172266872, 0.05061426814518853)

.grm_curve <- function(r, p, a, K, I0, t) {
  if (K <= I0) return(rep(NaN, length(t)))
  if (a < 1e-12) return(rep(I0, length(t)))
  m <- 1 - p; L <- log(K / I0); L1 <- min(L, 1)
  # Grid from I0 to K: even in log C far from K, geometric close to K
  l <- c(if (L > 1) seq(L, 1, length.out = ceiling(L - 1) + 1), L1 * exp(-seq(if (L > 1) 1 else 0, 36)))
  s <- -log(expm1(a * l)); n <- length(s); h <- diff(s)
  g <- function(s) exp(-(m / a) * log1p(exp(-s)))            # exp(-(1-p) * l)
  area <- h * drop(matrix(g(rep(s[-n], 8) + rep(.GLX, each = n - 1) * h), n - 1) %*% .GLW)
  G <- c(0, cumsum(area))
  target <- t * r * a * K^(-m)
  if (!all(is.finite(target))) return(rep(NaN, length(t)))
  out <- rep(K, length(t))                                   # beyond the grid C equals K
  i <- which(target < G[n])
  j <- findInterval(target[i], G, rightmost.closed = TRUE)
  need <- target[i] - G[j]; s0 <- s[j]; k <- length(i)
  u <- h[j] * need / area[j]                                 # linear guess, then Newton
  gx <- rep(.GLX, each = k)
  for (it in 1:8) {
    F <- u * drop(matrix(g(rep(s0, 8) + gx * u), k) %*% .GLW)
    du <- (F - need) / g(s0 + u)
    u <- pmin(pmax(u - du, 0), h[j])
    if (max(abs(du)) < 1e-13 * max(1, abs(s0))) break
  }
  out[i] <- K * exp(-log1p(exp(-(s0 + u))) / a)
  out
}

# Cumulative curve at `tvec` for z = c(r, p, a, K, I0, ...).
# Non-finite values mean the solve failed.
growth_cumulative <- function(z, tvec, flag1) {
  r <- z[1]; p <- z[2]; a <- z[3]; K <- z[4]; I0 <- z[5]
  t <- tvec - tvec[1]                       # elapsed time
  if (!all(is.finite(z[1:5]))) return(rep(NaN, length(t)))
  if (I0 <= 0) return(rep(0, length(t)))    # nothing grows from zero

  if (flag1 == EXP) {
    I0 * exp(r * t)
  } else if (flag1 == GGM) {
    m <- 1 - p
    if (m < 1e-10) I0 * exp(r * t) else I0 * exp(log1p(r * m * t * I0^(-m)) / m)
  } else if (flag1 == LM) {
    K / (1 + (K / I0 - 1) * exp(-r * t))
  } else if (flag1 == RICH) {
    if (a < 1e-12) rep(I0, length(t))
    else K * exp(-log1p(expm1(a * log(K / I0)) * exp(-r * a * t)) / a)
  } else if (flag1 == GOM) {
    I0 * exp(-(r / a) * expm1(-a * t))
  } else {
    .grm_curve(r, p, if (flag1 == GLM) 1 else a, K, I0, t)
  }
}

# Incidence: abs(c(C[1], diff(C))), as in growthIncidenceCurve.m
growth_incidence <- function(z, tvec, flag1) {
  C <- growth_cumulative(z, tvec, flag1)
  if (is.finite(C[1])) C[1] <- z[[5]]        # exact, free of rounding
  abs(c(C[1], diff(C)))
}

.growth_symbols <- function() .compile('#include "growth.h"', "growth", GP_HOME)
