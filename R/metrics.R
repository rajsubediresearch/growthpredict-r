# Predictive quantiles and forecast scores

QUANTILE_LEVELS <- c(0.01, 0.025, seq(0.05, 0.95, 0.05), 0.975, 0.99)

# type = 5 is the rule of MATLAB's quantile()
row_quantiles <- function(X, probs) {
  Q <- t(apply(X, 1, quantile, probs = probs, type = 5, names = FALSE))
  if (length(probs) == 1) Q <- t(Q)
  pmax(Q, 0)
}

# Scores of each time point. Unobserved targets (NA) give NA.
point_scores <- function(draws, y) {
  Q <- row_quantiles(draws, QUANTILE_LEVELS)
  med <- Q[, 12]; L <- Q[, 2]; U <- Q[, 22]
  err <- y - Q
  lev <- matrix(QUANTILE_LEVELS, nrow(Q), 23, byrow = TRUE)
  data.frame(
    AE = abs(y - med), SE = (y - med)^2, cover = 100 * (y >= L & y <= U),
    IS = (U - L) + 40 * pmax(L - y, 0) + 40 * pmax(y - U, 0),
    WIS = 2 * rowMeans((lev - (err < 0)) * err))
}

summarise_scores <- function(s)
  c(MAE = mean(s$AE), MSE = mean(s$SE), RMSE = sqrt(mean(s$SE)),
    Coverage95 = mean(s$cover), MIS = mean(s$IS), WIS = mean(s$WIS))

# Row h: average over the first h forecast steps. relWIS: against the flat baseline (below 1 is better)
scores_by_horizon <- function(s, base = NULL) {
  d <- data.frame(horizon = seq_len(nrow(s)), t(vapply(seq_len(nrow(s)), function(h) summarise_scores(s[1:h, ]), numeric(6))), WIS_at_step = s$WIS)
  if (!is.null(base)) { d$WIS_flat <- cumsum(base$WIS) / d$horizon; d$relWIS <- d$WIS / d$WIS_flat }
  d
}

# Flat baseline: mean of the last `window` values plus the past errors of the same rule at each lead
baseline_forecast <- function(y, horizon, Ndraws = 200, window = 1) {
  n <- length(y); window <- min(window, n); cs <- cumsum(c(0, y)); lev <- (cs[(window + 1):(n + 1)] - cs[1:(n - window + 1)]) / window
  F <- matrix(NaN, horizon, Ndraws); off <- NULL; pr <- (seq_len(Ndraws) - 0.5) / Ndraws
  for (h in seq_len(horizon)) {
    k <- length(lev) - h
    if (k >= 5) { e <- y[(window + h):n] - lev[1:k]; off <- quantile(c(e, -e), pr, type = 5, names = FALSE) }
    if (!is.null(off)) F[h, ] <- pmax(0, lev[length(lev)] + off)
  }
  rbind(matrix(y, n, Ndraws), F)
}

# Averages over rolling windows
summary_by_horizon <- function(run) {
  p <- run$performance; if (is.null(p)) stop("The run has no forecast.")
  a <- aggregate(p[setdiff(names(p), c("window", "horizon"))], p["horizon"], mean, na.action = NULL)
  if (!is.null(p$WIS_flat)) { a$relWIS <- a$WIS / a$WIS_flat; a$share_better <- as.vector(tapply(p$WIS < p$WIS_flat, p$horizon, mean)) }
  a$windows <- as.vector(table(p$horizon)); a
}
