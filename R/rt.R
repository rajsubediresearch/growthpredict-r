# Reproduction number from the renewal equation, and doubling times. Ports of get_Rt.m, selectRtRows.m, getDoublingTimeCurve.m.
# type: 1 gamma, 2 exponential, 3 fixed interval. mean and var are in the time unit of the data.
options_Rt <- function() list(type = 1, mean = 8.5 / 7, var = (5 / 7)^2)          # mpox, weekly data (Madewell et al. 2023)
options_Rt_mpox <- options_Rt
options_Rt_cholera <- function() list(type = 1, mean = 5 / 7, var = (8 / 7)^2)    # cholera, weekly data

# R(t) = I(t) / sum_s I(t - s) w(s) on a grid of 0.01. coverage: share of the generation interval inside the curve.
get_Rt <- function(time, incidence, gi = options_Rt(), dt = 0.01) {
  if (!gi$type %in% 1:3 || !(gi$mean > 0) || (gi$type == 1 && !(gi$var > 0))) stop("Check the generation interval: type 1-3, positive mean and variance.")
  n <- floor((max(time) - min(time)) / dt + 1e-9) + 1; ts <- min(time) + dt * (seq_len(n) - 1); I <- approx(time, incidence, ts, rule = 2)$y; tau <- dt * (seq_len(n) - 1)
  w <- switch(gi$type, diff(pgamma(tau, shape = gi$mean^2 / gi$var, scale = gi$var / gi$mean)), diff(pexp(tau, 1 / gi$mean)), {
    k <- floor(gi$mean / dt + 0.5); if (k < 1) stop("A fixed interval must be at least ", dt); replace(numeric(n - 1), k[k <= n - 1], 1) })
  N <- nextn(2 * n); den <- Re(fft(fft(c(I, numeric(N - n))) * fft(c(w, numeric(N - n + 1))), inverse = TRUE))[seq_len(n - 1)] / N
  den[den < 1e-12 * max(I)] <- 0
  data.frame(time = ts[-1], Rt = ifelse(den > 0, I[-1] / den, NaN), coverage = cumsum(w))
}

# Rt of one window: best fit and bootstrap interval, one row per time unit, where the history covers enough of the interval
Rt_window <- function(run, window = run$windows[[1]]$window, gi = options_Rt(), min_coverage = 0.95) {
  w <- Filter(function(x) x$window == window, run$windows)[[1]]; t <- w$forecast$time
  a <- get_Rt(t, w$fit$curve, gi); k <- unique(c(seq(100, nrow(a), 100), nrow(a))); ok <- a$coverage[k] >= min_coverage
  if (any(ok)) k <- k[ok] else { warning("The window is too short for a reliable Rt. Only the last value is returned.", call. = FALSE); k <- nrow(a) }
  B <- apply(w$curves, 2, function(c) get_Rt(t, c, gi)$Rt[k]); B <- matrix(B, length(k))
  q <- t(apply(B, 1, quantile, c(0.025, 0.975), type = 5, names = FALSE, na.rm = TRUE))
  data.frame(window = window, time = a$time[k], Rt = a$Rt[k], lower = q[, 1], upper = q[, 2], coverage = a$coverage[k])
}
plot_Rt <- function(run, window = run$windows[[1]]$window, gi = options_Rt()) {
  x <- Rt_window(run, window, gi)
  plot(x$time, x$Rt, type = "n", ylim = c(0, max(x$upper, 1.2, na.rm = TRUE)), xlab = "Time", ylab = "Reproduction number")
  polygon(c(x$time, rev(x$time)), c(x$lower, rev(x$upper)), col = "#D1E5F0", border = NA); lines(x$time, x$Rt, lwd = 2, col = "#2166AC"); abline(h = 1, lty = 2)
  invisible(x)
}

# Successive doubling times of cumulative cases. prior: cases counted before the first point.
doubling_times <- function(incidence, dt = 1, prior = 0) {
  C <- prior + cumsum(incidence); t <- (seq_along(C) - 1) * dt; rows <- c(t[1], C[1]); target <- 2 * C[1]
  while (target > 0 && target <= C[length(C)] && length(rows) < 62) {
    r <- which(C >= target)[1]; rows <- c(rows, t[r - 1] + (target - C[r - 1]) / (C[r] - C[r - 1]) * dt, target); target <- 2 * target
  }
  m <- matrix(rows, ncol = 2, byrow = TRUE); data.frame(cases = m[, 2], time = m[, 1], doubling_time = c(NA, diff(m[, 1])))
}
doubling_window <- function(run, window = run$windows[[1]]$window) {
  w <- Filter(function(x) x$window == window, run$windows)[[1]]; f <- doubling_times(w$fit$curve, 1, w$prior); k <- nrow(f)
  B <- vapply(seq_len(ncol(w$curves)), function(j) { d <- doubling_times(w$curves[, j], 1, w$prior)$doubling_time; length(d) <- k; d }, numeric(k)); B <- matrix(B, k)
  q <- t(apply(B, 1, quantile, c(0.025, 0.975), type = 5, names = FALSE, na.rm = TRUE)); cbind(window = window, f, lower = q[, 1], upper = q[, 2])
}
