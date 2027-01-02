# Multi-start fit of one growth model to one calibration window.
# Same parameter bounds, seed and log10 search scale as fit_model.m.
# The optimizer is in engine.R.

initial_params <- function(y, flag1) {
  s <- sum(y); y1 <- y[1]
  p0 <- switch(as.character(flag1),
    "-1" = c(1, 1, 1), "0" = c(1, 0.9, 1), "1" = c(0.1, 0.9, 1), "2" = c(0.1, 0.9, 1),
    "3" = c(0.1, 1, 1), "4" = c(0.1, 1, 0.9),
    "5" = {
      c0 <- if (y1 == 0) 0.01 else y1
      k0 <- s - y1 + c0
      r <- 1 - c0 / k0
      c(r + 0.001, 1, if (k0 != c0) r / log(k0 / c0) else 1)
    })
  setNames(c(p0, s, y1, 1, 1), PARAM_NAMES)
}

# Search box and seed from the data
.fit_box <- function(tt, y, z, flag1, method1, fixI0, rBounds) {
  w <- seq_len(min(7, length(y)))
  r0 <- z[1]; rb <- c(1e-3, 10)
  ly <- log(pmax(y[w], 0.5)); tc <- tt[w] - mean(tt[w])
  slope <- sum(tc * (ly - mean(ly))) / sum(tc^2)
  if (slope * tt[max(w)] > 1.5e-8 * max(1, abs(ly))) {
    r0 <- slope; rb <- slope * c(1 / 20, 20)
  }
  # r has units cases^(1-p)/time when p is free, so use the scale of the data
  if (flag1 %in% c(GGM, GLM, GRM)) rb <- c(1e-4, 10 * max(y, 1))

  saturated <- flag1 %in% c(GLM, GRM, LM, RICH)
  total <- sum(abs(y))
  Kub <- min(1e3 * max(1, total), 1e9)
  I0b <- if (fixI0) c(y[1], y[1]) else {
    ub <- 5 * max(1, y[1]); c(min(max(1, 0.2 * y[1]), ub), ub)
  }
  pb <- if (flag1 %in% c(GGM, GLM, GRM)) c(0.01, 1) else c(1, 1)
  ab <- if (flag1 %in% c(GRM, RICH)) c(0, 10) else c(1, 1)
  Kb <- if (saturated) c(0, Kub) else c(1, 1)
  if (flag1 == GOM) {
    rb <- c(max(1e-4, z[1] / 10), z[1] * 10)
    ab <- c(max(1e-6, z[3] / 10), z[3] * 10)
  }
  alphab <- if (method1 >= 3) c(1e-8, 1e4) else c(0, 0)
  db <- if (method1 == 5) c(0.6, 5) else if (method1 >= 3) c(1, 1) else c(0, 0)
  if (!is.null(rBounds)) rb <- rBounds

  B <- rbind(rb, pb, ab, Kb, I0b, alphab, db)
  if (flag1 != GOM) z[1] <- min(max(r0, rb[1]), rb[2])
  list(LB = setNames(B[, 1], PARAM_NAMES), UB = setNames(B[, 2], PARAM_NAMES), seed = z)
}

# data1: two columns, time and incidence. Returns a list.
fit_growth <- function(data1, flag1, method1 = 0, fixI0 = TRUE, nstarts = 10,
                       horizon = 0, seed = NULL, LB = NULL, UB = NULL,
                       rBounds = NULL, step = 1e-6, maxit = 200L) {
  tt <- data1[, 1] - data1[1, 1]; y <- data1[, 2]
  if (!method1 %in% c(0, 1, 3, 4, 5)) stop("method1 must be 0, 1, 3, 4 or 5.")
  if (length(y) < 3 || any(!is.finite(y))) stop("Need at least 3 finite observations.")
  supplied <- !is.null(LB)
  if (supplied) {
    z0 <- seed
    used <- c(TRUE, flag1 %in% c(GGM, GLM, GRM), flag1 %in% c(GRM, RICH, GOM), flag1 %in% c(GLM, GRM, LM, RICH), TRUE, method1 >= 3, method1 == 5)
    if (any(bad <- !used & UB > LB)) stop("Set LB = UB for parameters this model or method does not use: ", paste(PARAM_NAMES[bad], collapse = ", "), ".")
  } else {
    box <- .fit_box(tt, y, if (is.null(seed)) initial_params(y, flag1) else seed,
                    flag1, method1, fixI0, rBounds)
    LB <- box$LB; UB <- box$UB; z0 <- box$seed
    if (flag1 == 2 && is.null(seed) && nstarts > 1) {      # start from the best generalized logistic or Richards fit, so GRM never fits worse than either
      inner <- lapply(c(1, 4), function(f) tryCatch(fit_growth(data1, f, method1, fixI0, nstarts, rBounds = rBounds), error = function(e) list(fval = Inf)))
      b <- inner[[which.min(vapply(inner, `[[`, 0, "fval"))]]; if (is.finite(b$fval)) z0 <- b$P
    }
  }

  # K must stay above I0 for the saturating models
  saturated <- flag1 %in% c(GLM, GRM, LM, RICH)
  gap <- 0
  if (saturated) {
    gap <- 1e-6 * max(1, LB[[5]])
    LB[4] <- max(LB[4], LB[5] + gap)
    if (LB[4] >= UB[4]) stop("Infeasible bounds: K must be able to exceed I0.")
  }
  z0 <- pmin(pmax(z0, LB), UB)
  joint <- saturated && UB[5] > LB[5]       # both K and I0 are free
  if (joint) z0[4] <- min(UB[4], max(z0[4], z0[5] + gap))

  conditioned <- unname(LB[5] == UB[5] && y[1] == LB[5])
  use <- if (conditioned) -1 else seq_along(y)
  if (method1 > 0 && any(y[use] < 0 | y[use] != floor(y[use])))
    stop("Count likelihoods need nonnegative integers.")

  pb <- .problem(.growth_symbols(), LB, UB, z0, seq_along(LB) %in% c(1, 4, 6), tt, y, method1, conditioned, 5,
                 couple = if (saturated) c(4, 5), gap = gap, model = list(flag = flag1))
  r <- .multistart(pb, z0, nstarts, step, maxit)
  P <- r$z; fval <- r$f; converged <- r$ok; free <- which(UB > LB)
  if (!is.finite(fval)) stop(.condition("no_fit", paste("Fit failed: no start point gave a valid objective.",
                             "A first observation of zero with fixI0 = TRUE is a common cause.")))
  P <- setNames(P, PARAM_NAMES)

  tolB <- 1e-3
  atLB <- UB > LB & P <= LB + tolB * abs(LB)
  atUB <- UB > LB & P >= UB - tolB * abs(UB)
  if (saturated) atLB[4] <- P[4] <= max(LB[4], P[5] + gap) * (1 + tolB)

  # The interval of r comes from the first 7 points. If the fit lands on it, widen once.
  if (!supplied && is.null(rBounds) && flag1 != GOM && (atLB[1] || atUB[1]) &&
      (LB[1] > 1e-3 || UB[1] < 10)) {
    L2 <- LB; U2 <- UB; L2[1] <- min(LB[1], 1e-3); U2[1] <- max(UB[1], 10)
    alt <- fit_growth(data1, flag1, method1, fixI0, nstarts, horizon, seed = P, LB = L2, UB = U2)
    if (alt$converged && (!converged || alt$fval < fval)) return(alt)
    if (alt$fval < fval - .fit_tol(fval, method1)) converged <- FALSE       # a better point exists but is not confirmed
  }

  curve <- as.vector(.curve(pb, P, c(tt, max(tt) + seq_len(horizon)))$curve)
  list(P = P, fval = fval, fitcurve = curve[seq_along(y)], curve = curve,
       converged = converged, startAgreement = r$agreement, startConvergence = r$conv, conditioned = conditioned,
       nfree = length(free), LB = LB, UB = UB, atLB = atLB, atUB = atUB)
}
