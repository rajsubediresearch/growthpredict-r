# Compiles C code once, sets up fitting problems and runs the multi-start optimizer.
# The same file is used by growthpredict-r and quantdiffforecast-r.

# Compile `code` (it includes files from src/) and load it. Results are kept in build/.
.compile <- function(code, name, home) {
  src <- file.path(home, "src"); build <- file.path(home, "build")
  dir.create(build, showWarnings = FALSE)
  tmp <- tempfile(); on.exit(unlink(tmp))
  writeLines(c(code, unlist(lapply(sort(list.files(src, "\\.h$", full.names = TRUE)), readLines)), R.version.string, R.version$platform), tmp)
  id <- paste0(gsub("[^A-Za-z0-9]", "", name), "_", substr(unname(tools::md5sum(tmp)), 1, 12))
  lib <- file.path(build, paste0(id, .Platform$dynlib.ext))
  if (!file.exists(lib)) {
    dir <- tempfile("compile_"); dir.create(dir); old <- setwd(dir); on.exit({ setwd(old); unlink(dir, recursive = TRUE) }, add = TRUE)
    writeLines(code, paste0(id, ".c"))
    writeLines(sprintf('PKG_CPPFLAGS=-I"%s"', src), "Makevars")
    msg <- suppressWarnings(system2(file.path(R.home("bin"), "R"), c("CMD", "SHLIB", paste0(id, ".c")), stdout = TRUE, stderr = TRUE))
    out <- paste0(id, .Platform$dynlib.ext)
    if (!file.exists(out)) stop("The model did not compile. On a Mac, install the command line tools once with: xcode-select --install\n",
                                paste(tail(msg, 15), collapse = "\n"), call. = FALSE)
    file.copy(out, lib)
  }
  if (!id %in% names(getLoadedDLLs())) dyn.load(lib)
  s <- c("qe_new", "qe_from_u", "qe_to_u", "qe_obj", "qe_lm", "qe_curve")
  setNames(lapply(s, getNativeSymbolInfo, PACKAGE = id), sub("qe_", "", s))
}

# One fitting problem. LB, UB, z0: full parameter vectors. logs: parameters searched in log10.
# couple = c(K, I0) positions keeps K above I0 when both are estimated.
.problem <- function(sym, LB, UB, z0, logs, t, y, method, cond, ia, couple = NULL, gap = 0, model = list()) {
  y <- as.matrix(y)
  lg <- logs & UB > LB & LB > 0
  m <- modifyList(list(nstate = 1L, flag = 0L, idx = 0L, dif = 1L, y0 = 0, prior = 0, rtol = 1e-9, atol = 1e-11), model)
  joint <- !is.null(couple) && UB[couple[1]] > LB[couple[1]] && UB[couple[2]] > LB[couple[2]]
  L <- c(list(LB = as.double(LB), UB = as.double(UB), z0 = as.double(z0), lg = as.integer(lg), free = which(unname(UB > LB)) - 1L,
              lo = as.double(ifelse(lg, log10(pmax(LB, 1e-300)), LB)), hi = as.double(ifelse(lg, log10(pmax(UB, 1e-300)), UB)),
              jk = if (joint) couple[1] - 1L else -1L, ji = if (joint) couple[2] - 1L else -1L, gap = as.double(gap),
              t = as.double(t), y = as.double(y), ns = ncol(y), method = as.integer(method), cond = as.integer(cond), ia = as.integer(ia)),
         m[c("nstate", "flag", "idx", "dif", "y0", "prior", "rtol", "atol")])
  for (k in c("idx", "dif", "nstate", "flag")) L[[k]] <- as.integer(L[[k]])
  for (k in c("y0", "prior")) L[[k]] <- as.double(L[[k]])
  list(sym = sym, ptr = .Call(sym$new, L), nfree = sum(UB > LB), method = method, names = names(LB), ia = ia,
       free = which(unname(UB > LB)), LB = LB, UB = UB)
}
.z <- function(pb, u) setNames(.Call(pb$sym$from_u, pb$ptr, as.double(u)), pb$names)
.u <- function(pb, z) .Call(pb$sym$to_u, pb$ptr, as.double(z))
.obj <- function(pb, u) .Call(pb$sym$obj, pb$ptr, as.double(u))
.curve <- function(pb, z, t) { x <- .Call(pb$sym$curve, pb$ptr, as.double(z), as.double(t)); if (!is.null(x)) names(x) <- c("curve", "states"); x }

# Latin hypercube, best of 50 by the maximin criterion
.lhs <- function(n, p) {
  best <- NULL; score <- -Inf
  for (k in 1:50) {
    X <- matrix(vapply(seq_len(p), function(j) (sample.int(n) - runif(n)) / n, numeric(n)), n, p)
    if (n < 2) return(X)
    s <- min(dist(X)); if (s > score) { best <- X; score <- s }
  }
  best
}

# Local fit from one point, in C. Least squares: Levenberg-Marquardt. Likelihoods: the same optimizer on
# Poisson deviance residuals, then Fisher scoring with the full likelihood. Absolute errors: Nelder-Mead at the end.
.local <- function(pb, u, step, direct = FALSE) {
  if (direct && pb$method %in% 3:5) {                # start in the full likelihood, to reach other optima too
    r <- .Call(pb$sym$lm, pb$ptr, as.double(u), 2L, step, 200L); if (is.finite(r$f)) return(r)
  }
  if (pb$method %in% c(0, 6) || length(setdiff(pb$free, pb$ia + 1:2)))
    w <- .Call(pb$sym$lm, pb$ptr, as.double(u), if (pb$method %in% c(0, 6)) 0L else 1L, step, 200L) else w <- list(u = u, f = 0, ok = TRUE)
  if (pb$method == 0 || !is.finite(w$f)) return(w)
  if (pb$method != 6) return(.Call(pb$sym$lm, pb$ptr, as.double(w$u), 2L, step, 200L))
  r <- list(u = w$u, f = .obj(pb, w$u), ok = TRUE); f <- function(v) if (any(v < 0 | v > 1)) 1e300 else min(.obj(pb, v), 1e300)
  for (k in 1:4) {
    if (pb$nfree == 1) { d <- c(0.02, 0.005, 0.001, 2e-4)[k]; o <- optimize(f, c(max(0, r$u - d), min(1, r$u + d)), tol = 1e-9); o <- list(par = o$minimum, value = o$objective) }
    else o <- optim(r$u, f, method = "Nelder-Mead", control = list(maxit = 400 * pb$nfree, reltol = 1e-10))
    gain <- r$f - o$value; if (gain > 0) r[1:2] <- list(o$par, o$value)
    if (pb$nfree > 1 && gain <= 1e-8 * abs(r$f)) break
  }
  r
}

# The best k of n random points, by the starting misfit. With wide bounds most of the box is hopeless.
.screen <- function(pb, n, k) {
  X <- matrix(runif(n * pb$nfree), n); kind <- if (pb$method %in% c(0, 6)) 0L else 1L
  f <- apply(X, 1, function(u) .Call(pb$sym$lm, pb$ptr, as.double(u), kind, 1e-6, 0L)$f)
  X[order(f)[seq_len(k)], , drop = FALSE]
}

# nstarts points spread over the box, half as many screened ones, up to 3 near the seed, and the seed itself.
# Bootstrap refits (nstarts = 1) use one screened point, one near the seed and the seed.
.multistart <- function(pb, seed, nstarts, step = 1e-6) {
  q <- pb$nfree; best <- list(z = seed, f = NA, ok = TRUE)
  if (q == 0) { best$f <- .obj(pb, numeric(0)); best$agreement <- 1; return(best) }
  best <- list(z = seed, f = Inf, ok = FALSE); agreement <- NA
  for (attempt in 1:3) {
    U <- .u(pb, best$z); nj <- min(3, nstarts)
    ns <- ceiling(nstarts / 2)
    S <- rbind(if (nstarts > 0) .screen(pb, 30 * ns, ns), if (nstarts > 1) .lhs(nstarts, q),
               if (nj > 0) pmin(pmax(matrix(U, nj, q, byrow = TRUE) + 0.05 * rnorm(nj * q), 0), 1), U)
    both <- nstarts > 1 && pb$method %in% 3:5        # negative binomial: two routes from every point
    R <- lapply(seq_len(nrow(S)), function(i) .local(pb, S[i, ], step, i %% 2 == nrow(S) %% 2))
    if (both) R <- c(R, lapply(seq_len(nrow(S)), function(i) .local(pb, S[i, ], step, i %% 2 != nrow(S) %% 2)))
    f <- vapply(R, `[[`, 0, "f"); ok <- vapply(R, `[[`, NA, "ok") & is.finite(f); b <- which.min(f)
    if (is.finite(f[b]) && f[b] <= best$f) { best$f <- f[b]; best$z <- .z(pb, R[[b]]$u) }
    tol <- 1e-4 * max(1, abs(best$f))
    if (any(ok) && min(f[ok]) <= best$f + tol) { best$ok <- TRUE; agreement <- sum(ok & f <= best$f + tol) / sum(ok); break }
  }
  best$agreement <- agreement
  best
}

.par_lapply <- function(X, FUN, cores) {
  if (cores <= 1 || .Platform$OS.type == "windows") return(lapply(X, FUN))
  parallel::mclapply(X, FUN, mc.cores = cores, mc.set.seed = FALSE)
}
default_cores <- function() {
  if (.Platform$OS.type == "windows") return(1L)
  k <- parallel::detectCores(); if (is.na(k)) 1L else max(1L, k - 2L)
}
.keep_seed <- function() if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else { runif(1); get(".Random.seed", globalenv()) }
