# Runners: fit, parametric bootstrap, forecast and scores over rolling windows.

options_fit <- function(...) {
  o <- list(cadfilename1 = "Most_Recent_Timeseries_US-CDC", caddisease = "Mpox",
            datatype = "cases", method1 = 0, dist1 = 0, numstartpoints = 10, B = 300,
            flag1 = GLM, fixI0 = 1, forecastingperiod = 0,
            windowsize1 = 20, tstart1 = 1, tend1 = 1, rBounds = NULL, baselineWindow = 1,
            bootstrapMinAcceptance = 1, bootstrapReviewThreshold = 0.99)
  new <- list(...)
  bad <- setdiff(names(new), names(o))
  if (length(bad)) stop("Unknown option: ", paste(bad, collapse = ", "))
  o[names(new)] <- new
  .check_policy(o)
  if (o$method1 != 0) o$dist1 <- o$method1  # noise follows the likelihood
  o
}
options_forecast <- function(...) {
  a <- list(...)
  if (is.null(a$forecastingperiod)) a$forecastingperiod <- 4
  do.call(options_fit, a)
}

load_timeseries <- function(name, input_dir = "input") {
  if (!grepl("\\.txt$", name, ignore.case = TRUE)) name <- paste0(name, ".txt")
  path <- c(file.path(input_dir, name), file.path(GP_HOME, "input", name)); path <- path[file.exists(path)]
  if (!length(path)) stop("File not found: ", name)
  path <- path[1]
  d <- as.matrix(read.table(path, header = FALSE)[, 1:2])
  dimnames(d) <- list(NULL, c("time", "incidence"))
  if (any(abs(diff(d[, 1]) - 1) > 1e-9)) stop("Time must increase in steps of 1.")
  if (grepl("^cumulative", name, ignore.case = TRUE)) d[, 2] <- c(d[1, 2], diff(d[, 2]))
  d
}

# One window: best fit, bootstrap refits, noisy trajectories, scores
.run_window <- function(data, i, o, cores) {
  n <- o$windowsize1; h <- o$forecastingperiod
  rows <- i:(i + n - 1)
  data1 <- data[rows, , drop = FALSE]
  if (o$fixI0 == 1 && data1[1, 2] == 0) {
    warning("Window ", i, ": first observation is zero, replaced by 0.01 for the fit.", call. = FALSE)
    data1[1, 2] <- 0.01
  }
  check <- function(boot, fit, why = NULL) .check_bootstrap(i, boot, fit, o$B, o$bootstrapMinAcceptance, o$bootstrapReviewThreshold, why)
  if (all(data[if (o$fixI0 == 1) rows[-1] else rows, 2] == 0)) check(list(), NULL, "All observations used in the fit are zero.")
  fit <- tryCatch(fit_growth(data1, o$flag1, o$method1, o$fixI0 == 1, o$numstartpoints, h, rBounds = o$rBounds),
                  no_fit = function(e) check(list(), NULL, conditionMessage(e)))
  if (!fit$converged) check(list(), fit, "The fit to the data did not converge.")
  if (o$flag1 %in% c(2, 4) && fit$P[["a"]] == 0) check(list(), fit, "The shape a is zero, so the curve is not defined.")
  if (o$method1 == 0 && fit$fval == 0) check(list(), fit, "The fit is exact, so its error variance and AICc are not defined.")
  cond <- fit$conditioned; y <- data1[, 2]
  aicc <- growth_aicc(fit$fval, n, fit$nfree, o$method1, cond)

  # Noise model of the bootstrap
  dist1 <- o$dist1; f1 <- 1; d <- 1
  if (o$method1 == 0) {
    if (dist1 == 0) {
      df <- n - cond - fit$nfree
      f1 <- sqrt(sum((fit$fitcurve - y)^2) / df)
    } else if (dist1 == 2) {
      f1 <- pearson_dispersion(y, fit$fitcurve, fit$nfree, cond)
      if (is.na(f1) || f1 <= 1) { dist1 <- 1; f1 <- 1 }   # not over-dispersed
    } else if (dist1 != 1) stop("With least squares use dist1 = 0, 1 or 2.")
  } else { f1 <- fit$P[["alpha"]]; d <- fit$P[["d"]] }

  M <- o$B
  seeds <- sample.int(.Machine$integer.max, M)  # one per refit: same result for any `cores`
  one <- function(j) tryCatch({
    set.seed(seeds[j])
    b <- cbind(data1[, 1], add_noise(fit$fitcurve, 1, dist1, f1, d, cond)[, 1])
    .refit(function(k, step, maxit) fit_growth(b, o$flag1, o$method1, cond, k, h, seed = fit$P, LB = fit$LB, UB = fit$UB, step = step, maxit = maxit),
           function(r) list(P = r$P, curve = r$curve, noisy = add_noise(r$curve, 20, dist1, if (o$method1 == 0) f1 else r$P[["alpha"]],
                                                                        if (o$method1 == 0) 1 else r$P[["d"]], cond)))
  }, error = conditionMessage)
  old <- .Random.seed; boot <- .par_lapply(seq_len(M), one, cores); assign(".Random.seed", old, envir = globalenv())
  audit <- check(boot, fit); boot <- boot[vapply(boot, is.list, NA)]        # only accepted refits are used from here on

  Pb <- do.call(rbind, lapply(boot, `[[`, "P"))
  draws <- do.call(cbind, lapply(boot, `[[`, "noisy"))
  CI <- t(apply(Pb, 2, quantile, probs = c(0.025, 0.975), type = 5, names = FALSE))
  params <- data.frame(window = i, parameter = PARAM_NAMES, estimate = unname(fit$P),
                       lower = CI[, 1], upper = CI[, 2], estimated = fit$UB > fit$LB,
                       atBound = fit$atLB | fit$atUB,
                       CI_logwidth = ifelse(CI[, 1] > 0, log10(CI[, 2] / CI[, 1]), NA), row.names = NULL)

  yy <- data[, 2][i - 1 + seq_len(n + h)]       # NA where not observed yet
  s <- point_scores(draws, yy); base <- NULL
  if (h > 0) {
    bd <- baseline_forecast(y, h, 200, o$baselineWindow)
    if (all(is.finite(bd))) base <- point_scores(bd, yy)
  }
  Q <- row_quantiles(draws, QUANTILE_LEVELS)
  colnames(Q) <- paste0("q", QUANTILE_LEVELS)
  forecast <- data.frame(window = i, time = data1[1, 1] + seq_len(n + h) - 1,
                         period = rep(c("calibration", "forecast"), c(n, h)),
                         observed = yy, model = fit$curve, Q, check.names = FALSE)
  list(window = i, fit = fit, bootstrap = audit, AICc = aicc, params = params, Pboot = Pb,
       curves = do.call(cbind, lapply(boot, `[[`, "curve")), draws = draws, forecast = forecast, data1 = data1, prior = sum(data[seq_len(i - 1), 2]),
       calibration = summarise_scores(s[1:n, ]),
       performance = if (h > 0) data.frame(window = i, scores_by_horizon(s[n + seq_len(h), ], if (!is.null(base)) base[n + seq_len(h), ])))
}

run_growth <- function(o, input_dir = "input", output_dir = "output", cores = default_cores(),
                       plot = TRUE, verbose = TRUE) {
  if (!exists(".Random.seed", envir = globalenv())) runif(1)
  data <- load_timeseries(o$cadfilename1, input_dir)
  last <- nrow(data) - o$windowsize1 + 1
  if (o$tstart1 > last) stop("The first window does not fit in the ", nrow(data), " rows of data.")
  windows <- o$tstart1:min(o$tend1, last)
  if (anyNA(data[min(windows):(max(windows) + o$windowsize1 - 1), 2]))
    stop("Missing observations in a calibration window.")
  t0 <- proc.time()[["elapsed"]]; .growth_symbols()
  X <- .each_window(windows, function(i) {
    w <- .run_window(data, i, o, cores)
    if (verbose) {
      cat(sprintf("\n%s, window %d (rows %d-%d), AICc %.2f, bootstrap %s (%d/%d)\n", model_name(o$flag1), i, i,
                  i + o$windowsize1 - 1, w$AICc[["AICc"]], w$bootstrap$status, w$bootstrap$accepted, w$bootstrap$requested))
      print(transform(w$params[w$params$estimated, c("parameter", "estimate", "lower", "upper")],
                      estimate = signif(estimate, 5), lower = signif(lower, 5), upper = signif(upper, 5)),
            row.names = FALSE)
    }
    w
  })
  res <- X$windows; windows <- vapply(res, `[[`, 0, "window")
  tag <- sprintf("%s-%s-method-%d-dist-%d-cal-%d-h-%d-%s", model_name(o$flag1),
                 if (o$fixI0 == 1) "fixI0" else "freeI0", o$method1, o$dist1, o$windowsize1,
                 o$forecastingperiod, sub("\\.txt$", "", o$cadfilename1))
  if (!is.null(output_dir)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    write.csv(X$bootstrap, file.path(output_dir, paste0("bootstrap-diagnostics-", tag, ".csv")), row.names = FALSE)
  }
  if (!length(res)) .no_window(X$bootstrap)
  bind <- function(k) do.call(rbind, lapply(res, `[[`, k))
  out <- list(options = o, windows = res, bootstrap = X$bootstrap, params = bind("params"), forecast = bind("forecast"),
              performance = bind("performance"),
              calibration = data.frame(window = windows, bind("calibration")),
              AICc = data.frame(window = windows, bind("AICc")),
              seconds = proc.time()[["elapsed"]] - t0)
  if (!is.null(output_dir)) {
    for (k in c("params", "forecast", "calibration", "AICc", if (o$forecastingperiod > 0) "performance"))
      write.csv(out[[k]], file.path(output_dir, paste0(k, "-", tag, ".csv")), row.names = FALSE)
    if (plot) {
      pdf(file.path(output_dir, paste0("plots-", tag, ".pdf")), width = 10, height = 7)
      tryCatch(for (w in res) plot_window(out, w$window), finally = dev.off())
    }
  }
  if (verbose) cat(sprintf("\n%.1f s on %d core(s)\n", out$seconds, cores))
  invisible(out)
}

# Same call pattern as the toolbox. NULL arguments keep the value in `options`.
.with <- function(o, tstart1, tend1, windowsize1, h = NULL) {
  if (is.function(o)) o <- o()
  if (!is.null(tstart1)) o$tstart1 <- tstart1
  if (!is.null(tend1)) o$tend1 <- tend1
  if (!is.null(windowsize1)) o$windowsize1 <- windowsize1
  if (!is.null(h)) o$forecastingperiod <- h
  o
}
Run_Fit_GrowthModels <- function(tstart1 = NULL, tend1 = NULL, windowsize1 = NULL,
                                 options = options_fit, ...)
  run_growth(.with(options, tstart1, tend1, windowsize1, 0), ...)

Run_Forecasting_GrowthModels <- function(tstart1 = NULL, tend1 = NULL, windowsize1 = NULL,
                                         forecastingperiod = NULL, options = options_forecast, ...)
  run_growth(.with(options, tstart1, tend1, windowsize1, forecastingperiod), ...)
.default_cores <- default_cores   # name used by earlier scripts
