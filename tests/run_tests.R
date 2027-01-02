# Rscript tests/run_tests.R   (a few seconds)
.here <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)); source(file.path(dirname(.here), "..", "load.R"))
ok <- function(what, pass) { cat(if (pass) "ok    " else "FAIL  ", what, "\n", sep = ""); if (!pass) quit(status = 1) }
near <- function(x, y, tol) all(abs(x / y - 1) < tol)
d <- load_timeseries("Most_Recent_Timeseries_US-CDC")[1:20, ]

# The GLM/GRM solver reproduces the closed forms of its special cases
t <- 0:30; z <- c(0.4, 1, 0.5, 5000, 3)
ok("GRM with p = 1 equals Richards", near(growth_cumulative(z, t, GRM), growth_cumulative(z, t, RICH), 1e-8))
z[3] <- 1
ok("GLM with p = 1 equals logistic", near(growth_cumulative(z, t, GLM), growth_cumulative(z, t, LM), 1e-8))
z <- c(2, 0.7, 1, 1e9, 3)
ok("GLM with huge K is close to GGM", near(growth_cumulative(z, 0:10, GLM), growth_cumulative(z, 0:10, GGM), 1e-4))

# The models in C, used for fitting, equal the models in R
zc <- c(r = 1.2, p = 0.9, a = 0.6, K = 9000, I0 = 5, alpha = 0, d = 0)
for (f in -1:5) { zz <- zc; if (f == GOM) zz["a"] <- 0.2; if (f %in% c(EXP, GGM)) zz["r"] <- 0.3
  pb <- .problem(.growth_symbols(), zz, zz, zz, rep(FALSE, 7), 0:30, numeric(31), 0, 0, 5, model = list(flag = f))
  ok(paste(model_name(f), "in C equals R"), near(as.vector(.curve(pb, zz, 0:30)$curve), growth_incidence(zz, 0:30, f), 1e-6)) }

# Reference fits from the toolbox's Python version (commit dea620d), window 1-20, fixI0 = 1
ref <- list(list(GLM, 0, 317792.875, c(1.7296, 0.85267, 28545)), list(GRM, 0, 142705.382, c(0.91095, 1, 28855)),
            list(LM, 0, 4088544.64, c(0.63535, 1, 22297)), list(GOM, 0, 2717075.7, c(1.4738, 1, 1)),
            list(GLM, 3, NA, c(1.5314, 0.86777, 28258)), list(GRM, 4, NA, c(0.8428, 1, 28666)))
for (x in ref) {
  set.seed(1); f <- fit_growth(d, x[[1]], x[[2]])
  ok(sprintf("%s, method %d matches Python", model_name(x[[1]]), x[[2]]),
     f$converged && near(f$P[c("r", "p", "K")], x[[4]], 2e-3) && (is.na(x[[3]]) || near(f$fval, x[[3]], 1e-5)))
}

# Reproduction number, doubling times and baseline: values of the Python version
r <- get_Rt(d[, 1], d[, 2])
ok("Rt equals Python", near(r$Rt[c(300, 1000, 1900)], c(2.24904408, 1.29488788, 0.70466677), 1e-7))
ok("doubling times equal Python", near(doubling_times(d[, 2], 1, 50)$doubling_time[2:4], c(2.175, 1.24110738, 1.2314022), 1e-7))
ok("flat baseline equals Python", all(abs(baseline_forecast(d[, 2], 4)[21:22, 51] - c(558.85, 217.26)) < 1e-6))

# Same seed, same answer, whatever the number of cores
go <- function(k) { set.seed(5); Run_Fit_GrowthModels(1, 1, 20, options_fit(B = 12), cores = k, output_dir = NULL, verbose = FALSE)$params }
if (.Platform$OS.type != "windows") ok("1 core and 2 cores agree", identical(go(1), go(2)))

# Failed refits, forced: fit_growth is replaced by a version that fails in chosen refits
ok("bootstrap status", identical(vapply(c(300, 299, 297, 296, 285, 284, 0), bootstrap_status, "", 300),
                               c("PASS", "PASS WITH WARNING", "PASS WITH WARNING", "REVIEW", "REVIEW", "FAIL", "FAIL")))
.fit <- fit_growth
force_fail <- function(which, tries, ...) {
  n <- 0; last <- NULL; k <- 0
  fit_growth <<- function(data1, ..., LB = NULL) {
    r <- .fit(data1, ..., LB = LB); if (is.null(LB)) return(r)                    # the fit to the data
    if (identical(last, data1)) k <<- k + 1 else { n <<- n + 1; k <<- 1; last <<- data1 }
    if (n %in% which && k <= tries) r$converged <- FALSE; r
  }
  on.exit(fit_growth <<- .fit); set.seed(5)
  suppressWarnings(run_growth(options_forecast(B = 20, ...), cores = 1, output_dir = NULL, verbose = FALSE))
}
x <- force_fail(0, 0); y <- force_fail(3, 2)
ok("a refit is retried on the same data", y$bootstrap$recovered == 1 && y$bootstrap$status == "PASS" && near(y$windows[[1]]$Pboot[, "r"], x$windows[[1]]$Pboot[, "r"], 1e-4))
ok("one unresolved refit: no results (default)", inherits(try(force_fail(3, 3), silent = TRUE), "try-error"))
y <- force_fail(3, 3, bootstrapMinAcceptance = 0.95)
ok("one unresolved refit is left out if allowed", y$bootstrap$status == "REVIEW" && identical(y$windows[[1]]$Pboot, x$windows[[1]]$Pboot[-3, ]))
y <- force_fail(3, 3, tend1 = 2)
ok("a withheld window does not stop the others", identical(y$bootstrap$status, c("FAIL", "PASS")) && all(y$forecast$window == 2))
r <- vapply(1:3, function(k) { set.seed(k); f <- fit_growth(as.matrix(load_timeseries("curve-covid-nyc-cases"))[22:41, ], LM, 4); if (f$converged) f$fval else NA }, 0)
ok("New York example of GrowthPredict 1.2.5 (178.94)", all(abs(r - 178.94) < 0.005))
x <- as.matrix(load_timeseries("Most_Recent_Timeseries_US-CDC"))[1:12, 1:2]
ok("unused parameters cannot vary (GrowthPredict 1.2.6)", all(vapply(-1:5, function(m) {
  f <- fit_growth(x, m, 0, nstarts = 2); free <- f$UB > f$LB; U <- f$UB; U[!free & PARAM_NAMES != "I0"] <- 20
  inherits(try(fit_growth(x, m, 0, nstarts = 1, seed = f$P, LB = f$LB, UB = U), silent = TRUE), "try-error") &&
    fit_growth(x, m, 0, nstarts = 1, seed = f$P, LB = f$LB, UB = f$UB)$converged
}, NA)))
x <- cbind(0:29, c(4, 0, 2, 3, 2, 2, 2, 1, 1, 1, 1, 1, 79, 46, 63, 103, 185, 228, 276, 405, 530, 705, 1181, 2086, 2526, 2054, 2445, 3319, 4729, 4261))
ok("GRM never fits worse than GLM or Richards", all(vapply(1:6, function(s) { set.seed(s); f <- vapply(c(GRM, GLM, RICH), function(m) fit_growth(x, m, 1)$fval, 0); f[1] <= min(f[2:3]) + 0.01 }, NA)))
d <- tempfile(); dir.create(d); write.table(cbind(0:29, c(rep(0, 18), 2, 5, 9, 15, 20, 18, 14, 9, 5, 3, 2, 1)), file.path(d, "zeros.txt"), row.names = FALSE, col.names = FALSE)
set.seed(1); z <- suppressWarnings(run_growth(options_forecast(cadfilename1 = "zeros", flag1 = LM, method1 = 1, dist1 = 1, B = 10, windowsize1 = 16, tstart1 = 1, tend1 = 10), input_dir = d, output_dir = NULL, cores = 1, verbose = FALSE))
ok("windows with only zeros are left out (GrowthPredict 1.2.7)", identical(z$bootstrap$status == "FAIL", 1:10 <= 3) && grepl("zero", z$bootstrap$reason[1]) && all(is.finite(z$AICc$AICc)))
cat("All tests passed\n")
