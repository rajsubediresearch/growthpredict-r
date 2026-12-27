# Same window, all seven models, ranked by AICc. B is small: AICc needs no bootstrap.
.here <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)); source(file.path(dirname(.here), "..", "load.R"))
tab <- do.call(rbind, lapply(-1:5, function(f) {
  set.seed(1)
  x <- Run_Fit_GrowthModels(1, 1, 20, options = options_fit(flag1 = f, method1 = 3, B = 10),
                            output_dir = NULL, verbose = FALSE)
  data.frame(model = model_name(f), AICc = x$AICc$AICc, WIS = x$calibration$WIS)
}))
print(tab[order(tab$AICc), ], row.names = FALSE)
