# Reproduction number and doubling times from a fitted curve, with bootstrap intervals.
.here <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)); source(file.path(dirname(.here), "..", "load.R"))
set.seed(1)
fit <- Run_Fit_GrowthModels(1, 1, 20, options = options_fit(flag1 = GRM, method1 = 3))
dir.create("output", showWarnings = FALSE)
pdf("output/Rt.pdf", 8, 5); x <- plot_Rt(fit, gi = options_Rt_mpox()); dev.off()
print(x, digits = 3)
print(doubling_window(fit), digits = 3)
