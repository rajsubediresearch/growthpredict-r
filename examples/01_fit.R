# Fit the GLM to 20 weeks of U.S. mpox cases, with bootstrap intervals.
.here <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)); source(file.path(dirname(.here), "..", "load.R"))
set.seed(1)
fit <- Run_Fit_GrowthModels(1, 1, 20)                 # B = 300 refits
plot_window(fit)
print(fit$calibration)
