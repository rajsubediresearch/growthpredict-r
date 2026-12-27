# Three rolling 20-week windows, 4 weeks ahead, negative binomial likelihood.
.here <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)); source(file.path(dirname(.here), "..", "load.R"))
set.seed(1)
fc <- Run_Forecasting_GrowthModels(1, 3, 20, 4,
        options = options_forecast(flag1 = GRM, method1 = 3, B = 300))
plot_window(fc, window = 1)
print(fc$performance)
print(summary_by_horizon(fc))                         # averages over the windows, against the flat baseline
