# growthpredict-r

R version of the core of the [GrowthPredict toolbox](https://github.com/gchowell/GrowthPredict-Toolbox) (Chowell and colleagues).
Version 0.3.1 ([changes](NEWS.md)), still being tested. The fitting runs in C. No R packages are needed, only a C compiler (on a Mac, `xcode-select --install`).

## Start

```bash
git clone https://github.com/rajsubediresearch/growthpredict-r
cd growthpredict-r
Rscript tests/run_tests.R
Rscript examples/01_fit.R
Rscript examples/02_forecast.R
Rscript examples/03_compare_models.R
Rscript examples/04_reproduction_number.R
```

```r
source("growthpredict-r/load.R")       # any path
set.seed(1)
fc <- Run_Forecasting_GrowthModels(1, 3, 20, 4, options = options_forecast(flag1 = GRM, method1 = 3))
plot_window(fc, window = 1)
summary_by_horizon(fc)
```

Your own data: a two-column text file without a header (time 0, 1, 2, ... and incidence) in `input/`, then
`options_fit(cadfilename1 = "myfile")`. Tables and plots go to `output/`. Bootstrap refits use all cores but two (`cores = 1` turns that off).

| Option | Values |
| --- | --- |
| `flag1` | `EXP`, `GGM`, `GLM`, `GRM`, `LM`, `RICH`, `GOM` (same codes as the toolbox, -1 to 5) |
| `method1` | 0 least squares, 1 Poisson, 3/4/5 negative binomial |
| `dist1` | with least squares: 0 normal, 1 Poisson, 2 negative binomial from the residuals |
| `fixI0` | 1 fixes the initial value to the first point, 0 estimates it |
| `baselineWindow` | flat baseline: mean of the last 1 (default), 7, ... points |
| `B`, `numstartpoints`, `windowsize1`, `tstart1`, `tend1`, `forecastingperiod`, `rBounds` | as in the toolbox |
| `bootstrapMinAcceptance` | 1 (default, as in the toolbox): one failed bootstrap refit means no results for that window. 0.95 allows 5% to fail |

Bounds are set from the data. `get_Rt`, `Rt_window`, `plot_Rt`, `doubling_times` and `doubling_window` give reproduction numbers and doubling times.

## Is the fit reliable?

`run$bootstrap` (also saved as `bootstrap-diagnostics-*.csv`) has one row per window. `status` is `PASS`, `PASS WITH WARNING`, `REVIEW` or `FAIL`.
A failed refit is tried up to three times on the same simulated data. A window with status `FAIL` is left out, the other windows continue.
`start_agreement` is the share of converged starts that reached the best fit. If it is low, use a larger `numstartpoints`.

## Checks against the Python version (commit dea620d, 1.2.4)

- mpox: 70 fits (7 models, 5 methods, initial value fixed or estimated). Cholera and COVID-19: 72 more fits. R was never worse beyond rounding.
- The New York example of version 1.2.5 gives the same likelihood (178.94).
- Rt, doubling times and the baseline agree to about 1e-7.

Differences: a different optimizer and random numbers, and `fval` for count likelihoods includes the log(y!) constant.

## Credit

Raj Kumar Subedi. This is an independent R implementation, not an official release of the original toolbox. Please cite the original work:

> Chowell G, Bleichrodt A, Dahal S, Tariq A, Roosa K, Hyman JM, Luo R. GrowthPredict: A toolbox and tutorial-based primer for fitting and
> forecasting growth trajectories using phenomenological growth models. *Scientific Reports* 2024;14:1630. doi:10.1038/s41598-024-51852-8

Original toolbox (MATLAB and Python): <https://github.com/gchowell/GrowthPredict-Toolbox>. The data in `input/` come from it.
License: GPL-3.0, as the original.
