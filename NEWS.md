# Changes

## 0.3.2 (1 Jan 2027)

Follows GrowthPredict 1.2.7.

- Windows where every observation used in the fit is zero are left out and marked FAIL. Before, they gave a flat forecast and a meaningless AICc.
  The same holds for an exact least-squares fit and for a shape `a` of zero.
- The generalized Richards model also starts from the best GLM and Richards fits, so it cannot fit worse than either. Before, 5 of 396 test fits did.
  Rerun GRM analyses; the other models do not change.

## 0.3.1 (1 Jan 2027)

Follows GrowthPredict 1.2.6. Results do not change.

- `fit_growth()` with your own `LB` and `UB` now stops if a parameter that the model or method does not use can vary. Such a parameter was counted
  in AICc. `run_growth()` sets the bounds itself and was not affected.

## 0.3.0 (31 Dec 2026)

Follows GrowthPredict 1.2.5. The best fits, intervals and forecasts of 105 test runs are identical to 0.2.1.

- New table `run$bootstrap` with a status for every window.
- Failed bootstrap refits are tried up to three times (1, 5 and 10 starts) on the same data. `bootstrapMinAcceptance` sets how many may fail (default none).
- A window without a reliable fit is left out with a warning. Before, it stopped the whole run.
- Count likelihoods: a fit must be within 0.01 of the best log-likelihood found (before, 1e-4 relative).
- A better fit found with wider bounds for `r` that did not converge now marks the window as failed.

## 0.2.1 (27 Dec 2026)

First public version.
