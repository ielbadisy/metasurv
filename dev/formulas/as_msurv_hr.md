# Hazard-ratio constructor: `as_msurv_hr()`

## Purpose

Normalize published hazard-ratio summaries into a standardized data frame for
downstream inverse-variance meta-analysis on the log-hazard-ratio scale.

## Estimand

For study `i`, the target estimand is the log hazard ratio

`y_i = log(HR_i)`.

The constructor does not pool studies. It only maps reported study summaries to
the analysis-scale estimate `y_i` and its within-study variance `v_i`.

## Supported observed inputs

### Direct analysis-scale input

If a study reports

- `log_hr_i`
- `se_i`

then the standardized outputs are

- `y_i = log_hr_i`
- `v_i = se_i^2`

This path takes precedence when both direct and confidence-interval inputs are
present.

### Hazard-ratio plus confidence interval

If a study reports

- `HR_i`
- lower confidence limit `L_i`
- upper confidence limit `U_i`

for a two-sided confidence level `1 - alpha`, then

- `y_i = log(HR_i)`
- `se_i = (log(U_i) - log(L_i)) / (2 z_(1 - alpha / 2))`
- `v_i = se_i^2`

This relies on the usual large-sample normal approximation on the
log-hazard-ratio scale.

### Log-rank observed-minus-expected and variance

With signed log-rank statistic `O_i - E_i` and variance `V_i`,

- `y_i = (O_i - E_i) / V_i`
- `se_i = 1 / sqrt(V_i)`.

A signed standard-normal log-rank statistic `z_i` with known `V_i` gives
`y_i = z_i / sqrt(V_i)`. When only a two-sided p-value, total events, allocation
ratio `r`, and effect sign are available, the explicitly labelled approximation
uses `V_i = events_i r / (1+r)^2` and the corresponding signed normal quantile.
This last route is less reliable than reported HR, O-E/V, or a known variance.

## Assumptions

- Reported confidence limits are symmetric on the log scale.
- The direct standard error, when supplied, is the standard error of `log(HR)`,
  not the standard error of `HR`.
- Reported hazard ratios and confidence limits are finite and strictly positive.
- Confidence intervals are coherent: `L_i < HR_i < U_i`.

## Edge cases and numerical stability

- Reject partial rows rather than guessing the intended input mode.
- Reject non-positive or non-finite hazard-ratio quantities because `log()`
  would be undefined or unstable.
- Reject non-positive direct standard errors.
- Keep internal calculations on the log scale to avoid asymmetric natural-scale
  arithmetic.

## References

- Parmar, M. K. B., Torri, V., & Stewart, L. (1998). Extracting summary
  statistics to perform meta-analyses of the published literature for survival
  endpoints. *Statistics in Medicine*, 17(24), 2815-2834.
- Tierney, J. F., Stewart, L. A., Ghersi, D., Burdett, S., & Sydes, M. R.
  (2007). Practical methods for incorporating summary time-to-event data into
  meta-analysis. *Trials*, 8, 16.
