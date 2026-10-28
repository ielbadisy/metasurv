# Median survival constructor: `as_msurv_median()`

## Estimand

The implemented median-survival endpoint is the median survival time
difference:

`Delta_i = Median_treatment,i - Median_control,i`.

## Standardized analysis scale

This measure is analyzed directly on the raw time-difference scale:

- `y_i = Delta_i`
- `v_i = se_i^2`

If only a confidence interval `[L_i, U_i]` is reported,

- `se_i = (U_i - L_i) / (2 z_(1 - alpha / 2))`

## Limitation

Median survival is often less stable than RMST under heavy censoring or
crossing hazards. The package therefore treats this endpoint as a direct-input
contrast only and does not attempt to reconstruct it from other reported
quantities.
