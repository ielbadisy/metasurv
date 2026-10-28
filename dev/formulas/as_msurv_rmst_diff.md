# RMST difference constructor: `as_msurv_rmst_diff()`

## Estimand

For study `i`, the estimand is the restricted mean survival time difference

`Delta_i = RMST_treatment,i - RMST_control,i`

at a common truncation time `tau`.

## Standardized analysis scale

This measure is analyzed on the raw difference scale:

- `y_i = Delta_i`
- `v_i = se_i^2`

If a two-sided confidence interval `[L_i, U_i]` is reported at level
`1 - alpha`, then

- `se_i = (U_i - L_i) / (2 z_(1 - alpha / 2))`

## Compatibility requirement

RMST differences are only directly comparable if studies target the same
truncation time `tau`. The front-end fitting wrappers therefore check `tau`
compatibility and stop unless the user explicitly overrides that protection.
