# Fixed-time survival difference constructor: `as_msurv_survdiff()`

## Estimand

At a fixed time point `t*`, the estimand is

`Delta_i(t*) = S_treatment,i(t*) - S_control,i(t*)`.

## Standardized analysis scale

This measure is analyzed on the raw difference scale:

- `y_i = Delta_i(t*)`
- `v_i = se_i^2`

If only a confidence interval is reported,

- `se_i = (U_i - L_i) / (2 z_(1 - alpha / 2))`

## Constraints

- Survival differences must lie in `[-1, 1]`.
- The fixed time point `t*` must be explicitly supplied.
- Studies should not be pooled across incompatible time points unless the user
  explicitly overrides the compatibility guard.
