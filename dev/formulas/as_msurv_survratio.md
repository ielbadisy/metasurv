# Fixed-time survival ratio constructor: `as_msurv_survratio()`

## Estimand

At a fixed time point `t*`, the estimand is

`R_i(t*) = S_treatment,i(t*) / S_control,i(t*)`.

## Standardized analysis scale

The analysis scale is the log ratio:

- `y_i = log(R_i(t*))`
- `v_i = se_i^2`

If only a confidence interval is reported,

- `se_i = (log(U_i) - log(L_i)) / (2 z_(1 - alpha / 2))`

## Constraints

- Ratios and interval limits must be strictly positive.
- The fixed time point `t*` must be explicit and compatible across studies for
  direct pooling.
