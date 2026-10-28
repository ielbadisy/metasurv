# RMST ratio constructor: `as_msurv_rmst_ratio()`

## Estimand

For study `i`, the estimand is the ratio

`R_i = RMST_treatment,i / RMST_control,i`

at truncation time `tau`.

## Standardized analysis scale

The analysis scale is the log ratio:

- `y_i = log(R_i)`
- `v_i = se_i^2`

From a confidence interval `[L_i, U_i]` for `R_i`,

- `se_i = (log(U_i) - log(L_i)) / (2 z_(1 - alpha / 2))`

## Assumptions

- Reported ratios and interval limits are strictly positive.
- Reported intervals are approximately symmetric on the log scale.
- RMST truncation times must be compatible across studies for direct pooling.
