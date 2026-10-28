# Generic inverse-variance engine: `msurv_meta()`

## Purpose

Pool standardized study-level effects using fixed-effect and random-effects
 inverse-variance meta-analysis.

## Observed study-level input

For study `i`, let

- `y_i` be the standardized effect estimate on the analysis scale
- `v_i` be its within-study variance

The engine assumes `y_i` and `v_i` are already compatible with the chosen
survival estimand.

## Fixed-effect model

Assume

`y_i ~ N(theta, v_i)`.

Weights:

`w_i = 1 / v_i`.

Estimator:

`theta_hat_FE = sum(w_i y_i) / sum(w_i)`.

Variance:

`Var(theta_hat_FE) = 1 / sum(w_i)`.

## Random-effects model

Assume

- `y_i ~ N(theta_i, v_i)`
- `theta_i ~ N(mu, tau^2)`

Random-effects weights:

`w_i* = 1 / (v_i + tau^2)`.

Estimator:

`mu_hat_RE = sum(w_i* y_i) / sum(w_i*)`.

Standard Wald variance:

`Var(mu_hat_RE) = 1 / sum(w_i*)`.

## Heterogeneity

Define Cochran's `Q` using fixed-effect weights:

`Q = sum(w_i (y_i - theta_hat_FE)^2)`.

With `df = k - 1`, report

- `I^2 = max((Q - df) / Q, 0) * 100`
- `H^2 = max(Q / df, 1)`

## tau^2 estimators

Implemented:

- DerSimonian-Laird
- Paule-Mandel
- REML via direct optimization of the restricted log-likelihood

The Paule-Mandel estimator solves `Q(tau^2) = k - 1` under random-effects
weights. The REML estimator minimizes the restricted negative log-likelihood.

## Confidence intervals

- Fixed-effect uses Wald intervals.
- Random-effects uses Wald intervals by default.
- If `hakn = TRUE` and `k > 1`, use a Hartung-Knapp interval with
  `t_(k-1, 1-alpha/2)` critical values and scale estimate
  `q = sum(w_i* (y_i - mu_hat_RE)^2) / (k - 1)`.

By default, the modified Hartung-Knapp safeguard replaces this standard error
with the conventional random-effects standard error when the former is smaller.

## Prediction intervals

For random-effects models with at least two studies, report a prediction
interval for the study-specific true effect:

`mu_hat_RE +- c_alpha sqrt(tau^2 + Var(mu_hat_RE))`

where `Var(mu_hat_RE)` is represented by the fitted random-effects variance.

Implemented critical values:

- if `hakn = TRUE` and `k > 2`, use a Higgins-Thompson-Spiegelhalter style
  `t_(k-2, 1-alpha/2)` critical value
- if `hakn = TRUE` and `k = 2`, use `t_(k-1, 1-alpha/2)` because `k-2` would be
  degenerate
- otherwise use the standard normal critical value

Prediction intervals are generated automatically only when `k >= 5`. Smaller
meta-analyses require an explicit override because the heterogeneity estimate
and the resulting interval are particularly unstable.

## Assumptions

- Study-level estimates are approximately normal on the analysis scale.
- Within-study variances are known well enough for inverse-variance weighting.
- Study estimates refer to compatible survival estimands.
- Study estimates are independent; repeated studies or shared controls require
  a multivariate sampling covariance model.

## Numerical notes

- Variances and standard errors must be strictly positive.
- `tau^2` is truncated below at zero.
- Heterogeneity summaries are undefined for `k = 1`.
- Prediction intervals are only reported for random-effects fits with at least
  two studies.
