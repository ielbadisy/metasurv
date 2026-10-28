# Generic inverse-variance engine: `metasurv()`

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

With `df = k - 1` and the typical within-study variance
`s^2 = df / (sum(w_i) - sum(w_i^2) / sum(w_i))` (Higgins and Thompson 2002),
report

- `I^2 = 100 tau^2 / (tau^2 + s^2)`
- `H^2 = 1 + tau^2 / s^2`

using the model's `tau^2` (DL for a fixed-effect fit). With DL this equals
`max((Q - df) / Q, 0)`. The Q-profile interval for `tau^2` (Viechtbauer 2007)
is mapped to I^2 with the same formula.

## tau^2 estimators

Implemented:

- DerSimonian-Laird
- Paule-Mandel
- REML via direct optimization of the restricted log-likelihood

The Paule-Mandel estimator solves `Q(tau^2) = k - 1` under random-effects
weights. The REML estimator minimizes the restricted negative log-likelihood
and returns exactly 0 when the boundary is the minimum. PM, REML and the
Q-profile interval are solved on data divided by the mean within-study
variance, so tolerances are relative; `tau^2` is then scaled back.

## Confidence intervals

- Fixed-effect uses Wald intervals.
- Random-effects uses Wald intervals by default.
- If `hakn = TRUE` and `k > 1`, use a Hartung-Knapp interval with
  `t_(k-1, 1-alpha/2)` critical values and scale estimate
  `q = sum(w_i* (y_i - mu_hat_RE)^2) / (k - 1)`.

By default, the modified Hartung-Knapp safeguard replaces this standard error
with the conventional random-effects standard error when the former is smaller.

## Prediction intervals

For random-effects models with at least three studies, the prediction
interval for the true effect in a new study is (Higgins, Thompson and
Spiegelhalter 2009)

`mu_hat_RE +- t_(k-2, 1-alpha/2) sqrt(tau^2 + 1 / sum(w_i*))`

with the conventional variance `1 / sum(w_i*)` of the pooled mean, whatever
interval (Wald or Hartung-Knapp) is used for the mean itself.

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
  three studies.
