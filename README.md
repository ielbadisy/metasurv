# metasurv <img src="man/figures/logo.png" align="right" height="139" alt="metasurv hex logo: a bunch of dates" />

`metasurv` provides estimand-aware aggregate-data meta-analysis for published
time-to-event outcomes. Its purpose is not to replace general meta-analysis
software. It adds a survival-specific data contract, published-HR
reconstruction, arm-level contrast construction, and safeguards against
incompatible or dependent effects.

## Installation

```r
# install.packages("remotes")
remotes::install_github("ielbadisy/metasurv")
```

## What it pools

- Hazard ratios
- RMST differences and ratios at a common truncation time
- Fixed-time survival differences and ratios at a common time point

Median-survival pooling is not supported. Use the dedicated `metamedian`
package because inference from median confidence intervals depends on how those
intervals were constructed and on effective sample size.

Use individual data, or data rebuilt from published Kaplan-Meier curves with
`reconstructkm()`, for:

- `ipdcontrast()`: one contrast per study;
- `metacurve()`: the pooled RMST or survival difference over a range of horizons;
- `survcurve()`: a pooled survival curve for each arm (Combescure et al., 2014).
  It describes absolute survival and does not compare the arms.

## Safety contract

Every constructor records:

- outcome and analysis population;
- experimental and comparator labels;
- effect direction and adjustment status;
- time unit for time-indexed estimands; and
- study, comparison, shared-control, and effect identifiers.

The fitting wrappers reject mixed outcomes, populations, adjustment status,
time units, RMST horizons, fixed-time horizons, repeated studies, and shared
controls unless an explicit override is supplied. Unspecified metadata is
retained as a visible warning in the fitted object.

## Hazard-ratio reconstruction

```r
library(metasurv)

# Reported HR and CI
reported <- eshr(
  hr = 0.76, lower = 0.61, upper = 0.95,
  outcome = "overall survival"
)

# Log-rank observed-minus-expected and variance
logrank <- eshr(
  oe = -5, v = 25,
  outcome = "overall survival"
)
```

The latter uses `log(HR) = (O-E)/V` and `SE = 1/sqrt(V)`. Signed log-rank
statistics and an explicitly labelled p-value/event-count approximation are
also supported.

## Fitting

```r
fit <- metahr(
  hr = c(0.72, 0.91, 0.64, 1.05, 0.83),
  lower = c(0.55, 0.78, 0.44, 0.85, 0.68),
  upper = c(0.94, 1.06, 0.93, 1.30, 1.01),
  study = paste("Trial", LETTERS[1:5]),
  outcome = "overall survival",
  experimental = "active treatment",
  comparator = "control",
  population = "intention-to-treat",
  adjusted = FALSE
)

summary(fit)
confint(fit, level = 0.90, transf = TRUE)
predict(fit, transf = TRUE)
influence(fit)
metasurvsens(fit)
```

The default is REML random effects with a modified Hartung-Knapp interval.
Fixed-effect and combined reporting remain available. A fixed-effect analysis
should be selected only when a common-effect assumption is scientifically
justified before inspecting results. Prediction intervals are suppressed by
default with fewer than five studies; `prediction = "always"` is an explicit
sensitivity override.

With fewer than five studies, the package warns that heterogeneity is highly
uncertain, modified Hartung-Knapp inference may be strongly conservative, and
non-significance is not evidence of no effect. `metasurvsens()` compares
conventional Wald, Hartung-Knapp, and modified Hartung-Knapp intervals. If their
conclusions differ, inference should be described as unstable rather than
selecting the preferred result.

## Plots and diagnostics

```r
forest(fit)
funnel(fit)
baujat(fit)
radial(fit)
forest(leaveoneout(fit))
forest(cumulative(fit))
forest(subgroup(fit, c("early", "early", "early", "late", "late")))
eggertest(fit)
trimfill(fit)
```

`metareg()` fits meta-regressions and `bubble()` plots them. `msurvstyle()`
sets the style of the plots.

## Arm-level RMST input

```r
fit_rmst <- metarmstdiff(
  experimental_estimate = c(18.2, 17.1, 19.0, 18.4, 17.8),
  comparator_estimate = c(16.0, 15.8, 16.9, 16.5, 16.2),
  experimental_se = c(0.8, 0.9, 0.7, 0.8, 0.9),
  comparator_se = c(0.7, 0.8, 0.8, 0.7, 0.8),
  tau = 24,
  time_unit = "months",
  outcome = "overall survival",
  study = paste("Trial", LETTERS[1:5])
)
```

The arm-level variance is calculated as
`SE_E^2 + SE_C^2 - 2 Cov(E,C)`. Ratio constructors use the corresponding delta
method on the log scale.

## Validation

- Hand calculations for effect construction and pooling
- Numerical comparison with `metafor`, `meta`, `survRM2`, `survival` and
  `reconstructKM` (FE, DL, PM, REML, Hartung-Knapp and its modification,
  Q-profile intervals, I-squared, prediction intervals, RMST, Greenwood SE,
  Cox HR, Kaplan-Meier reconstruction), reported in
  `dev/validation/validation.Rmd`; these packages are not dependencies
- Published examples from Pignon et al. and Riley et al.
- A survival-data simulation covering PH/NPH, censoring, heterogeneity, small
  meta-analyses, null effects, and unequal information
- `R CMD check` and endpoint-contract unit tests

Validation programs are under `dev/validation/`.
