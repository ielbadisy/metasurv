# metasurv (development version)

## Book fixes (0.1.0.9001)

- `forest()`, `funnel()`, `trimfill()`, `baujat()` and `radial()` no longer
  break metafor when metasurv is attached after it: each is a generic with a
  `.default` method that forwards other objects (for example `rma` fits) to
  the loaded metafor or meta generic, and the metasurv methods are also
  registered on metafor's and meta's generics, so the load order does not
  matter. `trimfill()`, `baujat()` and `radial()` are now S3 generics.
- Arguments `method_tau` and `adhoc_hakn` renamed to `methodtau` and
  `adhochakn` in `metasurv()`, `metahr()`, `metarmstdiff()`,
  `metarmstratio()`, `metasurvdiff()`, `metasurvratio()` and `metareg()`. The
  old spellings are still accepted with a deprecation warning.
- Example data renamed to `msurvhrexample`; `msurv_hr_example` is kept as a
  deprecated copy.
- New `predictiondf` argument (`"k-2"`, default, or `"k-1"`) for the
  prediction interval; the default `t(k - 2)` convention (Higgins et al.
  2009; IntHout et al. 2016) and its difference from metafor's `t(k - 1)` are
  documented in `?metasurv`.
- `reconstructkm()` documents why rare-event curves can lose a few percent of
  events (digitisation resolution, not the algorithm), with a regression test
  on an exact rare-event curve.

- Exported functions renamed to glued lowercase: `msurv_meta()` -> `metasurv()`;
  `as_msurv_*()` -> `eshr()`, `esrmstdiff()`, `esrmstratio()`, `essurvdiff()`,
  `essurvratio()`; `metasurv_*()` -> `metahr()`, `metarmstdiff()`,
  `metarmstratio()`, `metasurvdiff()`, `metasurvratio()`, `metasurvsens()`.
- Removed the deprecated median-survival functions.
- New `reconstructkm()`: Guyot et al. (2012) reconstruction of individual
  data from digitised Kaplan-Meier curves and risk tables, with cleaning of
  noisy digitised points.
- New `ipdcontrast()`: study-level HR, RMST difference and fixed-time survival
  difference from individual or reconstructed data, ready for `metahr()`,
  `metarmstdiff()` and `metasurvdiff()`. RMST and Greenwood SEs match
  `survRM2` and `survival::survfit()` exactly.
- New `commontau()`: largest truncation time estimable in every arm of every
  study.
- New `metareg()`: mixed-effects meta-regression on a formula or numeric
  moderators, with FE, DL, PM and REML tau-squared, Knapp-Hartung F test,
  residual heterogeneity, R-squared, `predict()` with prediction intervals,
  and a bubble plot (`bubble()`, also `plot()`).
- New sensitivity tools: `leaveoneout()`, `cumulative()` and `subgroup()`
  (with a between-subgroup Q test), each with a `forest()` method.
- New diagnostic plots: `baujat()` and `radial()` (Galbraith).
- New small-study tools: `eggertest()` (regression test, `lm` or `rma`
  form) and `trimfill()` (Duval and Tweedie L0 and R0) with a `funnel()`
  method that shows the filled studies.
- `funnel()` gains contour-enhanced shading (`contours`), pseudo confidence
  limits and study labels. Ratio-scale axes use thinned natural-scale ticks
  in all plots.
- REML tau-squared is refined by solving its score equation, which brings it
  in line with `metafor` to about 1e-11.
- `grDevices` (base R) added to Imports.
- New `msurvstyle()`: optional plot styling (colours, line width, text size,
  font family, confidence-interval format) with three themes, `"classic"`
  (default, unchanged look), `"colour"` (Okabe-Ito), and `"mono"`. Every plot
  takes a `style` argument; `options(metasurv.style = ...)` sets a session
  default. Existing colour arguments still override the style.
- `survival` moved to Imports and is the only non-base dependency. The forest
  plot is now drawn with base graphics; `meta` is no longer used. Comparison
  packages are no longer in Suggests: numerical comparisons live in
  `dev/validation/validation.Rmd`, outside the package.

## Correctness fixes

- `metahr()` and the other `meta*()` front-ends gain `ci_level`, the level of
  the reported study CIs. Previously `level` was used both for the pooled
  interval and to back-calculate study SEs, so `level = 0.9` gave wrong SEs.
- Study CI levels can differ by row. A CI bound equal to the estimate (from
  rounding) is accepted; clearly asymmetric CIs and unused inputs trigger
  warnings.
- Reversing `direction` on arm-level RMST or survival input is now an error
  (the arm columns already fix the orientation).
- Prediction intervals follow Higgins, Thompson and Spiegelhalter (2009): the
  conventional SE of the pooled mean with t on k - 2 df. Previously the
  Hartung-Knapp SE could enter the interval.
- I-squared and H-squared are computed from tau-squared and the typical
  within-study variance, consistently with their Q-profile intervals; with DL
  this equals (Q - df) / Q.
- PM and REML tau-squared and the Q-profile interval are scale invariant
  (previously absolute tolerances failed for effects on very small scales);
  REML returns exactly 0 at the boundary.
- `ipdcontrast(measure = "hr")` now returns the log HR in `estimate`, on the
  same scale as `se` and as `metahr(log_hr = , se = )`; the HR is in `hr`.
- `ipdcontrast()` matches named `tau` values to studies; a zero contrast SE
  gives `NA` with a warning. `commontau()` ignores missing times.
- `reconstructkm()`: the reported total of events is now reached whenever the
  last interval allows it (the step-8 adjustment was capped at the number at
  risk), and a warning is given when it cannot be reached. Risk-table times
  after the last digitised point are dropped with a warning.

# metasurv 0.1.0

- Added an estimand contract covering outcome, population, treatment direction,
  adjustment status, time unit, and study/comparison/effect identifiers.
- Added default rejection of repeated studies and shared-control effects.
- Added HR reconstruction from O-E/V, signed log-rank statistics, and an
  explicitly labelled p-value/event-count approximation.
- Added arm-level delta-method construction for RMST and fixed-time survival
  differences and ratios, including optional covariance.
- Changed the default model to REML random effects with modified
  Hartung-Knapp inference.
- Added Q-profile heterogeneity intervals, small-study prediction warnings, and
  leave-one-out `influence()` diagnostics.
- Suppressed prediction intervals by default below five studies and added an
  explicit override for sensitivity analyses.
- Added `metasurvsens()` to compare conventional, Hartung-Knapp, and
  modified Hartung-Knapp inference and warn when conclusions disagree.
- Fixed `confint()` so its `level` argument recalculates confidence and
  prediction intervals.
- Deprecated median-survival pooling pending specialized validated methods;
  users are directed to `metamedian`.
- Added published-example validation using Pignon and Riley datasets and a
  simulation framework for PH/NPH and censoring scenarios.
- Added a survival-estimand contract vignette and expanded methodological
  documentation.
