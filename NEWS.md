# metasurv (development version)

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
