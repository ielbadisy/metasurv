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
- `survival` moved to Imports.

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
