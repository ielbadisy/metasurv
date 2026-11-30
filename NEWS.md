# metasurv 0.1.2

- `print()` and `summary()` show tau2 and its interval with four decimals, like the other
  results. The calculations and stored values are unchanged.
- `plot()` of a `survcurve()` object is easier to read: outlined bands, thin solid trial lines
  behind the pooled curves, a different symbol for each arm and a light grid. New arguments
  `col` and `ylim`; the survival axis still runs from 0 to 1 by default.

# metasurv 0.1.1

## Statistical audit

- New `metacurve()` pools the RMST or survival difference from individual data at each
  horizon of a grid (default: 40 horizons up to `commontau()`), with the same model at every
  horizon; `plot()` draws the pooled curve with its pointwise confidence band (Wei et al.
  2015, Figures 3 and 5).
- New `survcurve()` pools the survival curve of each arm separately at chosen times, with the
  distribution-free method of Combescure et al. (2014), with the between-trial covariance of
  Jackson et al. (2010, checked against their equations), checked against
  `RISCA::survival.summary()`; `plot()` adds the trial estimates and numbers at risk. It
  describes absolute survival and gives no comparison of the arms. `?survcurve` reports its
  bias with many short intervals and its low coverage with few heterogeneous trials.
- `ipdcontrast()` (and so `metacurve()`) and `survcurve()` now stop when a study has more than
  two arms or a missing arm or study label. Before, `ipdcontrast()` and `metacurve()` merged
  every arm other than `experimental` into the comparator without warning.
- Fits now report the test of a zero pooled effect: `fit$fixed$test` and `fit$random$test`
  hold the statistic, its df (`Inf` for the Wald z test, `k - 1` for the Hartung-Knapp t
  test) and the two-sided p-value, matching `metafor::rma()` (`test = "z"`, `"knha"`,
  `"adhoc"`). `print()` and `summary()` show it; p-values below 0.0001 print as `< 0.0001`.
- `metarmstratio()` kept only the truncation-time warning and dropped the estimand-contract
  warnings (unspecified or allowed-incompatible fields). It now records both, like the other
  wrappers.
- `ipdcontrast()` accepts the status codings of `survival::Surv()` (0/1, `FALSE`/`TRUE`,
  1/2). With 1/2 coding the RMST and survival contrasts used to treat censored patients as
  events. Missing `time` or `status` is an error.
- `esrmstdiff()` and `esrmstratio()` reject an arm-level RMST larger than `tau`.
- `heterogeneity$tau2_method` names the estimator behind the reported tau2 (DerSimonian-Laird
  for `model = "fixed"`).
- `prediction = "always"` with fewer than three studies warns that no interval was computed.
  The small-k warning names the interval actually used.
- `trimfill(estimator = "R0")` counted the rightmost run of positive ranks wrongly when
  effects were tied (average ranks), which is common with rounded HRs, and could stop with
  an error. R0 now agrees with `metafor::trimfill()` (0 disagreements in 1,200 simulated
  sets of rounded HRs, against 100 before).
- `metareg()` on a fixed-effect fit inherited `hakn = TRUE` and reported Knapp-Hartung t
  tests. Fixed-effect meta-regression now uses Wald z and chi-squared tests, as in
  `metafor::rma(method = "EE")`, and reports `I2 = max(0, (QE - df) / QE)`. Its pseudo-`R2`
  is 0 rather than `NA` when the intercept-only `tau2` is 0.
- `eshr(hr =, se =)`, `esrmstratio(ratio =, se =)` and `essurvratio(ratio =, se =)` accept a
  natural-scale ratio with the SE of its log (no CI) and read it as the direct route.
- `reconstructkm()` warns when the digitised drops leave fewer patients at risk than the
  published risk table, instead of silently continuing from the smaller number.
- The help page of every function has an example, and the README and the getting-started
  vignette show `metacurve()` and `survcurve()`. `predict()` on a fit now prints the interval
  and its method instead of a raw list; the returned object is unchanged.
- `bubble(studlab = TRUE)` draws the study labels above the bubbles instead of over them.
- New simulation study `dev/validation/simulations/sim_full.R` (96 scenarios, 1000
  meta-analyses each): every endpoint and HR extraction route, three tau2 estimators and
  three interval methods.

## Forest plot polish

- `forest()` places spare vertical space below the figure instead of above the header, keeps
  a right margin after the last column, and writes the prediction interval method as its own
  note line. The null line is now dark solid and the pooled-estimate line light dashed, so
  both read when they nearly coincide (`msurvstyle()` `refline` and `poolline` colours).

## Forest plots redesigned

- `forest()` for `metasurv` fits, `subgroup()`, `leaveoneout()` and `cumulative()` objects now
  shares one drawing engine with a journal layout: aligned left text columns and right
  estimate [95% CI] and weight columns, a bold header and pooled rows only, squares with area
  proportional to weight, thin CI lines with arrows when clipped, pooled diamonds, the
  prediction interval as a separate bar, a solid line at the null and a dashed line at the
  pooled estimate, a log axis with round ticks and optional favours labels, and a small
  heterogeneity and methods note under the pooled rows. Row height and text size adapt to
  the number of studies and the column widths, so nothing overlaps or clips.
- Subgroup forests show bold subgroup headers, indented studies, subtotal diamonds and a
  test for subgroup differences line.
- New arguments `at` (tick positions) and `data` (extra study columns for `leftcols` and
  `rightcols`). Existing arguments keep working. The returned list gains `layout` (one row
  per drawn row with its kind, estimate, limits, square size and y position).
- `msurvstyle()` classic theme: darker squares, a blue accent for pooled diamonds and the
  prediction bar, a new `subtotal` colour, and a default `cex` of 0.75.

## Changed defaults

- `metasurv()` now defaults to `hakn = TRUE` (was `FALSE`), so the generic engine and the
  endpoint wrappers (`metahr()`, `metarmstdiff()`, `metarmstratio()`, `metasurvdiff()`,
  `metasurvratio()`) give the same random-effects interval by default: Hartung-Knapp on
  `k - 1` df with the modified factor `max(1, q)` (`adhochakn = TRUE`, unchanged). This changes
  the default random-effects CI, its p-value and `ci_method` of `metasurv()` fits that did not
  set `hakn`, and, through inheritance, `metareg()`, `influence()`, `leaveoneout()` and the
  other refits of such fits (Knapp-Hartung t and F tests instead of Wald z and chi-square).
  Point estimates, `tau2`, weights and the prediction interval are unchanged. Use
  `hakn = FALSE` for the former Wald interval (`metafor::rma()` with `test = "z"`), and
  `adhochakn = FALSE` to match `metafor::rma(test = "knha")`.
- The prediction-interval default is kept (Higgins et al. 2009: `t(k - 2)`, conventional SE).
  The help of `metasurv()` and of every wrapper now gives the call that reproduces
  `predict()` on `metafor::rma(test = "knha")`:
  `adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`.

## Plot fixes

- `funnel()` no longer draws an automatic title (`main = NULL` by default), like `bubble()`,
  `baujat()` and `radial()`.
- `forest()`: the axis tick labels, axis label, "Favours" labels and footer are spaced further
  apart, so the axis label no longer runs into the tick labels on short devices (about 3.4 in
  for six studies). The invisible result gains `texty`, the heights of these text rows.
- `baujat()`: when points are labelled, the axis limits leave headroom so the label of the
  top point is no longer cut by the plot border; `xlim`/`ylim` in `...` still override.

## CI fixes

- Bug fix: `trimfill()` counted floating-point noise in the centre (about 1e-16, platform
  dependent) as a real deviation, so a perfectly symmetric funnel could impute 2 studies on some
  platforms. Centred deviations below `1e-8 * max(|y|)` now count as zero and near-equal absolute
  deviations as ties (average ranks). Results on untied data are unchanged and still match
  `metafor::trimfill()`; checked on `dat.bcg`, `dat.egger2001` and other sets.
- Tests: the generalized DL closed-form check in `metareg()` uses a tolerance of 1e-8 (it differed
  by 4e-10 relative across BLAS builds), and checks tau2 against the closed form at the fitted QE,
  since (QE - df) / tr(P) magnifies that rounding about 27-fold.

## Book fixes

- `metarmstratio()`, `metasurvratio()` (and `esrmstratio()`, `essurvratio()`,
  `metarmstdiff()`, `metasurvdiff()`) accept an arm SE of 0 (no events before
  `tau` or `t`, so RMST = `tau` or S(t) = 1); only the contrast SE must be
  positive. The arm-level ratio path no longer warns about ignored `ratio`
  inputs. Validated against `metafor::rma(test = "knha")`.
- `ipdcontrast(measure = "hr")` returns `converged` and `method` columns and
  warns, naming the study, when the Cox fit does not converge (all events in
  one arm). New `nonconverged = "logrank"` replaces such a study by the Peto
  log-rank estimate `(O - E) / V`; the default `"keep"` leaves results as
  before.
- `baujat()` and `radial()`: `studlab` also takes a logical vector, study
  names, or a count `n` (the `n` most extreme studies). New `overlap` and
  `cex.studlab` arguments; by default labels that would overlap are skipped
  (plot change). The returned data frame of `baujat()` gains `labelled`. No
  automatic title any more (`main = NULL`); y tick labels are horizontal.
- `bubble()`: the default y label is the `measure` when the analysis scale is
  the generic `"raw"`; no automatic title; horizontal y tick labels, so no
  tick label is dropped on short devices. The bubble size rule is documented.
- `forest()`: new `minwidth` (default 0.3) keeps the forest panel at least
  that fraction of the plot by shrinking the text (down to 60%); linear-axis
  ticks are thinned so labels never run together; the heterogeneity and
  methods footer is wrapped to the plot width; text shrinks when the device is
  too short for the rows. The invisible result also returns `footer`,
  `ticks` and `cex`. Ratio axes use finer round ticks (0.7, 0.8, 1.25, ...).
- `forest()` for `subgroup()` results: new `studies = FALSE` draws one row per
  subgroup (short plot with many studies) and `sortvar` orders studies within
  subgroups. The leave-one-out, cumulative and subgroup forests share the
  narrow-device and short-device fixes above.
- New `predictionse` argument (`"conventional"`, default, or `"hakn"`) for the
  prediction interval in `metasurv()` and the endpoint wrappers; with
  `hakn = TRUE, adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`
  it reproduces `metafor::predict(rma(test = "knha"))`. Defaults unchanged.
- Documented the interval defaults: `metasurv()` uses `hakn = FALSE`, the
  endpoint wrappers `hakn = TRUE`, all with `adhochakn = TRUE` (truncated
  Hartung-Knapp factor), and how to match metafor and meta.

## Book fixes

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
