# Statistical audit (0.1.0.9007, 2026-11-29; rerun for 0.1.1, 2026-11-30)

Independent re-checks of every estimator against metafor, meta, survival, survRM2 and the
formulas in the documentation. Run each script from the package root, e.g.
`Rscript dev/validation/audit/diag/01_metareg.R`. Scripts print only failures and a check count.

- `core/`: pooling, tau2 estimators (DL, PM, REML equations), Wald/HK/mHK intervals,
  prediction and Q-profile intervals, subgroups, edge cases, sensitivity tables.
- `effects/`: `eshr()` routes, RMST and S(t) constructors, `ipdcontrast()`, `reconstructkm()`.
- `diag/`: meta-regression, Egger, trim-and-fill (incl. ties), leave-one-out, cumulative,
  influence and plot coordinates (1,555 checks); `06_trimfill_r0_vs_metafor.R` is the
  1,200-case R0 comparison on rounded HRs.

Findings that changed the package are listed in NEWS.md (0.1.1) and locked in by
`tests/testthat/test-audit.R`.
