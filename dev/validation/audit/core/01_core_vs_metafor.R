# Compare metasurv fixed/random pooling, tau2 (DL/PM/REML), CIs (Wald, KH, modified KH), Q, I2, H2,
# Q-profile tau2 CI and prediction intervals against metafor::rma.  Prints max rel. discrepancies.
source("dev/validation/audit/core/setup.R")
res <- list()
for (nm in names(DATA)) for (m in c("DL", "PM", "REML")) {
  d <- DATA[[nm]]; k <- nrow(d)
  ms <- fit(d, model = "both", methodtau = m, hakn = FALSE, prediction = "always")
  rz <- rma(yi, vi, data = d, method = m, test = "z", control = list(tau2.tol = 1e-12, threshold = 1e-12, maxiter = 1e4))
  rk <- update(rz, test = "knha"); ra <- update(rz, test = "adhoc")
  rf <- rma(yi, vi, data = d, method = "EE")
  mk <- fit(d, methodtau = m, adhochakn = FALSE, prediction = "always", predictiondf = "k-1", predictionse = "hakn")
  ma <- fit(d, methodtau = m, prediction = "always")
  tt <- c(
    fe = tol(c(ms$fixed$estimate, ms$fixed$se, ms$fixed$ci), c(rf$b, rf$se, rf$ci.lb, rf$ci.ub)),
    tau2 = tol(ms$random$tau2, rz$tau2),
    wald = tol(c(ms$random$estimate, ms$random$se, ms$random$ci), c(rz$b, rz$se, rz$ci.lb, rz$ci.ub)),
    knha = if (k > 1) tol(c(mk$random$se, mk$random$ci), c(rk$se, rk$ci.lb, rk$ci.ub)) else NA,
    adhoc = if (k > 1) tol(c(ma$random$se, ma$random$ci), c(ra$se, ra$ci.lb, ra$ci.ub)) else NA,
    Q = tol(c(ms$heterogeneity$Q, ms$heterogeneity$Q_p), c(rz$QE, rz$QEp)),
    I2 = tol(c(ms$heterogeneity$I2, ms$heterogeneity$H2), c(rz$I2, rz$H2)),
    pi_knha = if (k > 2) tol(mk$random$prediction$interval, with(predict(rk), c(pi.lb, pi.ub))) else NA
  )
  ci <- if (k > 1) confint(rz, control = list(tau2.max = 1e8, tol = 1e-12))$random else NULL
  if (k > 1) tt["tau2ci"] <- tol(ms$heterogeneity$tau2_ci, ci[1, 2:3])
  if (k > 1 && m == "REML") tt["I2ci"] <- tol(ms$heterogeneity$I2_ci, ci[3, 2:3])
  # HTS default PI: mu +/- t(k-2) sqrt(tau2 + SE^2) with conventional SE
  if (k > 2) tt["pi_hts"] <- tol(ma$random$prediction$interval,
    c(rz$b) + c(-1, 1) * qt(.975, k - 2) * sqrt(rz$tau2 + rz$se^2))
  res[[paste(nm, m)]] <- round(tt, 10)
}
out <- do.call(rbind, res); print(signif(out, 3))
cat("\nWorst per column:\n"); print(signif(apply(out, 2, max, na.rm = TRUE), 3))
cat("\nRows with any discrepancy > 1e-4:\n"); print(signif(out[apply(out, 1, max, na.rm = TRUE) > 1e-4, , drop = FALSE], 3))
