# Compare metasurv against meta::metagen: HK / modified HK (adhoc.hakn.ci = "se"), prediction intervals
# (HTS k-2 vs meta default), I2 and its CI.  Prints max rel. discrepancies.
source("dev/validation/audit/core/setup.R")
res <- list()
for (nm in names(DATA)) for (m in c("DL", "PM", "REML")) {
  d <- DATA[[nm]]; k <- nrow(d); if (k < 3) next
  g <- function(...) metagen(d$yi, sqrt(d$vi), method.tau = m, prediction = TRUE, ...)
  mh <- g(method.random.ci = "HK"); ma <- g(method.random.ci = "HK", adhoc.hakn.ci = "se")
  s1 <- fit(d, methodtau = m, adhochakn = FALSE, prediction = "always", predictiondf = "k-1")
  s2 <- fit(d, methodtau = m, prediction = "always")
  mp <- g(method.random.ci = "HK", method.predict = "HK")
  s3 <- fit(d, methodtau = m, adhochakn = FALSE, prediction = "always", predictiondf = "k-1", predictionse = "hakn")
  res[[paste(nm, m)]] <- c(
    tau2 = tol(s1$random$tau2, mh$tau2),
    hk = tol(c(s1$random$estimate, s1$random$se, s1$random$ci), c(mh$TE.random, mh$seTE.random, mh$lower.random, mh$upper.random)),
    adhoc = tol(c(s2$random$se, s2$random$ci), c(ma$seTE.random, ma$lower.random, ma$upper.random)),
    pi_default = tol(s1$random$prediction$interval, c(mh$lower.predict, mh$upper.predict)),
    pi_hk = tol(s3$random$prediction$interval, c(mp$lower.predict, mp$upper.predict)),
    I2 = if (m == "DL") tol(s1$heterogeneity$I2 / 100, mh$I2) else NA,
    I2meta_vs_ms = tol(s1$heterogeneity$I2 / 100, mh$I2))
}
out <- do.call(rbind, res); print(signif(out, 3))
cat("\nmeta method.predict default df:", metagen(DATA$bcg$yi, sqrt(DATA$bcg$vi))$df.predict, "\n")
