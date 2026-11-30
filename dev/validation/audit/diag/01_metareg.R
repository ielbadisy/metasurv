# metareg(), predict.metareg(), bubble() numbers vs metafor::rma(mods =, test = z/knha/adhoc).
# Input: dat.bcg (ablat, year, alloc), dat.pignon2000 (grp). Output: console FAIL lines + summary.
source("dev/validation/audit/diag/common.R")
MODS <- list(bcg1 = list(d = bcg, f = ~ ablat), bcg2 = list(d = bcg, f = ~ ablat + year),
  bcg3 = list(d = bcg, f = ~ alloc), pig = list(d = pig, f = ~ factor(grp)))
for (nm in names(MODS)) for (tau in c("DL", "PM", "REML")) for (te in names(TESTS)) {
  d <- MODS[[nm]]$d; f <- MODS[[nm]]$f; lab <- paste(nm, tau, te)
  tol <- TOL[if (tau == "DL") "closed" else "iter"]
  x <- msfit(d$yi, d$vi, tau, te)
  m <- metareg(x, f, data = d)
  r <- rma(yi, vi, mods = f, data = d, method = tau, test = te, control = CTRL)
  chk(paste(lab, "tau2"), m$tau2, r$tau2, tol)
  chk(paste(lab, "b"), m$b, r$beta, tol); chk(paste(lab, "se"), m$coefficients$se, r$se, tol)
  chk(paste(lab, "stat"), m$coefficients$statistic, r$zval, tol)
  chk(paste(lab, "p"), m$coefficients$p, r$pval, tol)
  chk(paste(lab, "ci"), c(m$coefficients$lower, m$coefficients$upper), c(r$ci.lb, r$ci.ub), tol)
  chk(paste(lab, "QM"), c(m$QM$statistic, m$QM$p), c(r$QM, r$QMp), tol)
  chk(paste(lab, "QMdf"), c(m$QM$df1, m$QM$df2), r$QMdf)
  chk(paste(lab, "QE"), c(m$QE, m$QE_p), c(r$QE, r$QEp))
  chk(paste(lab, "I2"), m$I2, r$I2, tol)
  chk(paste(lab, "R2"), m$R2, r$R2, tol)
  chk(paste(lab, "df"), m$df, if (te == "z") NA else r$ddf[1])
  pm <- predict(m); pr <- predict(r)
  chk(paste(lab, "pred"), pm[, c("pred", "se", "lower", "upper", "pi_lower", "pi_upper")],
    with(pr, cbind(pred, se, ci.lb, ci.ub, pi.lb, pi.ub)), tol)
  # bubble: line = predict at grid, other moderators at their mean
  if (nm == "bcg2") {
    pdf(NULL); b <- bubble(m, mod = "year"); dev.off()
    nd <- cbind(mean(d$ablat), b$line$mod)
    chk(paste(lab, "bubble line"), b$line[, c("pred", "lower", "upper")],
      with(predict(r, newmods = nd), cbind(pred, ci.lb, ci.ub)), tol)
    chk(paste(lab, "bubble w"), b$weights, weights(r) / 100 * sum(1 / (d$vi + r$tau2)), tol)
  }
}
# Fixed-effect meta-regression always uses z tests (Knapp-Hartung is for random effects): metafor FE, test = "z".
for (te in names(TESTS)) {
  x <- msfit(bcg$yi, bcg$vi, "REML", te)
  m <- metareg(x, ~ ablat, data = bcg, model = "fixed")
  r <- rma(yi, vi, mods = ~ ablat, data = bcg, method = "FE", test = "z")
  chk(paste("FE", te, "b/se/p"), cbind(m$b, m$coefficients$se, m$coefficients$p), cbind(r$beta, r$se, r$pval))
  chk(paste("FE", te, "QM/QE"), c(m$QM$statistic, m$QM$p, m$QE), c(r$QM, r$QMp, r$QE))
}
# btt
x <- msfit(bcg$yi, bcg$vi, "REML", "knha")
m <- metareg(x, ~ ablat + year, data = bcg, btt = 3)
r <- rma(yi, vi, mods = ~ ablat + year, data = bcg, test = "knha", btt = 3)
chk("btt=3 QM", c(m$QM$statistic, m$QM$p), c(r$QM, r$QMp), TOL["iter"])
# Scale invariance of the iterative estimators: multiply yi by 100.
for (tau in c("PM", "REML")) {
  x <- msfit(bcg$yi * 100, bcg$vi * 1e4, tau, "z")
  m <- metareg(x, ~ ablat, data = bcg)
  r <- rma(yi * 100, vi * 1e4, mods = ~ ablat, data = bcg, method = tau)
  chk(paste("scaled", tau, "tau2 rel"), m$tau2 / r$tau2, 1, TOL["iter"])
}
report()
