# eggertest() vs metafor::regtest() and meta::metabias(); trimfill.metasurv() vs metafor::trimfill()
# (L0/R0, left/right/auto side, DL/PM/REML, z/knha/adhoc) and meta::trimfill(). Output: FAIL lines.
source("dev/validation/audit/diag/common.R")
for (nm in names(DATA)) for (tau in c("DL", "PM", "REML")) for (te in names(TESTS)) {
  d <- DATA[[nm]]; lab <- paste(nm, tau, te); tol <- TOL[if (tau == "DL") "closed" else "iter"]
  x <- msfit(d$yi, d$vi, tau, te)
  r <- rma(yi, vi, data = d, method = tau, test = te, control = CTRL)
  # classical Egger
  e <- eggertest(x, "lm"); g <- regtest(r, model = "lm")
  chk(paste(lab, "egger lm"), c(e$statistic, e$p, e$df, e$limit), c(g$zval, g$pval, g$dfs, g$est))
  e2 <- eggertest(x, "rma"); g2 <- regtest(r, model = "rma")
  chk(paste(lab, "egger rma"), c(e2$statistic, e2$p, e2$limit, e2$slope),
    c(g2$zval, g2$pval, g2$est, g2$fit$beta[2]), tol)
  chk(paste(lab, "egger rma df"), e2$df, if (te == "z") NA else g2$dfs)
  for (est in c("L0", "R0")) for (side in list(NULL, "left", "right")) {
    sl <- paste(lab, est, if (is.null(side)) "auto" else side)
    t1 <- trimfill(x, side = side, estimator = est)
    t2 <- if (is.null(side)) trimfill(r, estimator = est, test = te) else
      trimfill(r, side = side, estimator = est, test = te)
    chk(paste(sl, "k0/side"), c(t1$k0, t1$side == t2$side), c(t2$k0, TRUE))
    chk(paste(sl, "se.k0"), t1$se_k0, t2$se.k0, tol)
    chk(paste(sl, "filled yi"), sort(t1$fit$yi), sort(t2$yi), tol)
    chk(paste(sl, "filled est/se/ci"), c(t1$fit$random[c("estimate", "se", "ci")], t1$fit$random$tau2),
      c(t2$beta, t2$se, t2$ci.lb, t2$ci.ub, t2$tau2), tol)
  }
}
# meta::metabias (Egger linreg) on the same data
for (nm in names(DATA)) {
  d <- DATA[[nm]]; x <- msfit(d$yi, d$vi)
  mb <- metabias(metagen(d$yi, sqrt(d$vi)), method.bias = "Egger", k.min = 3)
  e <- eggertest(x)
  chk(paste(nm, "metabias t/p/df"), c(e$statistic, e$p, e$df), c(mb$statistic, mb$p.value, mb$df))
}
# meta::trimfill with iterations on the random-effects model (ma.common = FALSE), classic CI
for (nm in names(DATA)) for (est in c("L", "R")) {
  d <- DATA[[nm]]; x <- msfit(d$yi, d$vi, "REML", "z")
  mt <- meta::trimfill(metagen(d$yi, sqrt(d$vi), method.tau = "REML"), type = est, ma.common = FALSE,
    common = FALSE, control = CTRL)
  t1 <- trimfill(x, estimator = paste0(est, "0"))
  chk(paste(nm, est, "meta::trimfill k0/est"), c(t1$k0, t1$fit$random$estimate),
    c(mt$k0, mt$TE.random), TOL["iter"])
}
report()
