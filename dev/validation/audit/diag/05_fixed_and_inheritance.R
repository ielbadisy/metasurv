# Fixed-effect fits through trimfill()/eggertest()/metareg(), and inheritance of methodtau/hakn/
# adhochakn/level into refits. Output: FAIL lines plus printed discrepancies.
source("dev/validation/audit/diag/common.R")
for (nm in names(DATA)) for (est in c("L0", "R0")) {
  d <- DATA[[nm]]; x <- msfit(d$yi, d$vi, model = "fixed", test = "z"); r <- rma(yi, vi, data = d, method = "FE")
  t1 <- trimfill(x, estimator = est); t2 <- trimfill(r, estimator = est)
  chk(paste(nm, est, "FE trimfill"), c(t1$k0, t1$fit$fixed$estimate, t1$fit$fixed$se), c(t2$k0, t2$beta, t2$se))
}
# Inheritance: level = 0.9, PM, knha (no adhoc) carried into all refits.
d <- hack; x <- msfit(d$yi, d$vi, "PM", "knha", level = 0.9)
r <- rma(yi, vi, data = d, method = "PM", test = "knha", level = 90, control = CTRL)
chk("inherit leave1out ci", leaveoneout(x)[, c("lower", "upper")], as.data.frame(leave1out(r))[, c("ci.lb", "ci.ub")], TOL["iter"])
chk("inherit cumul ci", cumulative(x)[-1, c("lower", "upper")], as.data.frame(cumul(r))[-1, c("ci.lb", "ci.ub")], TOL["iter"])
m <- metareg(x, ~ year, data = d); rr <- rma(yi, vi, mods = ~ year, data = d, method = "PM", test = "knha", level = 90, control = CTRL)
chk("inherit metareg ci", cbind(m$coefficients$lower, m$coefficients$upper), cbind(rr$ci.lb, rr$ci.ub), TOL["iter"])
t1 <- trimfill(x, side = "left"); t2 <- trimfill(r, side = "left", test = "knha", level = 90)
chk("inherit trimfill ci", c(t1$fit$random$ci, t1$fit$random$tau2), c(t2$ci.lb, t2$ci.ub, t2$tau2), TOL["iter"])
# Discrepancies (printed, not chk'ed):
xf <- msfit(bcg$yi, bcg$vi, model = "fixed")  # stored hakn = TRUE, fixed CI is Wald
mf <- metareg(xf, ~ ablat, data = bcg); rz <- rma(yi, vi, mods = ~ ablat, data = bcg, method = "FE")
cat(sprintf("metareg(fixed fit): p(ablat) = %.3g on t(%d) [metafor FE z: %.3g]\n", mf$coefficients$p[2], mf$df, rz$pval[2]))
set.seed(3); yy <- rnorm(13, 0, 0.05)
m0 <- metareg(msfit(yy, bcg$vi, "REML", "z"), ~ ablat, data = bcg); r0 <- rma(yy, bcg$vi, mods = ~ ablat, data = bcg)
cat(sprintf("R2 with tau2(intercept-only) = 0: metasurv %s, metafor %s\n", m0$R2, r0$R2))
m1 <- metareg(msfit(yy, bcg$vi, "REML", "z"), ~ ablat, data = bcg, model = "fixed")
cat(sprintf("I2 of FE meta-regression: metasurv %s, metafor %s\n", m1$I2, rma(yy, bcg$vi, mods = ~ ablat, data = bcg, method = "FE")$I2))
report()
