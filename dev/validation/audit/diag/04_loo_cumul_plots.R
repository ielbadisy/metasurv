# leaveoneout(), cumulative(), influence.metasurv(), metasurvsens(), and the computed coordinates of
# baujat(), radial(), funnel() vs metafor (leave1out, cumul, baujat, radial, funnel) and meta
# (metainf, metacum, baujat). Settings: DL/PM/REML x z/knha/adhoc and the fixed model.
source("dev/validation/audit/diag/common.R")
pdf(NULL)
loocols <- function(l) with(l, cbind(estimate, se, lower, upper, tau2, I2, Q, Q_p))
mfcols <- function(l) with(l, cbind(estimate, se, ci.lb, ci.ub, tau2, I2, Q, Qp))
for (nm in names(DATA)) for (tau in c("DL", "PM", "REML", "FE")) for (te in names(TESTS)) {
  d <- DATA[[nm]]; lab <- paste(nm, tau, te); tol <- TOL[if (tau %in% c("DL", "FE")) "closed" else "iter"]
  fe <- tau == "FE"
  x <- msfit(d$yi, d$vi, if (fe) "DL" else tau, te, model = if (fe) "fixed" else "random")
  r <- rma(yi, vi, data = d, method = tau, test = te, control = CTRL)
  l <- leaveoneout(x); lr <- as.data.frame(leave1out(r))
  if (fe) { lr$tau2 <- 0; lr$I2 <- leave1out(rma(yi, vi, data = d, method = "DL"))$I2 }
  # The fixed fit never uses Knapp-Hartung (msurv_fit_fixed), so compare to test = "z" there.
  if (fe && te != "z") lr[c("se", "ci.lb", "ci.ub")] <- as.data.frame(leave1out(rma(yi, vi, data = d,
    method = "FE")))[c("se", "ci.lb", "ci.ub")]
  chk(paste(lab, "leave1out"), loocols(l), mfcols(lr), tol)
  inf <- influence(x)
  chk(paste(lab, "influence est/tau2"), cbind(inf$estimate, if (fe) 0 else inf$tau2), cbind(lr$estimate, lr$tau2), tol)
  ord <- rev(seq_len(nrow(d)))
  cu <- cumulative(x, order = ord); cr <- as.data.frame(cumul(r, order = ord))
  if (fe) { cr$tau2 <- 0; cr$I2 <- cumul(rma(yi, vi, data = d, method = "DL"), order = ord)$I2 }
  if (fe && te != "z") cr[c("se", "ci.lb", "ci.ub")] <- as.data.frame(cumul(rma(yi, vi, data = d,
    method = "FE"), order = ord))[c("se", "ci.lb", "ci.ub")]
  chk(paste(lab, "cumul rows 2..k"), loocols(cu)[-1, ], mfcols(cr)[-1, ], tol)
  chk(paste(lab, "cumul row 1 est"), cu$estimate[1], cr$estimate[1])
  b <- baujat(x); br <- metafor::baujat(r)
  if (fe && te != "z") br <- metafor::baujat(rma(yi, vi, data = d, method = "FE"))
  chk(paste(lab, "baujat x,y"), cbind(b$contribution, b$influence), cbind(br$x, br$y), tol)
  ra <- radial(x); rr <- metafor::radial(if (fe) rma(yi, vi, data = d, method = "FE") else r)
  chk(paste(lab, "radial x,z"), cbind(ra$precision, ra$z), cbind(rr$x, rr$y), tol)
  fu <- funnel(x); chk(paste(lab, "funnel center"), fu$center, if (fe) x$fixed$estimate else r$beta, tol)
  chk(paste(lab, "funnel sei"), fu$sei, sqrt(d$vi))
}
# meta::metainf / metacum with HK + adhoc "se" (meta's modified Hartung-Knapp)
for (nm in names(DATA)) {
  d <- DATA[[nm]]; x <- msfit(d$yi, d$vi, "REML", "adhoc")
  m <- metagen(d$yi, sqrt(d$vi), method.tau = "REML", method.random.ci = "HK", adhoc.hakn.ci = "se",
    common = FALSE, control = CTRL)
  mi <- metainf(m); l <- leaveoneout(x); kk <- nrow(d)
  chk(paste(nm, "metainf est/se/ci/tau2"), with(l, cbind(estimate, se, lower, upper, tau2)),
    with(mi, cbind(TE, seTE, lower, upper, tau2))[seq_len(kk), ], TOL["iter"])
  mc <- metacum(m); cu <- cumulative(x)
  chk(paste(nm, "metacum est/ci (k>=2)"), with(cu, cbind(estimate, lower, upper))[-1, ],
    with(mc, cbind(TE, lower, upper))[2:kk, ], TOL["iter"])
  mb <- meta::baujat(metagen(d$yi, sqrt(d$vi), random = FALSE))
  b <- baujat(msfit(d$yi, d$vi, model = "fixed"))
  chk(paste(nm, "meta::baujat (common)"), cbind(b$contribution, b$influence), cbind(mb$x, mb$y))
}
# metasurvsens: Wald / HK / modified HK, the latter equal to max(se) (IntHout et al. 2014)
for (nm in names(DATA)) for (tau in c("DL", "PM", "REML")) {
  d <- DATA[[nm]]; x <- msfit(d$yi, d$vi, tau, "adhoc"); s <- metasurvsens(x, transf = FALSE)
  rs <- lapply(c("z", "knha", "adhoc"), function(te) rma(yi, vi, data = d, method = tau, test = te, control = CTRL))
  chk(paste(nm, tau, "metasurvsens"), cbind(s$se_analysis, s$lower, s$upper),
    t(vapply(rs, function(r) c(r$se, r$ci.lb, r$ci.ub), numeric(3))), TOL["iter"])
}
dev.off()
report()
