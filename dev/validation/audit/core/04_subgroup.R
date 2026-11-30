# subgroup(): within-group pooling and the between-subgroup Q test vs meta::metagen(subgroup=)
# (tau.common = FALSE) and metafor; common-tau2 alternative via metareg(~ group) vs rma(mods = ~ group).
source("dev/validation/audit/core/setup.R")
chk <- function(d, grp, m, model = "random", hakn = TRUE, adhoc = TRUE) {
  x <- fit(d, methodtau = m, model = model, hakn = hakn, adhochakn = adhoc)
  s <- subgroup(x, grp)
  mg <- metagen(d$yi, sqrt(d$vi), subgroup = grp, method.tau = m, common = model == "fixed",
    random = model == "random", method.random.ci = if (hakn) "HK" else "classic",
    adhoc.hakn.ci = if (adhoc) "se" else "", tau.common = FALSE)
  lv <- levels(factor(grp))
  e <- if (model == "random") with(mg, list(TE.random.w, lower.random.w, upper.random.w, Q.b.random, pval.Q.b.random, tau2.w))
       else with(mg, list(TE.common.w, lower.common.w, upper.common.w, Q.b.common, pval.Q.b.common, rep(0, length(lv))))
  e[1:3] <- lapply(e[1:3], function(v) v[lv]); if (model == "random") e[[6]] <- e[[6]][lv]
  c(est = tol(s$groups$estimate, e[[1]]), ci = tol(c(s$groups$lower, s$groups$upper), c(e[[2]], e[[3]])),
    Qb = tol(c(s$test$Q, s$test$p), c(e[[4]], e[[5]])), tau2 = tol(s$groups$tau2, e[[6]]))
}
G <- list(bcg = c("b","a","c")[(seq_len(13) %% 3) + 1], k30 = rep(c("z","y"), 15),
  hugevar = rep(c("B","A"), each = 4), extreme = rep(c("u","v"), 5))
out <- list()
for (nm in names(G)) for (m in c("DL","REML","PM")) for (h in c(TRUE, FALSE)) {
  out[[paste(nm, m, if (h) "HK" else "Wald")]] <- chk(DATA[[nm]], G[[nm]], m, hakn = h)
}
out[["bcg fixed"]] <- chk(DATA$bcg, G$bcg, "DL", model = "fixed", hakn = FALSE)
print(signif(do.call(rbind, out), 3))
# Singleton subgroup
d <- DATA$k5; g1 <- c("a","a","a","a","b"); s <- subgroup(fit(d), g1); print(s$groups)
mg <- metagen(d$yi, sqrt(d$vi), subgroup = g1, method.tau = "REML", common = FALSE,
  method.random.ci = "HK", adhoc.hakn.ci = "se"); print(c(mg$Q.b.random, s$test$Q)); print(cbind(mg$lower.random.w, mg$upper.random.w))
# Common tau2 alternative: metareg(~ group) vs rma(mods = ~ group)
d <- DATA$bcg; d$g <- G$bcg; x <- fit(d, hakn = FALSE)
mr <- metasurv::metareg(x, ~ g, data = d); rr <- rma(yi, vi, mods = ~ g, data = d)
cat("metareg QM", mr$QM$statistic, mr$QM$p, " rma", rr$QM, rr$QMp, " tau2", mr$tau2, rr$tau2, "\n")
x <- fit(d, adhochakn = FALSE); mr <- metasurv::metareg(x, ~ g, data = d); rr <- rma(yi, vi, mods = ~ g, data = d, test = "knha")
cat("metareg F", mr$QM$statistic, mr$QM$p, " rma knha", rr$QM, rr$QMp, "\n")
# Hypothesis: meta's Q.b.random under HK uses the subgroup HK SEs (seTE.random.w), metasurv the conventional SEs.
d <- DATA$bcg; g <- G$bcg
mg <- metagen(d$yi, sqrt(d$vi), subgroup = g, method.tau = "DL", common = FALSE, method.random.ci = "HK", adhoc.hakn.ci = "se", tau.common = FALSE)
w <- 1 / mg$seTE.random.w^2; mb <- sum(w * mg$TE.random.w) / sum(w)
cat("meta Q.b.random", mg$Q.b.random, " recomputed from seTE.random.w", sum(w * (mg$TE.random.w - mb)^2),
  " metasurv", subgroup(fit(d, methodtau = "DL"), g)$test$Q, "\n")
mg2 <- update(mg, method.random.ci = "classic"); cat("meta classic Q.b.random", mg2$Q.b.random, "\n")
