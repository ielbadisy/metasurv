# Edge cases: k = 1, k = 2, prediction policy, level != 0.95, confint/predict generics, labels,
# back-transformation, ordering invariance, NA input, sei/vi recycling.
source("dev/validation/audit/core/setup.R")
w <- function(e) tryCatch(withCallingHandlers(e, warning = function(w) {cat("  [warn]", conditionMessage(w), "\n"); invokeRestart("muffleWarning")}),
  error = function(e) cat("  [error]", conditionMessage(e), "\n"))
cat("k = 1\n"); x1 <- w(metasurv(-0.3, sei = 0.1, measure = "x", transform = "exp"))
print(x1$random[c("estimate","se","ci","tau2","ci_method")]); print(x1$heterogeneity[1:5]); w(summary(x1)); w(print(summary(x1)))
cat("\nk = 2, prediction = 'always'\n"); x2 <- w(fit(DATA$k2, prediction = "always")); print(is.null(x2$random$prediction))
r2 <- rma(yi, vi, data = DATA$k2, test = "knha"); cat("  k2 HK df=1 CI ms:", x2$random$ci, " rma(knha, adhoc?):", r2$ci.lb, r2$ci.ub, "\n")
cat("\nlevel = 0.9\n"); d <- DATA$bcg; x <- fit(d, level = 0.9, adhochakn = FALSE, prediction = "always", predictiondf = "k-1", predictionse = "hakn")
r <- rma(yi, vi, data = d, test = "knha", level = 90)
cat("  CI", tol(x$random$ci, c(r$ci.lb, r$ci.ub)), " PI", tol(x$random$prediction$interval, with(predict(r), c(pi.lb, pi.ub))),
  " tau2CI", tol(x$heterogeneity$tau2_ci, confint(r, control = list(tol = 1e-12))$random[1, 2:3]), "\n")
cat("\nconfint() with another level\n"); x <- fit(d)
cat("  confint 0.9:", confint(x, level = 0.9), " direct:", x$random$estimate + c(-1,1)*qt(.95, 12)*x$random$se, "\n")
cat("  confint stored-level == fit CI:", tol(confint(x), x$random$ci), "\n")
cat("  confint(type='prediction'):\n"); w(print(confint(fit(d, prediction = "always"), type = "prediction")))
cat("  fixed model confint:", confint(fit(d, model = "fixed")), " vs rma EE:", unlist(rma(yi, vi, data = d, method = "EE")[c("ci.lb","ci.ub")]), "\n")
cat("\nLabels\n")
xa <- fit(d); cat("  adhoc=TRUE ci_method:", xa$random$ci_method, "| HK factor q =",
  with(xa, sum((yi - random$estimate)^2 / (vi + random$tau2)) / (k - 1)), "\n")
xf <- fit(d, model = "fixed"); cat("  model='fixed': stored methodtau =", xf$methodtau, "; heterogeneity tau2 =", xf$heterogeneity$tau2,
  "(DL =", rma(yi, vi, data = d, method = "DL")$tau2, ", REML =", rma(yi, vi, data = d)$tau2, ")\n")
xw <- fit(d, hakn = FALSE, prediction = "always", predictionse = "hakn"); cat("  hakn=FALSE, predictionse='hakn' PI method:", xw$random$prediction$method, "\n")
cat("\nBack-transformation\n"); xe <- suppressWarnings(metasurv(d$yi, vi = d$vi, measure = "HR", transform = "exp", model = "both", prediction = "always"))
cat("  coef transf", coef(xe, transf = TRUE), exp(xe$random$estimate), " predict transf", predict(xe, transf = TRUE)$interval, exp(xe$random$prediction$interval), "\n")
print(xe); print(summary(xe))
cat("\nOrdering invariance\n"); set.seed(1); p <- sample(nrow(d))
for (m in c("DL","PM","REML")) { a <- fit(d, methodtau = m); b <- fit(d[p, ], methodtau = m)
  cat(" ", m, tol(c(a$random$estimate, a$random$ci, a$random$tau2, a$heterogeneity$tau2_ci, a$heterogeneity$I2),
    c(b$random$estimate, b$random$ci, b$random$tau2, b$heterogeneity$tau2_ci, b$heterogeneity$I2)), "\n") }
cat("\nScale invariance (yi*c, vi*c^2)\n"); for (m in c("PM","REML")) { a <- fit(d, methodtau = m); b <- fit(data.frame(yi = d$yi*1e-4, vi = d$vi*1e-8), methodtau = m)
  cat(" ", m, a$random$tau2, b$random$tau2*1e8, "\n") }
cat("\nNA / invalid input\n"); w(metasurv(c(1, NA, 2), sei = c(.1,.1,.1), measure = "x")); w(metasurv(c(1, 2, 3), sei = c(.1, NA, .1), measure = "x"))
w(metasurv(1:3, sei = 0.1, measure = "x")); cat("  scalar sei recycled OK\n")
w(metasurv(1:3, sei = c(.1, .2), measure = "x"))
cat("\nIdentical yi (Q = 0) with HK unmodified\n"); x0 <- w(metasurv(rep(.2, 4), vi = c(.1,.2,.3,.4), measure = "x", adhochakn = FALSE)); print(x0$random[c("se","ci")])
cat("\nREML boundary vs metafor on many sims (k = 3..8)\n"); bad <- 0
for (s in 1:300) { dd <- sim(sample(3:8, 1), sample(c(0, .02, .2), 1), 1000 + s)
  for (m in c("REML","PM","DL")) { a <- fit(dd, methodtau = m)$random$tau2; b <- rma(yi, vi, data = dd, method = m, control = list(tau2.tol = 1e-12, threshold = 1e-12, maxiter = 1e4))$tau2
    if (abs(a - b) > 1e-4 * max(1e-3, b)) { bad <- bad + 1; cat("  sim", s, m, a, b, "\n") } } }
cat("  mismatches:", bad, "\n")
