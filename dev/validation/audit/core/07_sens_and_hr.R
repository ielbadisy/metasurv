# metasurvsens() vs rma(test = z/knha/adhoc); metahr() back-transformation vs metagen on the package data.
source("dev/validation/audit/core/setup.R")
for (nm in c("bcg", "k5", "hugevar")) { d <- DATA[[nm]]; x <- fit(d)
  s <- metasurvsens(x, transf = FALSE); r <- lapply(c("z", "knha", "adhoc"), function(t) rma(yi, vi, data = d, test = t))
  cat(nm, "sens:", tol(c(s$lower, s$upper), c(sapply(r, `[[`, "ci.lb"), sapply(r, `[[`, "ci.ub"))), "\n") }
h <- suppressWarnings(metahr(hr = msurvhrexample$hr, lower = msurvhrexample$lower, upper = msurvhrexample$upper,
  study = msurvhrexample$study, prediction = "always"))
mg <- metagen(log(msurvhrexample$hr), lower = log(msurvhrexample$lower), upper = log(msurvhrexample$upper),
  sm = "HR", method.tau = "REML", method.random.ci = "HK", adhoc.hakn.ci = "se", prediction = TRUE, method.predict = "HTS")
cat("metahr vs metagen HR:", exp(h$random$estimate), exp(h$random$ci), " | ", exp(mg$TE.random), exp(mg$lower.random), exp(mg$upper.random), "\n")
cat("PI metahr (k-2):", exp(h$random$prediction$interval), " metagen df:", mg$df.predict, exp(mg$lower.predict), exp(mg$upper.predict), "\n")
print(h); print(summary(h))
# Modified-HK SE in the PI vs meta's adhoc.hakn.pi = "se" (method.predict = "HK", t(k-1)).
for (nm in c("bcg", "k5", "hugevar", "tau0")) { d <- DATA[[nm]]
  x <- fit(d, prediction = "always", predictiondf = "k-1", predictionse = "hakn")
  mg <- metagen(d$yi, sqrt(d$vi), method.tau = "REML", method.random.ci = "HK", adhoc.hakn.ci = "se",
    prediction = TRUE, method.predict = "HK", adhoc.hakn.pi = "se")
  cat(nm, "PI modHK:", tol(x$random$prediction$interval, c(mg$lower.predict, mg$upper.predict)), "\n") }
