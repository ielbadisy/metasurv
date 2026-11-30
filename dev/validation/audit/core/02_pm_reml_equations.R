# Check PM and REML estimates against their defining equations (PM: generalized Q = k - 1;
# REML: score = 0 or boundary), independently of metafor's convergence tolerance.
source("dev/validation/audit/core/setup.R")
pmf <- function(d, t2) { w <- 1/(d$vi+t2); mu <- sum(w*d$yi)/sum(w); sum(w*(d$yi-mu)^2) - (nrow(d)-1) }
remls <- function(d, t2) { w <- 1/(d$vi+t2); mu <- sum(w*d$yi)/sum(w); sum(w^2*(d$yi-mu)^2) - (sum(w) - sum(w^2)/sum(w)) }
ctl <- list(tau2.tol = 1e-14, threshold = 1e-14, maxiter = 1e5)
for (nm in names(DATA)) { d <- DATA[[nm]]; if (nrow(d) < 2) next
  ms <- fit(d, methodtau = "PM")$random$tau2; mf <- rma(yi, vi, data = d, method = "PM", control = ctl)$tau2
  rs <- fit(d, methodtau = "REML")$random$tau2; rf <- rma(yi, vi, data = d, method = "REML", control = ctl)$tau2
  cat(sprintf("%-8s PM ms=%.10g (f=%.2e) mf=%.10g (f=%.2e) | REML ms=%.10g (score=%.2e) mf=%.10g (score=%.2e)\n",
    nm, ms, pmf(d, ms), mf, pmf(d, mf), rs, remls(d, rs), rf, remls(d, rf)))
}
# 300 random small-k datasets: PM must solve its equation (or be 0 with f(0) <= 0);
# REML must solve the score equation or sit at 0 with the restricted likelihood decreasing.
worst <- c(PM = 0, REML = 0); bnd <- 0
for (s in 1:300) { d <- sim(sample(3:8, 1), sample(c(0, .02, .2), 1), 1000 + s)
  p <- fit(d, methodtau = "PM")$random$tau2; r <- fit(d, methodtau = "REML")$random$tau2
  worst["PM"] <- max(worst["PM"], if (p > 0) abs(pmf(d, p)) else max(0, pmf(d, 0)))
  if (r > 0) worst["REML"] <- max(worst["REML"], abs(remls(d, r)) / sum(1 / (d$vi + r))) else { bnd <- bnd + 1
    worst["REML"] <- max(worst["REML"], max(0, remls(d, 0))) } }
cat("worst PM |f|:", worst["PM"], " worst REML |score|/sum(w):", worst["REML"], " REML boundary fits:", bnd, "\n")
