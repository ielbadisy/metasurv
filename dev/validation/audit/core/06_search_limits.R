# Search limits of the iterative estimators: tau2 / mean(vi) beyond 1e7 (PM uniroot bracket,
# REML optimize() cap at upper = 1e7). Truth from metafor and from the defining equations.
source("dev/validation/audit/core/setup.R")
set.seed(11); k <- 6; vi <- runif(k, 1e-5, 2e-5); yi <- rnorm(k, 0, 1000)
d <- data.frame(yi, vi); cat("tau2/mean(vi) approx", var(yi) / mean(vi), "\n")
for (m in c("DL", "PM", "REML")) {
  a <- tryCatch(fit(d, methodtau = m)$random$tau2, error = function(e) paste("ERROR:", conditionMessage(e)))
  b <- rma(yi, vi, data = d, method = m, control = list(maxiter = 1e4))$tau2
  cat(sprintf("%-4s metasurv %s  metafor %.8g\n", m, format(a, digits = 10), b))
}
h <- fit(d, methodtau = "DL")$heterogeneity; cat("Q-profile CI:", h$tau2_ci, " I2 CI:", h$I2_ci, "\n")
print(confint(rma(yi, vi, data = d, method = "DL"), control = list(tau2.max = 1e9)))
