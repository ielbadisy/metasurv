# Hand-check validation for msurv_meta()

source("R/utils_validation.R")
source("R/msurv_meta.R")
source("R/metasurv_methods.R")

yi <- c(log(0.80), log(0.95), log(1.10))
vi <- c(0.04, 0.09, 0.16)

w <- 1 / vi
expected_fe <- sum(w * yi) / sum(w)
expected_fe_se <- sqrt(1 / sum(w))

fit_fe <- msurv_meta(
  yi = yi,
  vi = vi,
  study = c("A", "B", "C"),
  measure = "Hazard ratio",
  model = "fixed",
  transform = "exp"
)

stopifnot(
  isTRUE(all.equal(fit_fe$fixed$estimate, expected_fe, tolerance = 1e-12)),
  isTRUE(all.equal(fit_fe$fixed$se, expected_fe_se, tolerance = 1e-12))
)

q <- sum(w * (yi - expected_fe)^2)
expected_tau2_dl <- max((q - (length(yi) - 1)) / (sum(w) - sum(w^2) / sum(w)), 0)

fit_re <- msurv_meta(
  yi = yi,
  vi = vi,
  study = c("A", "B", "C"),
  measure = "Hazard ratio",
  model = "random",
  method_tau = "DL",
  transform = "exp"
)

stopifnot(
  isTRUE(all.equal(fit_re$random$tau2, expected_tau2_dl, tolerance = 1e-12))
)

cat("msurv_meta hand checks passed\n")
