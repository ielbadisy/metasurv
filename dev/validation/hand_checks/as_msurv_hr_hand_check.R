# Hand-check validation for as_msurv_hr()

source("R/utils_validation.R")
source("R/as_msurv_hr.R")

zcrit <- stats::qnorm(0.975)
expected_yi <- log(0.70)
expected_se <- (log(0.98) - log(0.50)) / (2 * zcrit)

observed <- as_msurv_hr(
  hr = 0.70,
  lower = 0.50,
  upper = 0.98,
  study = "Hand check"
)

stopifnot(
  identical(observed$study, "Hand check"),
  isTRUE(all.equal(observed$yi, expected_yi, tolerance = 1e-12)),
  isTRUE(all.equal(observed$sei, expected_se, tolerance = 1e-12)),
  isTRUE(all.equal(observed$vi, expected_se^2, tolerance = 1e-12))
)

direct <- as_msurv_hr(log_hr = expected_yi, se = expected_se)

stopifnot(
  identical(direct$study, "Study 1"),
  isTRUE(all.equal(direct$yi, expected_yi, tolerance = 1e-12)),
  isTRUE(all.equal(direct$sei, expected_se, tolerance = 1e-12)),
  isTRUE(all.equal(direct$vi, expected_se^2, tolerance = 1e-12))
)

cat("as_msurv_hr hand checks passed\n")
