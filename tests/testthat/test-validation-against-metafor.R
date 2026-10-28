test_that("fixed and random effects agree with metafor on generic inputs", {
  skip_if_not_installed("metafor")

  yi <- c(log(0.72), log(0.91), log(0.64), log(1.05))
  vi <- c(0.04, 0.03, 0.07, 0.05)

  fit_fe <- msurv_meta(
    yi = yi,
    vi = vi,
    study = paste("Study", 1:4),
    measure = "Hazard ratio",
    model = "fixed",
    transform = "exp"
  )
  ref_fe <- metafor::rma.uni(yi = yi, vi = vi, method = "FE")

  expect_equal(fit_fe$fixed$estimate, as.numeric(ref_fe$b), tolerance = 1e-8)
  expect_equal(fit_fe$fixed$se, ref_fe$se, tolerance = 1e-8)

  fit_dl <- msurv_meta(
    yi = yi,
    vi = vi,
    study = paste("Study", 1:4),
    measure = "Hazard ratio",
    model = "random",
    method_tau = "DL",
    transform = "exp"
  )
  ref_dl <- metafor::rma.uni(yi = yi, vi = vi, method = "DL")

  expect_equal(fit_dl$random$estimate, as.numeric(ref_dl$b), tolerance = 1e-8)
  expect_equal(fit_dl$random$tau2, ref_dl$tau2, tolerance = 1e-8)

  fit_reml <- msurv_meta(
    yi = yi,
    vi = vi,
    study = paste("Study", 1:4),
    measure = "Hazard ratio",
    model = "random",
    method_tau = "REML",
    transform = "exp"
  )
  ref_reml <- metafor::rma.uni(yi = yi, vi = vi, method = "REML")

  expect_equal(fit_reml$random$estimate, as.numeric(ref_reml$b), tolerance = 1e-5)
  expect_equal(fit_reml$random$tau2, ref_reml$tau2, tolerance = 1e-5)

  fit_pm <- msurv_meta(
    yi = yi,
    vi = vi,
    study = paste("Study", 1:4),
    measure = "Hazard ratio",
    model = "random",
    method_tau = "PM",
    transform = "exp"
  )
  ref_pm <- metafor::rma.uni(yi = yi, vi = vi, method = "PM")

  expect_equal(fit_pm$random$estimate, as.numeric(ref_pm$b), tolerance = 1e-8)
  expect_equal(fit_pm$random$tau2, ref_pm$tau2, tolerance = 1e-8)
})
