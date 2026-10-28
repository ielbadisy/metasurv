test_that("RMST wrappers protect against incompatible truncation times", {
  expect_error(
    metasurv_rmst_diff(
      estimate = c(1.2, 0.8),
      se = c(0.2, 0.3),
      tau = c(24, 36),
      study = c("A", "B")
    ),
    "RMST truncation times are incompatible",
    fixed = TRUE
  )

  expect_warning(
    metasurv_rmst_ratio(
      ratio = c(1.10, 1.05),
      lower = c(1.01, 0.98),
      upper = c(1.20, 1.12),
      tau = c(24, 36),
      study = c("A", "B"),
      allow_incompatible = TRUE
    ),
    "RMST truncation times are incompatible",
    fixed = TRUE
  )

  expect_warning(
    metasurv_rmst_diff(
      estimate = c(1.2, 0.8),
      se = c(0.2, 0.3),
      tau = c(NA, NA),
      study = c("A", "B")
    ),
    "RMST truncation times were not supplied",
    fixed = TRUE
  )
})

test_that("fixed-time wrappers protect against incompatible time points", {
  expect_error(
    metasurv_survdiff(
      estimate = c(0.10, 0.08),
      se = c(0.04, 0.05),
      time = c(12, 24),
      study = c("A", "B")
    ),
    "Fixed-time survival time points are incompatible",
    fixed = TRUE
  )

  expect_warning(
    metasurv_survratio(
      ratio = c(1.15, 1.20),
      lower = c(1.02, 1.05),
      upper = c(1.30, 1.37),
      time = c(12, 24),
      study = c("A", "B"),
      allow_incompatible = TRUE
    ),
    "Fixed-time survival time points are incompatible",
    fixed = TRUE
  )
})

test_that("median survival meta-analysis fits as a raw-scale endpoint", {
  fit <- metasurv_median(
    estimate = c(2.1, 1.7, 2.4),
    se = c(0.5, 0.4, 0.6),
    study = c("A", "B", "C"),
    model = "both"
  )

  expect_s3_class(fit, "metasurv_median")
  expect_equal(fit$natural_scale, "median survival difference")
})
