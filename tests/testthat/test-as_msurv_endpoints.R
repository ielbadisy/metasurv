test_that("RMST difference standardization works from direct and CI input", {
  direct <- as_msurv_rmst_diff(
    estimate = c(1.2, -0.4),
    se = c(0.3, 0.2),
    tau = c(24, 24),
    study = c("A", "B")
  )

  expect_equal(direct$yi, c(1.2, -0.4))
  expect_equal(direct$vi, c(0.09, 0.04))
  expect_equal(direct$tau, c(24, 24))

  ci <- as_msurv_rmst_diff(
    estimate = 1.0,
    lower = 0.4,
    upper = 1.6,
    tau = 36,
    study = "Trial A"
  )

  expect_equal(ci$yi, 1.0)
  expect_equal(ci$sei, (1.6 - 0.4) / (2 * qnorm(0.975)))
  expect_equal(ci$tau, 36)
})

test_that("RMST ratio standardization works on the log scale", {
  observed <- as_msurv_rmst_ratio(
    ratio = 1.15,
    lower = 1.02,
    upper = 1.30,
    tau = 24,
    study = "Trial A"
  )

  expected_se <- (log(1.30) - log(1.02)) / (2 * qnorm(0.975))

  expect_equal(observed$yi, log(1.15))
  expect_equal(observed$sei, expected_se)
  expect_equal(observed$tau, 24)
})

test_that("fixed-time survival constructors validate time and bounds", {
  diff <- as_msurv_survdiff(
    estimate = 0.10,
    lower = 0.02,
    upper = 0.18,
    time = 12,
    study = "Trial A"
  )

  expect_equal(diff$yi, 0.10)
  expect_equal(diff$time, 12)

  ratio <- as_msurv_survratio(
    ratio = 1.20,
    lower = 1.05,
    upper = 1.37,
    time = 12,
    study = "Trial A"
  )

  expect_equal(ratio$yi, log(1.20))
  expect_equal(ratio$time, 12)

  expect_error(
    as_msurv_survdiff(estimate = 1.2, se = 0.1, time = 12),
    "supported upper bound of 1",
    fixed = TRUE
  )

  expect_error(
    as_msurv_survratio(ratio = 1.2, lower = 1.0, upper = 1.3),
    "argument \"time\" is missing",
    fixed = TRUE
  )
})

test_that("median survival standardization works on the raw scale", {
  observed <- as_msurv_median(
    estimate = 2.4,
    lower = 1.4,
    upper = 3.4,
    study = "Trial A"
  )

  expect_equal(observed$yi, 2.4)
  expect_equal(observed$sei, (3.4 - 1.4) / (2 * qnorm(0.975)))
})
