test_that("direct log hazard ratio input is preserved", {
  observed <- as_msurv_hr(
    log_hr = c(log(0.82), log(1.14)),
    se = c(0.10, 0.18),
    study = c("A", "B")
  )

  expect_identical(observed$study, c("A", "B"))
  expect_equal(observed$yi, c(log(0.82), log(1.14)))
  expect_equal(observed$sei, c(0.10, 0.18))
  expect_equal(observed$vi, c(0.01, 0.0324))
})

test_that("confidence intervals are converted to log scale and variance", {
  observed <- as_msurv_hr(
    hr = 0.70,
    lower = 0.50,
    upper = 0.98,
    study = "Trial A"
  )

  expected_se <- (log(0.98) - log(0.50)) / (2 * qnorm(0.975))

  expect_identical(observed$study, "Trial A")
  expect_equal(observed$yi, log(0.70))
  expect_equal(observed$sei, expected_se)
  expect_equal(observed$vi, expected_se^2)
})

test_that("default study labels are generated", {
  observed <- as_msurv_hr(
    log_hr = c(log(0.9), log(1.1)),
    se = c(0.1, 0.2)
  )

  expect_identical(observed$study, c("Study 1", "Study 2"))
})

test_that("direct input takes precedence over confidence interval input", {
  observed <- as_msurv_hr(
    hr = 0.70,
    lower = 0.50,
    upper = 0.98,
    log_hr = log(0.75),
    se = 0.22
  )

  expect_equal(observed$yi, log(0.75))
  expect_equal(observed$sei, 0.22)
  expect_equal(observed$vi, 0.22^2)
})

test_that("mixed rows can use direct and confidence interval input together", {
  observed <- as_msurv_hr(
    hr = c(NA, 0.70),
    lower = c(NA, 0.50),
    upper = c(NA, 0.98),
    log_hr = c(log(0.85), NA),
    se = c(0.14, NA),
    study = c("Direct", "CI")
  )

  expected_se <- (log(0.98) - log(0.50)) / (2 * qnorm(0.975))

  expect_identical(observed$study, c("Direct", "CI"))
  expect_equal(observed$yi, c(log(0.85), log(0.70)))
  expect_equal(observed$sei, c(0.14, expected_se))
})

test_that("invalid rows are rejected clearly", {
  expect_error(
    as_msurv_hr(log_hr = 0.2),
    "lack a complete HR input",
    fixed = TRUE
  )

  expect_error(
    as_msurv_hr(hr = 0.7, lower = 0.5),
    "lack a complete HR input",
    fixed = TRUE
  )

  expect_error(
    as_msurv_hr(hr = 0.7, lower = 0.8, upper = 0.9),
    "lower < hr < upper",
    fixed = TRUE
  )

  expect_error(
    as_msurv_hr(log_hr = 0.2, se = 0),
    "`se` values positive",
    fixed = TRUE
  )

  expect_error(
    as_msurv_hr(hr = -0.7, lower = 0.5, upper = 0.9),
    "must be finite, positive",
    fixed = TRUE
  )
})
