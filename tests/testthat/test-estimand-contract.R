test_that("HR reconstruction routes produce the expected log-HR and variance", {
  oe <- as_msurv_hr(oe = -5, v = 25, outcome = "OS")
  expect_equal(oe$yi, -0.2)
  expect_equal(oe$sei, 0.2)
  expect_identical(oe$extraction_method, "logrank_oe_v")

  z <- as_msurv_hr(logrank_z = -2, v = 25, outcome = "OS")
  expect_equal(z$yi, -0.4)
  expect_equal(z$sei, 0.2)

  p <- as_msurv_hr(
    p_value = 0.05, events = 100, logrank_sign = -1,
    allocation_ratio = 1, outcome = "OS"
  )
  expect_equal(p$sei, 0.2)
  expect_equal(p$yi, -qnorm(0.975) * 0.2)
})

test_that("effect direction is normalized", {
  dat <- as_msurv_hr(
    hr = 2, lower = 1.2, upper = 3.3,
    direction = "comparator_vs_experimental"
  )
  expect_equal(dat$yi, -log(2))
  expect_identical(dat$direction, "experimental_vs_comparator")
})

test_that("arm-level difference and ratio constructors apply delta methods", {
  diff <- as_msurv_rmst_diff(
    experimental_estimate = 10, comparator_estimate = 8,
    experimental_se = 1, comparator_se = 0.5,
    tau = 12, time_unit = "months"
  )
  expect_equal(diff$yi, 2)
  expect_equal(diff$vi, 1.25)

  ratio <- as_msurv_rmst_ratio(
    experimental_estimate = 10, comparator_estimate = 8,
    experimental_se = 1, comparator_se = 0.5,
    tau = 12, time_unit = "months"
  )
  expect_equal(ratio$yi, log(1.25))
  expect_equal(ratio$vi, 1 / 100 + 0.25 / 64)

  expect_error(
    as_msurv_survdiff(
      experimental_estimate = 1.2, comparator_estimate = 0.8,
      experimental_se = 0.1, comparator_se = 0.1, time = 12
    ),
    "must not exceed 1"
  )
})

test_that("incompatible estimands and dependent effects are rejected", {
  expect_error(
    metasurv_hr(
      hr = c(0.8, 0.9), lower = c(0.6, 0.7), upper = c(1, 1.1),
      outcome = c("OS", "PFS"), model = "fixed"
    ),
    "Incompatible `outcome`"
  )
  expect_error(
    metasurv_hr(
      hr = c(0.8, 0.9), lower = c(0.6, 0.7), upper = c(1, 1.1),
      study = c("Same study", "Same study"), outcome = "OS", model = "fixed"
    ),
    "Potentially dependent effects"
  )
})

test_that("confint honors requested levels and influence refits studies", {
  fit <- suppressWarnings(metasurv_hr(
    hr = c(0.7, 0.8, 0.9, 1.0, 1.1),
    lower = c(0.5, 0.6, 0.7, 0.8, 0.9),
    upper = c(0.98, 1.05, 1.15, 1.25, 1.35),
    outcome = "OS"
  ))
  ci95 <- confint(fit, level = 0.95)
  ci80 <- confint(fit, level = 0.80)
  expect_lt(ci80[1, 2] - ci80[1, 1], ci95[1, 2] - ci95[1, 1])
  diagnostics <- influence(fit)
  expect_s3_class(diagnostics, "influence.metasurv")
  expect_equal(nrow(diagnostics), 5)
})

test_that("small-k prediction is suppressed unless explicitly requested", {
  fit <- suppressWarnings(msurv_meta(
    yi = c(-0.2, -0.1, 0.1), vi = c(0.04, 0.05, 0.06),
    measure = "Test", model = "random", hakn = TRUE
  ))
  expect_null(fit$random$prediction)
  expect_error(predict(fit), "No prediction interval is stored")

  forced <- suppressWarnings(msurv_meta(
    yi = c(-0.2, -0.1, 0.1), vi = c(0.04, 0.05, 0.06),
    measure = "Test", model = "random", hakn = TRUE,
    prediction = "always"
  ))
  expect_false(is.null(forced$random$prediction))
})

test_that("random-effects sensitivity reports all inference methods", {
  fit <- suppressWarnings(msurv_meta(
    yi = c(-0.4, -0.2, -0.1, 0, 0.1),
    vi = rep(0.04, 5), measure = "Test", model = "random", hakn = TRUE
  ))
  sensitivity <- metasurv_sensitivity(fit, transf = FALSE)
  expect_s3_class(sensitivity, "metasurv_sensitivity")
  expect_identical(sensitivity$method, c(
    "Conventional Wald", "Hartung-Knapp", "Modified Hartung-Knapp"
  ))
  expect_true(is.logical(attr(sensitivity, "conclusion_agreement")))
})
