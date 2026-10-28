msurv_with_test_device <- function(code) {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file = file, width = 8, height = 6)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)
  force(code)
}

test_that("forest() draws ratio endpoints from the fitted values", {
  fit <- metahr(
    hr = c(0.72, 0.91, 0.64),
    lower = c(0.55, 0.78, 0.44),
    upper = c(0.94, 1.06, 0.93),
    study = c("Trial A", "Trial B", "Trial C"),
    model = "both",
    prediction = "always"
  )

  out <- msurv_with_test_device(forest(fit, prediction = TRUE))

  expect_identical(out$source, "metasurv")
  expect_true(out$log_axis)
  expect_identical(out$leftcols, "studlab")
  expect_identical(out$rightcols, c("effect.ci", "w.random"))
  expect_equal(out$pooled$random, c(fit$random$estimate, fit$random$ci))
  expect_equal(out$pooled$prediction[2:3], fit$random$prediction$interval)
  expect_equal(out$rows$lower, fit$yi - qnorm(0.975) * fit$sei)
})

test_that("forest() supports column configuration, pooled-row control, and sorting", {
  fit <- metarmstdiff(
    estimate = c(1.2, 0.8, 1.0),
    se = c(0.2, 0.3, 0.25),
    tau = c(24, 24, 24),
    study = c("A", "B", "C"),
    model = "both"
  )

  out <- msurv_with_test_device(
    forest(
      fit,
      sortvar = c(3, 1, 2),
      common = TRUE,
      random = FALSE,
      leftcols = c("studlab", "tau"),
      rightcols = c("effect", "ci", "w.fixed"),
      leftlabs = c("Study", "Tau"),
      rightlabs = c("Estimate", "CI", "Weight"),
      weight.study = "common"
    )
  )

  expect_identical(out$source, "metasurv")
  expect_identical(out$leftcols, c("studlab", "tau"))
  expect_identical(out$rightcols, c("effect", "ci", "w.fixed"))
  expect_identical(out$rows$study, c("B", "C", "A"))
  expect_equal(out$pooled$fixed, c(fit$fixed$estimate, fit$fixed$ci))
  expect_null(out$pooled$random)
})

test_that("plot() dispatches to the forest plot method", {
  fit <- metasurvdiff(
    estimate = c(0.10, 0.08, 0.05),
    se = c(0.04, 0.05, 0.03),
    time = c(12, 12, 12),
    study = c("A", "B", "C"),
    model = "fixed"
  )

  out <- msurv_with_test_device(plot(fit))

  expect_identical(out$source, "metasurv")
  expect_false(out$log_axis)
})

test_that("forest() can suppress pooled rows and hide right columns", {
  fit <- metasurvratio(
    ratio = c(1.15, 1.20, 1.08),
    lower = c(1.02, 1.05, 0.96),
    upper = c(1.30, 1.37, 1.22),
    time = c(12, 12, 12),
    study = c("A", "B", "C"),
    model = "both"
  )

  out <- msurv_with_test_device(
    forest(
      fit,
      overall = FALSE,
      rightcols = FALSE,
      backtransf = FALSE
    )
  )

  expect_identical(out$source, "metasurv")
  expect_identical(out$rightcols, character())
  expect_length(out$pooled, 0)
  expect_false(out$log_axis)
})

test_that("funnel() returns structured plotting data", {
  fit <- metarmstdiff(
    estimate = c(2.1, 1.7, 2.4),
    se = c(0.5, 0.4, 0.6),
    study = c("A", "B", "C"),
    model = "both"
  )

  out <- msurv_with_test_device(funnel(fit, model = "fixed"))

  expect_identical(out$type, "funnel")
  expect_identical(out$model, "fixed")
  expect_equal(length(out$yi), 3)
  expect_equal(length(out$sei), 3)
})
