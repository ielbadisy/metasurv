msurv_with_test_device <- function(code) {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file = file, width = 8, height = 6)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)
  force(code)
}

test_that("forest() delegates to meta::forest() for ratio endpoints", {
  skip_if_not_installed("meta")

  fit <- metasurv_hr(
    hr = c(0.72, 0.91, 0.64),
    lower = c(0.55, 0.78, 0.44),
    upper = c(0.94, 1.06, 0.93),
    study = c("Trial A", "Trial B", "Trial C"),
    model = "both",
    prediction = "always"
  )

  out <- msurv_with_test_device(forest(fit, prediction = TRUE))

  expect_identical(out$source, "meta::forest")
  expect_true(inherits(out$meta_object, "meta"))
  expect_identical(out$leftcols, "studlab")
  expect_identical(out$rightcols, c("effect.ci", "w.random"))
  expect_identical(out$meta_object$prediction, TRUE)
  expect_equal(out$meta_object$TE.random, fit$random$estimate)
  expect_equal(out$meta_object$lower.predict, fit$random$prediction$interval[1])
  expect_equal(out$meta_object$upper.predict, fit$random$prediction$interval[2])
})

test_that("forest() supports column configuration, pooled-row control, and sorting", {
  skip_if_not_installed("meta")

  fit <- metasurv_rmst_diff(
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

  expect_identical(out$source, "meta::forest")
  expect_identical(out$leftcols, c("studlab", "tau"))
  expect_identical(out$rightcols, c("effect", "ci", "w.fixed"))
  expect_equal(out$meta_object$TE.common, fit$fixed$estimate)
  expect_equal(out$meta_object$lower.common, fit$fixed$ci[1])
  expect_equal(out$meta_object$upper.common, fit$fixed$ci[2])
})

test_that("plot() dispatches to the forest plot method", {
  skip_if_not_installed("meta")

  fit <- metasurv_survdiff(
    estimate = c(0.10, 0.08, 0.05),
    se = c(0.04, 0.05, 0.03),
    time = c(12, 12, 12),
    study = c("A", "B", "C"),
    model = "fixed"
  )

  out <- msurv_with_test_device(plot(fit))

  expect_identical(out$source, "meta::forest")
  expect_true(inherits(out$meta_object, "meta"))
})

test_that("forest() can suppress pooled rows and hide right columns", {
  skip_if_not_installed("meta")

  fit <- metasurv_survratio(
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

  expect_identical(out$source, "meta::forest")
  expect_identical(out$rightcols, character())
  expect_equal(out$meta_object$TE.random, fit$random$estimate)
})

test_that("funnel() returns structured plotting data", {
  fit <- metasurv_median(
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
