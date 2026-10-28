test_that("fixed-effect meta-analysis matches hand calculations", {
  yi <- c(0.2, 0.5, -0.1)
  vi <- c(0.04, 0.09, 0.16)
  w <- 1 / vi
  expected_estimate <- sum(w * yi) / sum(w)
  expected_se <- sqrt(1 / sum(w))
  expected_q <- sum(w * (yi - expected_estimate)^2)
  expected_i2 <- max((expected_q - 2) / expected_q, 0) * 100

  fit <- metasurv(
    yi = yi,
    vi = vi,
    study = c("A", "B", "C"),
    measure = "Test measure",
    model = "fixed"
  )

  expect_equal(fit$fixed$estimate, expected_estimate)
  expect_equal(fit$fixed$se, expected_se)
  expect_equal(fit$heterogeneity$Q, expected_q)
  expect_equal(fit$heterogeneity$I2, expected_i2)
})

test_that("DL random-effects meta-analysis matches the closed-form tau2", {
  yi <- c(log(0.75), log(0.92), log(1.10))
  vi <- c(0.04, 0.09, 0.16)
  w <- 1 / vi
  mu_fe <- sum(w * yi) / sum(w)
  q <- sum(w * (yi - mu_fe)^2)
  expected_tau2 <- max((q - 2) / (sum(w) - sum(w^2) / sum(w)), 0)

  fit <- metasurv(
    yi = yi,
    vi = vi,
    study = c("A", "B", "C"),
    measure = "Hazard ratio",
    model = "random",
    method_tau = "DL",
    transform = "exp"
  )

  expect_equal(fit$random$tau2, expected_tau2)
})

test_that("Hartung-Knapp intervals use the expected t-based scaling", {
  yi <- c(0.2, 0.5, -0.1, 0.3)
  vi <- c(0.04, 0.05, 0.03, 0.06)

  fit <- metasurv(
    yi = yi,
    vi = vi,
    study = LETTERS[1:4],
    measure = "Test measure",
    model = "random",
    method_tau = "PM",
    hakn = TRUE,
    prediction = "always"
  )

  weights <- 1 / (vi + fit$random$tau2)
  q <- sum(weights * (yi - fit$random$estimate)^2) / (length(yi) - 1)
  expected_se <- sqrt(q / sum(weights))

  expect_equal(fit$random$se, expected_se)
  expect_match(fit$random$ci_method, "Hartung-Knapp", fixed = TRUE)
})

test_that("random-effects prediction intervals use the stored prediction formula", {
  yi <- c(0.2, 0.5, -0.1, 0.3)
  vi <- c(0.04, 0.05, 0.03, 0.06)

  fit <- metasurv(
    yi = yi,
    vi = vi,
    study = LETTERS[1:4],
    measure = "Test measure",
    model = "random",
    method_tau = "PM",
    hakn = TRUE,
    prediction = "always"
  )

  w_re <- 1 / (fit$vi + fit$random$tau2)
  expected_se <- sqrt(fit$random$tau2 + 1 / sum(w_re))
  expected_crit <- qt(0.975, df = 2)
  expected_interval <- c(
    fit$random$estimate - expected_crit * expected_se,
    fit$random$estimate + expected_crit * expected_se
  )

  expect_equal(fit$random$prediction$se, expected_se)
  expect_equal(fit$random$prediction$interval, expected_interval)
  expect_identical(fit$random$prediction$method, "Higgins-Thompson-Spiegelhalter t (k - 2 df)")
})

test_that("metasurv methods back-transform ratio measures correctly", {
  fit <- metahr(
    hr = c(0.72, 0.91, 0.64),
    lower = c(0.55, 0.78, 0.44),
    upper = c(0.94, 1.06, 0.93),
    study = c("Trial A", "Trial B", "Trial C"),
    model = "both",
    prediction = "always"
  )

  random_coef <- coef(fit, model = "random", transf = TRUE)
  random_ci <- confint(fit, model = "random", transf = TRUE)
  random_pi <- confint(fit, model = "random", transf = TRUE, type = "prediction")
  pred <- predict(fit, transf = TRUE)

  expect_s3_class(fit, "metahr")
  expect_true(unname(random_coef) > 0)
  expect_true(random_ci[1, "lower"] < random_ci[1, "upper"])
  expect_true(random_pi[1, "lower"] < random_pi[1, "upper"])
  expect_true(pred$interval[1] < pred$interval[2])
  expect_equal(length(fitted(fit, transf = TRUE)), 3)
})
