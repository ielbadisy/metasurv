test_that("study SEs use the CI level, not the pooled level", {
  fit <- suppressWarnings(metahr(
    hr = c(0.7, 0.8, 0.9), lower = c(0.5, 0.6, 0.7), upper = c(0.98, 1.07, 1.16),
    study = c("A", "B", "C"), level = 0.9
  ))
  expected <- log(c(0.98, 1.07, 1.16) / c(0.5, 0.6, 0.7)) / (2 * stats::qnorm(0.975))
  expect_equal(fit$sei, expected, tolerance = 1e-12)
  expect_equal(fit$level, 0.9)
})

test_that("CI levels can differ by row", {
  e <- eshr(hr = c(0.7, 0.7), lower = c(0.5, 0.5), upper = c(0.98, 0.98),
    level = c(0.95, 0.90))
  z <- stats::qnorm((1 + c(0.95, 0.90)) / 2)
  expect_equal(e$sei, log(0.98 / 0.5) / (2 * z), tolerance = 1e-12)
})

test_that("a rounded CI bound equal to the estimate is accepted with a warning", {
  expect_warning(e <- eshr(hr = 0.7, lower = 0.7, upper = 0.9), "asymmetric")
  expect_equal(e$yi, log(0.7))
})

test_that("inputs that are not used are reported", {
  expect_warning(
    eshr(log_hr = log(0.7), se = 0.1, oe = -5, v = 20),
    "ignored"
  )
})

test_that("arm-level input cannot have its direction reversed", {
  expect_error(
    esrmstdiff(experimental_estimate = 10, comparator_estimate = 8,
      experimental_se = 1, comparator_se = 1, tau = 12,
      direction = "comparator_vs_experimental"),
    "cannot be reversed"
  )
})

test_that("tau2 and its Q-profile interval are scale equivariant", {
  yi <- log(c(0.45, 0.91, 0.60, 1.30, 0.50, 0.85, 1.10, 0.70))
  vi <- c(0.020, 0.015, 0.035, 0.025, 0.045, 0.010, 0.030, 0.022)
  c0 <- 1e-4
  for (m in c("DL", "PM", "REML")) {
    expect_equal(metasurv:::msurv_tau2(c0 * yi, c0^2 * vi, m),
      c0^2 * metasurv:::msurv_tau2(yi, vi, m), tolerance = 1e-8)
  }
  expect_equal(metasurv:::msurv_tau2_interval(c0 * yi, c0^2 * vi, 0.95),
    c0^2 * metasurv:::msurv_tau2_interval(yi, vi, 0.95), tolerance = 1e-8)
})

test_that("tau2 is exactly zero at the boundary", {
  yi <- rep(0.1, 5)
  vi <- c(0.02, 0.03, 0.04, 0.05, 0.06)
  for (m in c("DL", "PM", "REML")) {
    expect_identical(metasurv:::msurv_tau2(yi, vi, m), 0)
  }
})

test_that("I2 from DL tau2 equals (Q - df) / Q", {
  yi <- log(c(0.45, 0.91, 0.60, 1.30, 0.50, 0.85, 1.10, 0.70))
  vi <- c(0.020, 0.015, 0.035, 0.025, 0.045, 0.010, 0.030, 0.022)
  fit <- metasurv(yi = yi, vi = vi, measure = "Test", model = "fixed")
  h <- fit$heterogeneity
  expect_equal(h$I2, 100 * (h$Q - h$Q_df) / h$Q, tolerance = 1e-12)
})

test_that("the prediction interval uses the conventional SE and k - 2 df", {
  yi <- log(c(0.45, 0.91, 0.60, 1.30, 0.50, 0.85, 1.10, 0.70))
  vi <- c(0.020, 0.015, 0.035, 0.025, 0.045, 0.010, 0.030, 0.022)
  fit <- suppressWarnings(metasurv(yi = yi, vi = vi, measure = "Test",
    model = "random", method_tau = "REML", hakn = TRUE, prediction = "always"))
  w <- 1 / (vi + fit$random$tau2)
  se <- sqrt(fit$random$tau2 + 1 / sum(w))
  crit <- stats::qt(0.975, df = length(yi) - 2)
  expect_equal(fit$random$prediction$interval,
    fit$random$estimate + c(-1, 1) * crit * se, tolerance = 1e-12)
})

sim_two_arms <- function(seed) {
  set.seed(seed)
  arm <- function(n, scale) {
    tt <- stats::rweibull(n, 1.2, scale)
    cc <- stats::runif(n, 4, 30)
    data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc))
  }
  d <- rbind(cbind(arm(150, 14), arm = "trt"), cbind(arm(150, 10), arm = "ctl"))
  d$study <- "S"
  d
}

test_that("ipdcontrast returns the log HR and its SE from coxph", {
  d <- sim_two_arms(2026)
  e <- ipdcontrast(d, "hr", experimental = "trt")
  cx <- survival::coxph(survival::Surv(time, status) ~ I(arm == "trt"), d,
    ties = "efron")
  expect_equal(e$estimate, unname(stats::coef(cx)), tolerance = 1e-10)
  expect_equal(e$se, unname(sqrt(stats::vcov(cx)[1, 1])), tolerance = 1e-10)
  expect_equal(e$hr, exp(e$estimate))
  fit <- metahr(log_hr = e$estimate, se = e$se, study = e$study, model = "fixed")
  expect_equal(fit$fixed$estimate, e$estimate)
})

test_that("ipdcontrast matches named tau values to studies", {
  d <- rbind(transform(sim_two_arms(1), study = "A"),
    transform(sim_two_arms(2), study = "B"))
  e <- ipdcontrast(d, "rmstdiff", experimental = "trt", tau = c(B = 12, A = 18))
  ea <- ipdcontrast(d[d$study == "A", ], "rmstdiff", experimental = "trt", tau = 18)
  expect_equal(e$estimate[e$study == "A"], ea$estimate)
  expect_error(ipdcontrast(d, "rmstdiff", experimental = "trt", tau = c(1, 2, 3)))
})

test_that("an unreachable reported event total triggers a warning", {
  d <- sim_two_arms(7)
  a <- d[d$arm == "trt", ]
  f <- survival::survfit(survival::Surv(time, status) ~ 1, a)
  trisk <- c(0, 6, 12, 18)
  nrisk <- vapply(trisk, function(z) sum(a$time >= z), numeric(1))
  expect_warning(
    reconstructkm(c(0, f$time), c(1, f$surv), trisk, nrisk,
      totevents = sum(a$status) + 60),
    "not the reported"
  )
})
