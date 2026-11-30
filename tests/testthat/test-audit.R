# Regressions found in the statistical audit (0.1.0.9007).

test_that("metarmstratio() keeps estimand-contract warnings", {
  w <- suppressWarnings(metarmstratio(log_ratio = c(.1, .2, .15), se = .05, tau = 12,
    outcome = c("OS", "PFS", "OS"), allow_incompatible = TRUE))$warnings
  expect_true(any(grepl("Incompatible `outcome`", w)))
  expect_true(any(grepl("`time_unit` is unspecified", w)))
})

test_that("ipdcontrast() accepts the status codings of survival::Surv()", {
  set.seed(3)
  d <- data.frame(study = rep(c("A", "B"), each = 200), arm = rep(rep(0:1, each = 100), 2),
                  time = rexp(400, .08), status = rbinom(400, 1, .7))
  for (m in c("survdiff", "rmstdiff")) {
    a <- ipdcontrast(d, m, experimental = 1, t = 10, tau = 12)
    expect_equal(ipdcontrast(transform(d, status = status + 1L), m, experimental = 1, t = 10, tau = 12), a)
    expect_equal(ipdcontrast(transform(d, status = status == 1), m, experimental = 1, t = 10, tau = 12), a)
  }
  km <- summary(survival::survfit(survival::Surv(time, status) ~ arm, d[d$study == "A", ]), times = 10)
  expect_equal(ipdcontrast(d, "survdiff", experimental = 1, t = 10)$estimate[1], diff(km$surv))
  expect_error(ipdcontrast(transform(d, status = status + 3L), "hr", experimental = 1), "coded")
})

test_that("arm-level RMST above tau is rejected", {
  expect_error(esrmstdiff(experimental_estimate = 30, comparator_estimate = 20,
    experimental_se = 1, comparator_se = 1, tau = 24), "cannot be larger")
  expect_error(esrmstratio(experimental_estimate = 20, comparator_estimate = 25,
    experimental_se = 1, comparator_se = 1, tau = 24), "cannot be larger")
})

test_that("test of the overall effect matches metafor", {
  skip_if_not_installed("metafor")
  d <- metafor::escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = metadat::dat.bcg)
  for (h in list(c(FALSE, FALSE), c(TRUE, FALSE), c(TRUE, TRUE))) {
    f <- metasurv(d$yi, vi = d$vi, measure = "x", model = "both", hakn = h[1], adhochakn = h[2])
    r <- metafor::rma(d$yi, d$vi, test = if (h[1]) if (h[2]) "adhoc" else "knha" else "z")
    expect_equal(f$random$test$statistic, r$zval, tolerance = 1e-5)
    expect_equal(f$random$test$pvalue, r$pval, tolerance = 1e-5)
    expect_equal(f$random$test$df, if (h[1]) 12 else Inf)
  }
  fe <- metafor::rma(d$yi, d$vi, method = "EE")
  expect_equal(f$fixed$test$statistic, fe$zval, tolerance = 1e-10)
  expect_output(print(summary(f)), "z = -10.6247, p < 0.0001")
})

test_that("fixed-effect heterogeneity records its tau2 method; k < 3 PI is announced", {
  d <- msurvhrexample
  y <- log(d$hr); v <- ((log(d$upper) - log(d$lower)) / (2 * qnorm(.975)))^2
  expect_identical(metasurv(y, vi = v, measure = "x", model = "fixed")$heterogeneity$tau2_method, "DL")
  expect_warning(metasurv(y[1:2], vi = v[1:2], measure = "x", prediction = "always"), "at least three")
})

test_that("trim-and-fill R0 handles tied (rounded) effects like metafor", {
  skip_if_not_installed("metafor")
  hr <- c(1, 0.9, 1, 1, 0.8, 0.5, 1, 0.8); se <- c(0.2, 0.2, 0.1, 0.1, 0.2, 0.3, 0.3, 0.2)
  x <- metasurv(yi = log(hr), sei = se, measure = "HR", methodtau = "DL", hakn = FALSE)
  r <- metafor::trimfill(metafor::rma(log(hr), se^2, method = "DL"), side = "right", estimator = "R0")
  expect_identical(trimfill(x, side = "right", estimator = "R0")$k0, r$k0)
})

test_that("fixed-effect meta-regression uses z tests and reports I2; R2 is 0 without tau2", {
  skip_if_not_installed("metafor")
  d <- metafor::escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = metadat::dat.bcg)
  m <- metareg(metasurv(d$yi, vi = d$vi, measure = "x", model = "fixed"), ~ ablat, data = d)
  r <- metafor::rma(yi, vi, mods = ~ ablat, data = d, method = "EE")
  expect_equal(m$coefficients$p[2], r$pval[2], tolerance = 1e-8)
  expect_equal(m$I2, r$I2, tolerance = 1e-8)
  z <- suppressWarnings(metasurv(rep(.1, 6), vi = d$vi[1:6], measure = "x"))
  expect_identical(metareg(z, ~ x, data = data.frame(x = 1:6))$R2, 0)
})

test_that("a ratio with the SE of its log is read as the direct route", {
  expect_equal(esrmstratio(ratio = 1.1, se = .05, tau = 12)$yi, log(1.1))
  expect_equal(essurvratio(ratio = 1.1, se = .05, time = 12)$yi, log(1.1))
  expect_equal(eshr(hr = .8, se = .1)$yi, log(.8))
})
