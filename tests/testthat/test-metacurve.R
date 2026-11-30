set.seed(1)
D <- data.frame(study = rep(c("A", "B", "C", "D"), each = 200), arm = rep(0:1, 400),
                time = rexp(800, rep(c(.10, .07), 400)), status = rbinom(800, 1, .8))

test_that("metacurve matches a direct fit at each horizon", {
  cv <- metacurve(D, "rmstdiff", experimental = 1, horizons = c(3, 6), time_unit = "months")
  e <- ipdcontrast(D, "rmstdiff", 1, tau = 6)
  f <- suppressWarnings(metarmstdiff(estimate = e$estimate, se = e$se, study = e$study, tau = 6))$random
  expect_equal(unlist(cv[2, c("estimate", "lower", "upper", "tau2")]),
    c(estimate = f$estimate, lower = f$ci[1], upper = f$ci[2], tau2 = f$tau2))
  expect_equal(cv$k, c(4, 4)); expect_s3_class(cv, "metacurve")
  s <- metacurve(D, "survdiff", experimental = 1, horizons = 5, model = "fixed")
  e <- ipdcontrast(D, "survdiff", 1, t = 5)
  f <- suppressWarnings(metasurvdiff(estimate = e$estimate, se = e$se, study = e$study, time = 5,
    model = "fixed"))
  expect_equal(s$estimate, f$fixed$estimate); expect_equal(attr(s, "model"), "fixed effect")
})

test_that("metacurve leaves unfittable horizons NA, collects warnings and plots", {
  cv <- metacurve(D, "survdiff", experimental = 1, horizons = c(1e-4, 4))
  expect_true(is.na(cv$estimate[1])); expect_true(is.finite(cv$estimate[2]))
  expect_true(length(attr(cv, "warnings")) > 0)
  expect_error(metacurve(D, "rmstdiff", experimental = 1, horizons = 4, methodtau = "XX"), "REML")
  expect_equal(nrow(metacurve(D, "rmstdiff", experimental = 1)), 40)
  pdf(NULL); on.exit(dev.off()); expect_identical(plot(cv), cv)
})
