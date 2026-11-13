test_that("metasurv generics forward foreign objects to metafor", {
  skip_if_not_installed("metafor")
  suppressPackageStartupMessages(library(metafor))
  on.exit(detach("package:metafor", unload = FALSE), add = TRUE)
  dat <- metafor::escalc(measure = "RR", ai = c(4, 6, 3, 62, 33, 180),
    n1i = c(123, 306, 231, 13598, 5069, 1541), ci = c(11, 29, 11, 248, 47, 372),
    n2i = c(139, 303, 220, 12867, 5808, 1451))
  res <- metafor::rma(yi, vi, data = dat)
  expect_no_error(msurv_with_test_device(metasurv::forest(res)))
  expect_no_error(msurv_with_test_device(metasurv::funnel(res)))
  expect_s3_class(metasurv::trimfill(res), "rma")
  expect_no_error(msurv_with_test_device(metasurv::baujat(res)))
  expect_no_error(msurv_with_test_device(metasurv::radial(res)))
  # and metasurv fits work through metafor's generics
  fit <- suppressWarnings(metahr(hr = c(0.62, 0.81, 0.70, 0.95, 0.55, 0.88),
    lower = c(0.45, 0.66, 0.52, 0.78, 0.38, 0.70),
    upper = c(0.85, 0.99, 0.94, 1.16, 0.80, 1.11)))
  expect_no_error(msurv_with_test_device(metafor::forest(fit)))
  expect_s3_class(metafor::trimfill(fit), "trimfill.metasurv")
})

test_that("default methods error clearly without metafor or meta", {
  skip_if(isNamespaceLoaded("metafor") || isNamespaceLoaded("meta"))
  expect_error(forest(1:3), "No `forest\\(\\)` method")
})

test_that("deprecated argument spellings still work with a warning", {
  hr <- c(0.62, 0.81, 0.70, 0.95, 0.55, 0.88)
  lo <- c(0.45, 0.66, 0.52, 0.78, 0.38, 0.70)
  up <- c(0.85, 0.99, 0.94, 1.16, 0.80, 1.11)
  new <- suppressWarnings(metahr(hr = hr, lower = lo, upper = up,
    methodtau = "DL", adhochakn = FALSE))
  expect_warning(old <- metahr(hr = hr, lower = lo, upper = up,
    method_tau = "DL", adhoc_hakn = FALSE), "deprecated")
  expect_equal(old$random$estimate, new$random$estimate)
  expect_identical(new$methodtau, "DL")
  expect_identical(old$adhochakn, FALSE)
  expect_warning(metasurv(yi = c(0.1, 0.3, 0.2), vi = c(0.01, 0.02, 0.03),
    measure = "x", method_tau = "PM"), "deprecated")
  expect_warning(metareg(new, ~ year, data = data.frame(year = 1:6),
    method_tau = "DL"), "deprecated")
})

test_that("glued example data name is available alongside the old one", {
  expect_identical(metasurv::msurvhrexample, metasurv::msurv_hr_example)
})

test_that("prediction interval df can follow metafor's k - 1 convention", {
  yi <- c(0.1, 0.3, 0.2, 0.5, 0.0, 0.4)
  vi <- c(0.02, 0.03, 0.04, 0.02, 0.05, 0.03)
  f2 <- metasurv(yi = yi, vi = vi, measure = "x")
  f1 <- metasurv(yi = yi, vi = vi, measure = "x", predictiondf = "k-1")
  expect_equal(f2$random$prediction$df, 4L)
  expect_equal(f1$random$prediction$df, 5L)
  skip_if_not_installed("metafor")
  p <- predict(metafor::rma(yi, vi, test = "t"))
  expect_equal(f1$random$prediction$interval, c(p$pi.lb, p$pi.ub),
    tolerance = 1e-4)
})

test_that("reconstructkm recovers events on an exact rare-event curve", {
  set.seed(1)
  n <- 20000
  te <- stats::rexp(n, 0.0004)
  tc <- pmin(stats::runif(n, 8, 16), stats::rexp(n, 0.02))
  time <- pmin(te, tc)
  status <- as.integer(te <= tc)
  f <- survival::survfit(survival::Surv(time, status) ~ 1)
  trisk <- seq(0, 14, by = 2)
  nrisk <- vapply(trisk, function(x) sum(time >= x), numeric(1))
  ipd <- reconstructkm(c(0, f$time), c(1, f$surv), trisk, nrisk)
  expect_true(min(f$surv) > 0.99)
  expect_lte(abs(sum(ipd$status) - sum(status)), 1)
})
