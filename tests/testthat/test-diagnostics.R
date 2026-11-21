dg_fit <- function(model = "random", k = 10, seed = 5) {
  set.seed(seed)
  vi <- stats::runif(k, 0.01, 0.06)
  yi <- log(0.8) + stats::rnorm(k, 0, sqrt(vi + 0.02))
  suppressWarnings(metahr(log_hr = yi, se = sqrt(vi), study = paste("S", seq_len(k)),
    model = model))
}

test_that("leave-one-out rows equal refits without each study", {
  fit <- dg_fit()
  l <- leaveoneout(fit)
  ref <- suppressWarnings(metasurv(yi = fit$yi[-3], vi = fit$vi[-3], measure = "x"))
  expect_equal(l$estimate[3], ref$random$estimate)
  expect_equal(l$tau2[3], ref$random$tau2)
  expect_s3_class(l, "leaveoneout.metasurv")
})

test_that("the last cumulative row is the full analysis", {
  fit <- dg_fit()
  cm <- cumulative(fit, order = rev(seq_len(fit$k)))
  expect_equal(cm$estimate[fit$k], fit$random$estimate)
  expect_equal(cm$added[1], fit$study[fit$k])
  expect_equal(cm$k, seq_len(fit$k))
})

test_that("fixed-effect subgroup test equals Q minus the within-subgroup Q", {
  fit <- dg_fit("fixed")
  g <- rep(c("a", "b"), 5)
  s <- subgroup(fit, g)
  qw <- sum(vapply(s$fits, function(f) f$heterogeneity$Q, numeric(1)))
  expect_equal(s$test$Q, fit$heterogeneity$Q - qw, tolerance = 1e-10)
  expect_error(subgroup(fit, rep("a", 10)), "two subgroups")
})

test_that("Egger lm test equals the standard normal deviate regression", {
  fit <- dg_fit()
  e <- eggertest(fit)
  snd <- fit$yi / fit$sei
  ref <- summary(stats::lm(snd ~ I(1 / fit$sei)))$coefficients
  expect_equal(e$statistic, ref[1, "t value"], tolerance = 1e-10)
  expect_equal(e$p, ref[1, "Pr(>|t|)"], tolerance = 1e-10)
  expect_equal(e$limit, ref[2, "Estimate"], tolerance = 1e-10)
})

test_that("trim-and-fill imputes mirror images about the trimmed centre", {
  set.seed(11)
  vt <- stats::runif(20, 0.005, 0.1)
  yt <- 0.2 + stats::rnorm(20, 0, sqrt(vt)) + 1.2 * sqrt(vt)
  fit <- suppressWarnings(metasurv(yi = yt, vi = vt, measure = "x"))
  tf <- trimfill(fit)
  expect_identical(tf$side, "left")
  expect_gt(tf$k0, 0)
  expect_equal(tf$fit$k, 20 + tf$k0)
  expect_lt(tf$fit$random$estimate, fit$random$estimate)
  sym <- suppressWarnings(metasurv(yi = c(-0.2, 0.2, -0.1, 0.1, 0), vi = rep(0.02, 5),
    measure = "x"))
  expect_equal(trimfill(sym)$k0, 0)
})

test_that("trim-and-fill is not fooled by floating-point noise on a symmetric funnel", {
  y0 <- c(-0.2, 0.2, -0.1, 0.1, 0); y1 <- c(-0.3, -0.1, 0.1, 0.3, -0.2, 0.2, 0)
  v1 <- c(0.04, 0.01, 0.01, 0.04, 0.02, 0.02, 0.03)
  k0 <- function(y, v, e) trimfill(suppressWarnings(metasurv(yi = y, vi = v, measure = "x")),
    side = "left", estimator = e)$k0
  for (s in c(seq(-1, 1, by = 0.037), 1 / 3, pi)) for (e in c("L0", "R0")) {
    expect_equal(k0(y0 + s, rep(0.02, 5), e), 0)
    expect_equal(k0(y1 + s, v1, e), 0)
  }
  expect_equal(msurv_tfrank(c(-0.1, 1e-17, 0.1 + 1e-16, 0.3), 1e-9), c(-2.5, 0, 2.5, 4))
})

test_that("trim-and-fill matches metafor on asymmetric data", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  d <- metafor::escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = metadat::dat.bcg)
  e2 <- metadat::dat.egger2001
  d2 <- metafor::escalc("OR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = e2)
  for (z in list(d, d2)) for (e in c("L0", "R0")) {
    a <- trimfill(suppressWarnings(metasurv(yi = z$yi, vi = z$vi, measure = "x")), estimator = e)
    b <- metafor::trimfill(metafor::rma(z$yi, z$vi), estimator = e, side = a$side)
    expect_equal(a$k0, b$k0)
    expect_equal(a$fit$random$estimate, as.numeric(b$beta), tolerance = 1e-4)
  }
})

test_that("Baujat and radial coordinates follow their definitions", {
  fit <- dg_fit("fixed")
  b <- msurv_with_test_device(baujat(fit))
  expect_equal(sum(b$contribution), fit$heterogeneity$Q, tolerance = 1e-10)
  r <- msurv_with_test_device(radial(fit, studlab = TRUE))
  expect_equal(r$z, fit$yi / fit$sei)
})

test_that("all diagnostic plots draw", {
  fit <- dg_fit()
  expect_silent(msurv_with_test_device(forest(leaveoneout(fit))))
  expect_silent(msurv_with_test_device(forest(cumulative(fit))))
  expect_silent(msurv_with_test_device(forest(subgroup(fit, rep(c("a", "b"), 5)))))
  out <- msurv_with_test_device(funnel(fit, contours = c(0.9, 0.95, 0.99), studlab = TRUE))
  expect_identical(out$contours, c(0.99, 0.95, 0.9))
  tf <- msurv_with_test_device(funnel(trimfill(fit, side = "left")))
  expect_identical(tf$type, "funnel")
  expect_output(print(eggertest(fit, "rma")), "Egger")
  expect_output(print(trimfill(fit)), "sensitivity analysis")
  expect_output(print(subgroup(fit, rep(c("a", "b"), 5))), "subgroup differences")
})
