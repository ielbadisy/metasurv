mr_data <- function() {
  set.seed(3)
  k <- 12
  d <- data.frame(year = round(stats::runif(k, 1995, 2022)), grp = rep(c("A", "B", "C"), 4))
  vi <- stats::runif(k, 0.01, 0.08)
  yi <- -0.3 + 0.02 * (d$year - 2008) + stats::rnorm(k, 0, sqrt(vi + 0.04))
  list(d = d, yi = yi, vi = vi)
}

test_that("fixed-effect meta-regression is weighted least squares", {
  z <- mr_data()
  fit <- metasurv(yi = z$yi, vi = z$vi, measure = "Test", model = "fixed", hakn = FALSE)
  mr <- metareg(fit, ~ year, data = z$d)
  X <- cbind(1, z$d$year)
  W <- diag(1 / z$vi)
  vb <- solve(t(X) %*% W %*% X)
  expect_equal(unname(mr$b), drop(vb %*% t(X) %*% W %*% z$yi), tolerance = 1e-10)
  expect_equal(mr$coefficients$se, sqrt(diag(vb)), tolerance = 1e-10)
  expect_equal(mr$tau2, 0)
})

test_that("generalized DL tau2 follows its closed form", {
  z <- mr_data()
  fit <- suppressWarnings(metasurv(yi = z$yi, vi = z$vi, measure = "Test", methodtau = "DL"))
  mr <- metareg(fit, ~ year + grp, data = z$d)
  X <- stats::model.matrix(~ year + grp, z$d)
  W <- diag(1 / z$vi)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  qe <- drop(t(z$yi) %*% P %*% z$yi)
  expect_equal(mr$QE, qe, tolerance = 1e-8)
  # tau2 = (QE - df) / tr(P) magnifies QE rounding by QE / (QE - df), so plug in the fitted QE
  expect_equal(mr$tau2, max(0, (mr$QE - (12 - 4)) / sum(diag(P))), tolerance = 1e-8)
})

test_that("REML tau2 solves the restricted score equation", {
  z <- mr_data()
  fit <- suppressWarnings(metasurv(yi = z$yi, vi = z$vi, measure = "Test"))
  mr <- metareg(fit, ~ year, data = z$d)
  skip_if(mr$tau2 == 0)
  X <- cbind(1, z$d$year)
  W <- diag(1 / (z$vi + mr$tau2))
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  score <- drop(t(z$yi) %*% P %*% P %*% z$yi) - sum(diag(P))
  expect_lt(abs(score), 1e-8)
})

test_that("with one moderator the Knapp-Hartung F test is the squared t test", {
  z <- mr_data()
  fit <- suppressWarnings(metasurv(yi = z$yi, vi = z$vi, measure = "Test", hakn = TRUE,
    adhochakn = FALSE))
  mr <- metareg(fit, ~ year, data = z$d)
  expect_identical(mr$QM$distribution, "F")
  expect_equal(mr$QM$statistic, mr$coefficients$statistic[2]^2, tolerance = 1e-10)
  expect_equal(mr$QM$p, mr$coefficients$p[2], tolerance = 1e-10)
})

test_that("predictions and prediction intervals use the coefficient covariance and tau2", {
  z <- mr_data()
  fit <- suppressWarnings(metasurv(yi = z$yi, vi = z$vi, measure = "Test", hakn = FALSE))
  mr <- metareg(fit, ~ year, data = z$d)
  p <- predict(mr, newmods = 2010)
  x0 <- c(1, 2010)
  se <- sqrt(drop(t(x0) %*% mr$vb %*% x0))
  expect_equal(p$pred, sum(x0 * mr$b))
  expect_equal(p$se, se)
  expect_equal(p$pi_upper - p$pred, stats::qnorm(0.975) * sqrt(se^2 + mr$tau2))
  expect_equal(fitted(mr), stats::setNames(drop(mr$X %*% mr$b), fit$study))
})

test_that("metareg rejects unusable moderators", {
  z <- mr_data()
  fit <- suppressWarnings(metasurv(yi = z$yi, vi = z$vi, measure = "Test"))
  expect_error(metareg(fit, ~ year), "data")
  expect_error(metareg(fit, 1:3), "one value per study")
  expect_error(metareg(fit, cbind(a = z$d$year, b = 2 * z$d$year)), "full rank")
})

test_that("bubble plot returns the fitted line", {
  z <- mr_data()
  fit <- suppressWarnings(metahr(log_hr = z$yi, se = sqrt(z$vi)))
  mr <- metareg(fit, ~ year + grp, data = z$d)
  out <- msurv_with_test_device(bubble(mr, mod = "year", pi = TRUE, studlab = TRUE))
  expect_identical(out$type, "bubble")
  expect_equal(nrow(out$line), 100)
  expect_error(msurv_with_test_device(bubble(mr, mod = "nope")), "must be one of")
  expect_silent(msurv_with_test_device(plot(mr)))
})

test_that("the Knapp-Hartung F test with several moderators matches metafor", {
  skip_if_not_installed("metafor")
  set.seed(1)
  d <- data.frame(v = runif(15, .01, .2), a = rnorm(15), b = rnorm(15), c = rep(0:1, length.out = 15))
  d$y <- rnorm(15, .2 * d$a, sqrt(d$v + .05))
  f <- suppressWarnings(metasurv(d$y, sqrt(d$v), measure = "logHR"))
  for (ad in c(TRUE, FALSE)) {
    m <- metareg(f, ~ a + b + c, data = d, methodtau = "DL", hakn = TRUE, adhochakn = ad)
    r <- metafor::rma(y, v, mods = ~ a + b + c, data = d, method = "DL", test = if (ad) "adhoc" else "knha")
    expect_equal(c(m$QM$statistic, m$QM$p, m$coefficients$p), c(r$QM, r$QMp, r$pval),
      tolerance = 1e-8, ignore_attr = TRUE)
  }
})
