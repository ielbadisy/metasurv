sim_arm <- function(n, scale, seed) {
  set.seed(seed)
  tt <- stats::rweibull(n, 1.2, scale)
  cc <- stats::runif(n, 6, 36)
  data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc))
}

km_points <- function(x) {
  f <- survival::survfit(survival::Surv(time, status) ~ 1, x)
  data.frame(time = c(0, rep(f$time, each = 2)),
    surv = c(1, as.vector(rbind(c(1, f$surv[-length(f$surv)]), f$surv))))
}

rmst_by_hand <- function(x, tau) {
  # Area under the KM step function up to tau, and the KM (survRM2) variance
  # sum_j A_j^2 d_j / (n_j (n_j - d_j)), A_j = area from t_j to tau.
  f <- survival::survfit(survival::Surv(time, status) ~ 1, x)
  keep <- f$time <= tau
  tt <- c(0, f$time[keep], tau)
  ss <- c(1, f$surv[keep])
  area <- sum(diff(tt) * ss)
  ev <- keep & f$n.event > 0
  a_j <- vapply(f$time[ev], function(t0) {
    sum(diff(pmax(tt, t0)) * ss)
  }, numeric(1))
  d <- f$n.event[ev]; n <- f$n.risk[ev]
  list(rmst = area, var = sum(a_j^2 * d / (n * (n - d))))
}

test_that("RMST and its SE match a hand computation", {
  a <- sim_arm(150, 14, 1)
  b <- sim_arm(150, 10, 2)
  d <- rbind(cbind(a, arm = "trt"), cbind(b, arm = "ctl"))
  d$study <- "S"
  own <- ipdcontrast(d, "rmstdiff", experimental = "trt", tau = 18)
  ha <- rmst_by_hand(a, 18)
  hb <- rmst_by_hand(b, 18)
  expect_equal(own$estimate, ha$rmst - hb$rmst, tolerance = 1e-10)
  expect_equal(own$se, sqrt(ha$var + hb$var), tolerance = 1e-8)
})

test_that("survival at t and Greenwood SE match survfit", {
  a <- sim_arm(120, 12, 3)
  d <- rbind(cbind(a, arm = "trt"), cbind(sim_arm(120, 9, 4), arm = "ctl"))
  d$study <- "S"
  own <- ipdcontrast(d, "survdiff", experimental = "trt", t = 10)
  sf <- summary(survival::survfit(survival::Surv(time, status) ~ 1, a),
    times = 10)
  expect_equal(own$experimental_estimate, sf$surv, tolerance = 1e-10)
  expect_equal(own$experimental_se, sf$std.err, tolerance = 1e-8)
})

test_that("reconstruction recovers n, events and RMST from an exact curve", {
  a <- sim_arm(200, 14, 5)
  pts <- km_points(a)
  trisk <- seq(0, 30, by = 6)
  trisk <- trisk[trisk <= max(pts$time)]
  nrisk <- vapply(trisk, function(z) sum(a$time >= z), numeric(1))
  r <- reconstructkm(pts$time, pts$surv, trisk, nrisk, sum(a$status))
  expect_s3_class(r, "kmipd")
  expect_equal(nrow(r), 200)
  expect_lte(abs(sum(r$status) - sum(a$status)), 0.03 * sum(a$status))
  expect_equal(msurv_km_rmst(r$time, r$status, 20)$est,
    msurv_km_rmst(a$time, a$status, 20)$est, tolerance = 0.02)
})

test_that("reconstruction tolerates noisy, unsorted digitised points", {
  a <- sim_arm(100, 12, 6)
  pts <- km_points(a)
  set.seed(7)
  pts$surv <- pts$surv + stats::rnorm(nrow(pts), 0, 0.005)
  pts$time <- pts$time + stats::rnorm(nrow(pts), 0, 0.02)
  pts <- pts[sample(nrow(pts)), ]
  # the risk table is deliberately not the one of the simulated arm, so the drops cannot reach it
  w <- character()
  r <- withCallingHandlers(reconstructkm(pts$time, pts$surv, c(0, 6, 12), c(100, 70, 45)),
    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  expect_true(all(c(any(grepl("published 70", w)), any(grepl("published 45", w)))))
  expect_equal(nrow(r), 100)
  expect_true(all(r$time >= 0))
})

test_that("input errors are caught", {
  expect_error(reconstructkm(c(0, 1), c(1, 0.9), c(1, 2), c(10, 5)),
    "first risk-table time")
  expect_error(reconstructkm(c(0, 1), 1, 0, 10), "same length")
  d <- data.frame(study = "S", arm = "trt", time = 1:5, status = 1)
  expect_error(ipdcontrast(d, "hr", experimental = "trt"), "both arms")
  d2 <- data.frame(study = "S", arm = rep(c("a", "b"), each = 5),
    time = c(1:5, 1:5 * 2), status = 1)
  expect_equal(commontau(d2), 5)
  expect_error(ipdcontrast(d2, "rmstdiff", experimental = "a", tau = 8),
    "commontau")
})

test_that("ipdcontrast output pools with metarmstdiff", {
  d <- do.call(rbind, lapply(1:4, function(j) {
    x <- rbind(cbind(sim_arm(80, 14, 10 + j), arm = "trt"),
      cbind(sim_arm(80, 10, 20 + j), arm = "ctl"))
    x$study <- paste0("S", j)
    x
  }))
  e <- ipdcontrast(d, "rmstdiff", experimental = "trt", tau = commontau(d))
  fit <- suppressWarnings(metarmstdiff(estimate = e$estimate, se = e$se,
    study = e$study, tau = e$tau))
  expect_s3_class(fit, "metasurv")
})
