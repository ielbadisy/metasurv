# reference: RISCA 1.0.7, survival.summary(study, time, n.risk, surv.rate, "Greenwood"), which uses z = 1.96
N <- rbind(c(60, 45, 30), c(100, 70, 52), c(40, 35, 20), c(150, 120, 80))
S <- rbind(c(.75, .52, .40), c(.72, .55, .33), c(.90, .60, .50), c(.82, .61, .45))
RISCA <- list(
  random = c(0.7988689964, 0.5808071471, 0.4207683040, 0.7274020339, 0.5266257964, 0.3494566708,
    0.8773575597, 0.6405628900, 0.5066320963),
  fixed = c(0.7901639352, 0.5764822865, 0.4119519144, 0.7487500772, 0.5267677164, 0.3623329688,
    0.8338684208, 0.6308887511, 0.4683658248))
set.seed(1)
D <- data.frame(study = rep(c("A", "B", "C", "D"), each = 200), arm = rep(0:1, 400),
                time = rexp(800, rep(c(.10, .07), 400)), status = rbinom(800, 1, .8))

test_that("the pooled curve and limits match RISCA", {
  q <- S / cbind(1, S[, -3])
  y <- asin(sqrt((N * q + .25) / (N + .5)))
  for (m in names(RISCA)) {
    expect_equal(unlist(msurv_dlcurve(y, 1 / (4 * (N + .5)), m, 2 * pnorm(1.96) - 1), use.names = FALSE),
      RISCA[[m]], tolerance = 1e-9)
  }
})

test_that("with one interval the model is the univariate DerSimonian-Laird fit", {
  skip_if_not_installed("metafor")
  n <- c(60, 100, 40, 150, 80); q <- c(.55, .72, .9, .6, .8)
  y <- cbind(asin(sqrt((n * q + .25) / (n + .5)))); v <- cbind(1 / (4 * (n + .5)))
  m <- metafor::rma(y[, 1], v[, 1], method = "DL"); p <- msurv_dlcurve(y, v)
  expect_gt(m$tau2, 0); expect_equal(p$surv, sin(coef(m)[[1]])^2)
  expect_equal(log(p$upper / p$surv) / qnorm(.975), 2 * m$se / tan(coef(m)[[1]]))
})

test_that("the pooled curve follows Jackson, White and Thompson (2010), Eqs 5 and 7-13", {
  set.seed(2010); neg <- 0
  for (r in 1:20) {
    K <- 6; p <- 3; s <- matrix(sqrt(1 / (4 * (sample(20:200, K * p, TRUE) + .5))), K)
    y <- matrix(rnorm(K * p, 1.1, s), K) + rnorm(K, 0, .1); D <- matrix(0, p, p)
    for (i in 1:p) for (j in 1:p) {
      ss <- s[, i] * s[, j]; rho <- rep(i == j, K); m <- function(x) sum(x / ss) / sum(1 / ss)
      q <- sum((y[, i] - m(y[, i])) * (y[, j] - m(y[, j])) / ss)
      D[i, j] <- (q - (sum(rho) - m(rho))) / (sum(1 / ss) - sum(1 / ss^2) / sum(1 / ss))
    }
    e <- eigen(D); neg <- neg + any(e$values < 0)
    P <- Reduce(`+`, lapply(1:p, function(i) max(0, e$values[i]) * tcrossprod(e$vectors[, i])))
    W <- lapply(1:K, function(k) solve(diag(s[k, ]^2) + P))
    b <- solve(Reduce(`+`, W), Reduce(`+`, lapply(1:K, function(k) W[[k]] %*% y[k, ])))
    expect_equal(msurv_dlcurve(y, s^2)$surv, cumprod(sin(drop(b))^2), tolerance = 1e-10)
  }
  expect_gt(neg, 0)
})

test_that("interval quantities match a hand calculation", {
  # at risk at 0, 3, 6: 8, 5, 2; censored strictly inside: t = 2 and t = 5; t = 6 is an interval end
  r <- msurv_intervals(c(1, 2, 3, 4, 5, 6, 7, 8), c(1, 0, 1, 1, 0, 0, 1, 1), c(3, 6, 7))
  s <- c(7 / 8 * 5 / 6, 7 / 8 * 5 / 6 * 4 / 5, 7 / 8 * 5 / 6 * 4 / 5 / 2); n <- c(7.5, 4.5, 2)
  expect_equal(r$S, s); expect_equal(r$v, 1 / (4 * (n + .5)))
  expect_equal(r$y, asin(sqrt((n * s / c(1, s[-3]) + .25) / (n + .5))))
})

test_that("survcurve pools each arm on its own", {
  x <- survcurve(D, experimental = 1, times = c(2, 4, 8))
  expect_equal(nrow(x), 8); expect_equal(x$surv[x$time == 0], c(1, 1))
  expect_true(all(x$lower <= x$surv & x$surv <= x$upper & x$upper <= 1))
  expect_true(all(tapply(x$surv, x$arm, function(s) all(diff(s) <= 0))))
  expect_equal(x$nrisk[x$arm == "experimental"],
    vapply(c(0, 2, 4, 8), function(t) sum(D$time[D$arm == 1] >= t), 0))
  # at-risk example of Combescure et al. (2014), section 4.1: 292.9
  n0 <- 295; n1 <- 272; q <- .917 / .980; n <- (n0 + n1) / (1 + q)
  expect_equal(round(n, 1), 292.9); expect_equal(n0 - (n0 - n1 - n * (1 - q)) / 2, n)
  # changing one arm leaves the other unchanged
  D2 <- D; i <- D2$arm == 1; D2$time[i] <- 1.5 * D2$time[i]
  expect_equal(survcurve(D2, 1, c(2, 4, 8))$surv[1:4], x$surv[1:4])
  # status coded 1/2, as in survival::Surv()
  expect_equal(survcurve(transform(D, status = status + 1), 1, c(2, 4, 8)), x)
  tr <- attr(x, "trials")
  km <- survival::survfit(survival::Surv(time, status) ~ 1, D[D$study == "B" & D$arm == 0, ])
  expect_equal(tr$surv[tr$study == "B" & tr$arm == "comparator"], summary(km, times = c(0, 2, 4, 8))$surv)
})

test_that("a third arm or a missing arm stops instead of joining the comparator", {
  D3 <- rbind(D, transform(D[D$study == "A" & D$arm == 0, ], arm = 2)); DNA <- D; DNA$arm[1] <- NA
  calls <- list(function(d) survcurve(d, 1, 2), function(d) ipdcontrast(d, "hr", 1),
    function(d) ipdcontrast(d, "rmstdiff", 1, tau = 2), function(d) ipdcontrast(d, "survdiff", 1, t = 2),
    function(d) metacurve(d, "survdiff", 1, horizons = 2))
  for (f in calls) {
    expect_error(f(D3), "two arms.*A"); expect_error(f(DNA), "must not be missing")
    expect_no_error(suppressWarnings(f(D3[D3$arm != 2, ])))
  }
})

test_that("survcurve stops on unusable input, prints and plots", {
  expect_error(survcurve(D, 1, c(2, 1000)), "commontau")
  expect_error(survcurve(D, 1, c(4, 2)), "increasing")
  expect_error(survcurve(D[!(D$study == "A" & D$arm == 1), ], 1, 2), "Both arms.*A")
  expect_error(survcurve(D[D$study == "A", ], 1, 2), "two trials")
  x <- survcurve(D, 1, c(2, 4), time_unit = "months")
  expect_output(print(x), "not a treatment effect"); expect_output(print(x), "fewer than 10 trials")
  pdf(NULL); on.exit(dev.off()); expect_identical(plot(x), x)
  expect_identical(plot(x, trials = FALSE, risktable = FALSE), x)
})
