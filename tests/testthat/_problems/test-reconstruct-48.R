# Extracted from test-reconstruct.R:48

# prequel ----------------------------------------------------------------------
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

# test -------------------------------------------------------------------------
a <- sim_arm(200, 14, 5)
pts <- km_points(a)
trisk <- seq(0, 30, by = 6)
trisk <- trisk[trisk <= max(pts$time)]
nrisk <- vapply(trisk, function(z) sum(a$time >= z), numeric(1))
r <- reconstructkm(pts$time, pts$surv, trisk, nrisk, sum(a$status))
expect_s3_class(r, "kmipd")
expect_equal(nrow(r), 200)
expect_lte(abs(sum(r$status) - sum(a$status)), 3)
