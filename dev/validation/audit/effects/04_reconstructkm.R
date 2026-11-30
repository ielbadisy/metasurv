# Audit reconstructkm() vs Guyot 2012 (IPDfromKM::getIPD) on digitised-like simulated KM curves.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressMessages({library(survival); library(IPDfromKM)})
TRISK <- seq(0, 24, 4)
sim_arm <- function(n, rate, seed) {
  set.seed(seed); tt <- rexp(n, rate); cc <- runif(n, 6, 30)
  data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc))
}
# Digitised-like: KM step corners (time, S) at each event time, plus optional noise and thinning
digitise <- function(d, noise = 0, thin = 1, seed = 1) {
  f <- survfit(Surv(time, status) ~ 1, d); s <- f$surv; t <- f$time
  pts <- data.frame(time = c(0, rep(t, each = 2)), surv = c(1, c(rbind(c(1, head(s, -1)), s))))
  set.seed(seed); pts <- pts[sort(sample(nrow(pts), ceiling(nrow(pts) * thin))), ]
  pts$time <- pmax(pts$time + rnorm(nrow(pts), 0, noise * 0.05), 0)
  pts$surv <- pmin(pmax(pts$surv + rnorm(nrow(pts), 0, noise * 0.003), 0), 1)
  pts
}
nrisk_at <- function(d, tr) vapply(tr, function(x) sum(d$time >= x), numeric(1))
guyot <- function(pts, tr, nr, tot = NULL) {
  pr <- suppressWarnings(preprocess(dat = pts, trisk = tr, nrisk = nr, maxy = 1))
  getIPD(pr, armID = 1, tot.events = tot)$IPD
}
cox_hr <- function(a, b) exp(coef(coxph(Surv(time, status) ~ g, rbind(cbind(a[, 1:2], g = 0), cbind(b[, 1:2], g = 1)))))
res <- NULL
for (sc in 1:6) {
  noise <- c(0, 0, 1, 1, 2, 2)[sc]; thin <- c(1, .6, 1, .6, 1, .5)[sc]
  a <- sim_arm(200, .08, 10 + sc); b <- sim_arm(200, .05, 20 + sc)
  tr <- TRISK[TRISK <= min(max(a$time), max(b$time))]
  ra <- nrisk_at(a, tr); rb <- nrisk_at(b, tr)
  pa <- digitise(a, noise, thin, sc); pb <- digitise(b, noise, thin, sc + 100)
  for (mode in c("risk", "norisk", "norisk+tot")) {
    trr <- if (mode == "risk") tr else 0; nra <- if (mode == "risk") ra else 200; nrb <- if (mode == "risk") rb else 200
    tota <- if (mode == "norisk+tot") sum(a$status) else NULL; totb <- if (mode == "norisk+tot") sum(b$status) else NULL
    ma <- suppressWarnings(reconstructkm(pa$time, pa$surv, trr, nra, tota)); mb <- suppressWarnings(reconstructkm(pb$time, pb$surv, trr, nrb, totb))
    ga <- guyot(pa, trr, nra, tota); gb <- guyot(pb, trr, nrb, totb)
    names(ga)[1:2] <- names(gb)[1:2] <- c("time", "status")
    res <- rbind(res, data.frame(sc, noise, thin, mode,
      n_pkg = nrow(ma), n_guy = nrow(ga),
      ev_true = sum(a$status), ev_pkg = sum(ma$status), ev_guy = sum(ga$status),
      nrisk_err_pkg = if (mode == "risk") max(abs(nrisk_at(ma, tr) - ra)) else NA,
      nrisk_err_guy = if (mode == "risk") max(abs(nrisk_at(ga, tr) - ra)) else NA,
      HR_true = cox_hr(a, b), HR_pkg = cox_hr(ma, mb), HR_guy = cox_hr(ga, gb)))
  }
}
print(format(res, digits = 4), row.names = FALSE)
# Exact KM input: reconstructed KM must equal original KM at event times
a <- sim_arm(150, .08, 99); tr <- TRISK[TRISK <= max(a$time)]
m <- reconstructkm(digitise(a)$time, digitise(a)$surv, tr, nrisk_at(a, tr))
f0 <- survfit(Surv(time, status) ~ 1, a); f1 <- survfit(Surv(time, status) ~ 1, m)
tt <- seq(0, max(tr), .5)
cat(sprintf("Exact input: max |S_rec - S_true| on grid = %.4f; events %d vs %d; N %d vs %d\n",
  max(abs(summary(f0, tt, extend = TRUE)$surv - summary(f1, tt, extend = TRUE)$surv)),
  sum(m$status), sum(a$status), nrow(m), nrow(a)))
# Edge: risk table past last digitised point; nrisk drop larger than possible
cat("trisk beyond curve:", tryCatch({reconstructkm(c(0, 5, 10), c(1, .8, .6), c(0, 10, 20), c(100, 50, 20)); "no warn"},
  warning = function(w) conditionMessage(w)), "\n")
