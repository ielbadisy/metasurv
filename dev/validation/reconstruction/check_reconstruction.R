# Validation of reconstructkm() and ipdcontrast() against true IPD,
# survival, survRM2 and reconstructKM (IPDfromKM 0.1.10 fails with dplyr 1.2).
devtools::load_all(quiet = TRUE)
library(survival)
set.seed(2026)

# 1. Estimators against established packages ------------------------------
n <- 300
d <- data.frame(study = "S", arm = rep(c("trt", "ctl"), each = n / 2),
  time = c(rweibull(n / 2, 1.2, 14), rweibull(n / 2, 1.2, 10)))
cens <- runif(n, 4, 30)
d$status <- as.integer(d$time <= cens); d$time <- pmin(d$time, cens)
tau <- 18
own <- ipdcontrast(d, "rmstdiff", experimental = "trt", tau = tau)
ref <- survRM2::rmst2(d$time, d$status, as.integer(d$arm == "trt"), tau = tau)
cat("RMST est own/ref:", own$estimate, ref$unadjusted.result[1, 1], "\n")
cat("RMST se  own/ref:", own$se,
  (ref$unadjusted.result[1, 3] - ref$unadjusted.result[1, 2]) / (2 * qnorm(.975)), "\n")
own_s <- ipdcontrast(d, "survdiff", experimental = "trt", t = 12)
sf <- summary(survfit(Surv(time, status) ~ arm, d), times = 12)
cat("S(12) own:", own_s$experimental_estimate, own_s$comparator_estimate,
  own_s$experimental_se, own_s$comparator_se, "\n")
cat("S(12) ref:", rev(sf$surv), rev(sf$std.err), "\n")

# 2. Reconstruction against truth and reconstructKM -----------------------------
one_arm <- function(n, shape, scale, noise = 0.003) {
  tt <- rweibull(n, shape, scale); cc <- runif(n, 6, 36)
  x <- data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc))
  f <- survfit(Surv(time, status) ~ 1, x)
  # digitise the step curve: both corners of each step, plus noise
  tk <- f$time; sk <- f$surv
  dig <- data.frame(time = c(0, rep(tk, each = 2)),
    surv = c(1, as.vector(rbind(c(1, sk[-length(sk)]), sk))))
  dig$time <- dig$time + rnorm(nrow(dig), 0, 0.02)
  dig$surv <- dig$surv + rnorm(nrow(dig), 0, noise)
  dig$time[1] <- 0; dig$surv[1] <- 1
  trisk <- seq(0, 30, by = 6); trisk <- trisk[trisk <= max(dig$time)]
  nr <- vapply(trisk, function(z) sum(x$time >= z), numeric(1))
  list(true = x, dig = dig, trisk = trisk, nrisk = nr, ev = sum(x$status))
}
res <- replicate(50, {
  a <- one_arm(150, 1.2, 14); b <- one_arm(150, 1.2, 10)
  ra <- reconstructkm(a$dig$time, a$dig$surv, a$trisk, a$nrisk, a$ev)
  rb <- reconstructkm(b$dig$time, b$dig$surv, b$trisk, b$nrisk, b$ev)
  tr <- rbind(cbind(a$true, arm = "trt"), cbind(b$true, arm = "ctl")); tr$study <- "S"
  rc <- rbind(cbind(as.data.frame(ra), arm = "trt"), cbind(as.data.frame(rb), arm = "ctl")); rc$study <- "S"
  ip <- tryCatch({
  rk <- function(z) {
    cl <- msurv_clean_km(z$dig$time, z$dig$surv, z$trisk)  # same cleaning for both
    z$dig <- data.frame(time = cl$time, surv = cl$surv)
    # reconstructKM needs the last click at the end of a vertical drop
    while (nrow(z$dig) > 2 && z$dig$surv[nrow(z$dig)] >= z$dig$surv[nrow(z$dig) - 1])
      z$dig <- z$dig[-nrow(z$dig), ]
    f <- reconstructKM::format_raw_tabs(
      raw_NAR = data.frame(time = z$trisk, NAR = z$nrisk),
      raw_surv = data.frame(time = z$dig$time, survival = z$dig$surv))
    r <- reconstructKM::KM_reconstruct(f$aug_NAR, f$aug_surv)
    data.frame(time = r$IPD_time, status = r$IPD_event)
  }
  ia <- rk(a); ib <- rk(b)
  ip <- rbind(cbind(ia, arm = "trt"), cbind(ib, arm = "ctl")); ip$study <- "S"
  ip
  }, error = function(e) NULL)
  tau <- 24
  f <- function(z) c(log(ipdcontrast(z, "hr", experimental = "trt")$estimate),
    ipdcontrast(z, "rmstdiff", experimental = "trt", tau = tau)$estimate,
    nrow(z), sum(z$status))
  c(true = f(tr), own = f(rc), ipdfromkm = if (is.null(ip)) rep(NA, 4) else f(ip))
})
m <- matrix(rowMeans(res, na.rm = TRUE), nrow = 4,
  dimnames = list(c("logHR", "RMSTdiff", "n", "events"), c("true", "own", "reconstructKM")))
print(round(m, 3))
err <- function(i, j) sqrt(mean((res[j, ] - res[i, ])^2, na.rm = TRUE))
cat("RMSE vs true  logHR own/reconstructKM:", err(1, 5), err(1, 9),
  " RMST own/reconstructKM:", err(2, 6), err(2, 10), "\n")
cat("reconstructKM failures:", sum(is.na(res[9, ])), "of", ncol(res), "\n")

# 3. Real published curve (KEYNOTE pembrolizumab clicks shipped with
# reconstructKM): own vs reconstructKM on the same input.
data(pembro_clicks, pembro_NAR, package = "reconstructKM")
own <- reconstructkm(pembro_clicks$time, pembro_clicks$survival,
  pembro_NAR$time, pembro_NAR$NAR)
f <- reconstructKM::format_raw_tabs(pembro_NAR, pembro_clicks)
rk <- reconstructKM::KM_reconstruct(f$aug_NAR, f$aug_surv)
ref <- data.frame(time = rk$IPD_time, status = rk$IPD_event)
for (z in list(own = own, reconstructKM = ref)) {
  cat(nrow(z), "patients,", sum(z$status), "events, RMST(15) =",
    round(msurv_km_rmst(z$time, z$status, 15)$est, 3), "\n")
}
