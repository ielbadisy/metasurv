# Audit ipdcontrast(): Cox HR, RMST (vs survRM2::rmst2), S(t) (vs survfit), edge cases.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressMessages({library(survival); library(survRM2)})
ok <- function(lab, x) cat(sprintf("%-60s %s\n", lab, if (isTRUE(x)) "OK" else paste("FAIL", format(x))))
tol <- function(a, b, e = 1e-8) isTRUE(all.equal(unname(a), unname(b), tolerance = e))
msg <- function(expr) tryCatch({expr; "none"}, warning = function(w) conditionMessage(w), error = function(e) paste("ERR:", conditionMessage(e)))
sim <- function(n, seed, ties = FALSE) {
  set.seed(seed); g <- rep(0:1, each = n)
  tt <- rexp(2 * n, ifelse(g == 1, .05, .08)); cc <- runif(2 * n, 5, 30)
  if (ties) {tt <- ceiling(tt); cc <- ceiling(cc)}
  data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc), arm = g, study = paste0("S", seed))
}
for (ties in c(FALSE, TRUE)) for (s in 1:3) {
  d <- sim(150, s, ties)
  tau <- min(tapply(d$time, d$arm, max)) * .9
  ip <- ipdcontrast(d, "rmstdiff", experimental = 1, tau = tau)
  rm <- rmst2(d$time, d$status, d$arm, tau = tau)
  ok(sprintf("RMST est/se vs survRM2 (ties=%s, seed %d)", ties, s),
    tol(c(ip$experimental_estimate, ip$comparator_estimate, ip$experimental_se, ip$comparator_se, ip$estimate),
      c(rm$RMST.arm1$rmst[1:2], rm$RMST.arm0$rmst[1:2], rm$unadjusted.result[1, 1])[c(1, 3, 2, 4, 5)]))
  h <- ipdcontrast(d, "hr", experimental = 1)
  cx <- coxph(Surv(time, status) ~ arm, d, ties = "efron")
  ok(sprintf("Cox logHR/Wald SE (ties=%s, seed %d)", ties, s), tol(c(h$estimate, h$se), c(coef(cx), sqrt(vcov(cx)))))
  sf <- summary(survfit(Surv(time, status) ~ arm, d), times = 10)
  sd <- ipdcontrast(d, "survdiff", experimental = 1, t = 10)
  ok(sprintf("S(10) and Greenwood SE vs survfit (ties=%s, seed %d)", ties, s),
    tol(c(sd$experimental_estimate, sd$comparator_estimate, sd$experimental_se, sd$comparator_se),
      c(sf$surv[2:1], sf$std.err[2:1])))
}
# tau at exactly the last time; tau at an event time
d <- sim(100, 9); tau <- min(tapply(d$time, d$arm, max))
ip <- ipdcontrast(d, "rmstdiff", experimental = 1, tau = tau); rm <- rmst2(d$time, d$status, d$arm, tau = tau)
ok("RMST at tau = commontau vs survRM2", tol(ip$estimate, rm$unadjusted.result[1, 1]))
ok("commontau == min arm max", tol(commontau(d), tau))
te <- sort(d$time[d$status == 1 & d$arm == 1])[20]
ip <- ipdcontrast(d, "rmstdiff", experimental = 1, tau = te); rm <- rmst2(d$time, d$status, d$arm, tau = te)
ok("RMST with tau on an event time vs survRM2", tol(c(ip$estimate, ip$se),
  c(rm$unadjusted.result[1, 1], (rm$unadjusted.result[1, 3] - rm$unadjusted.result[1, 2]) / (2 * qnorm(.975)))))
# Missing tau, beyond-follow-up tau, unequal tau per study
d2 <- rbind(sim(100, 1), sim(100, 2))
cat("  missing tau ->", msg(ipdcontrast(d2, "rmstdiff", experimental = 1)), "\n")
cat("  tau beyond follow-up ->", msg(ipdcontrast(d2, "rmstdiff", experimental = 1, tau = 100)), "\n")
ip <- ipdcontrast(d2, "rmstdiff", experimental = 1, tau = c(S2 = 10, S1 = 15))
ok("named tau matched to studies", tol(ip$tau, c(15, 10)))
cat("  unequal tau into metarmstdiff ->", msg(metarmstdiff(estimate = ip$estimate, se = ip$se, tau = ip$tau)), "\n")
# Zero events in one arm
d3 <- sim(60, 4); d3$status[d3$arm == 1] <- 0
cat("  HR zero events in arm (keep) ->", msg(ipdcontrast(d3, "hr", experimental = 1)), "\n")
h <- suppressWarnings(ipdcontrast(d3, "hr", experimental = 1, nonconverged = "logrank"))
lr <- survdiff(Surv(time, status) ~ arm, d3)
ok("logrank fallback = (O-E)/V", tol(h$estimate, (lr$obs[2] - lr$exp[2]) / lr$var[2, 2]))
ip <- ipdcontrast(d3, "rmstdiff", experimental = 1, tau = 5)
ok("RMST zero-event arm = tau, se 0", tol(c(ip$experimental_estimate, ip$experimental_se), c(5, 0)))
# survival::Surv 1/2 status coding (lung-style: 1 = censored, 2 = dead)
d4 <- sim(150, 5); d4$status <- d4$status + 1L
h <- ipdcontrast(d4, "hr", experimental = 1)
sd <- ipdcontrast(d4, "survdiff", experimental = 1, t = 10)
sf <- summary(survfit(Surv(time, status) ~ arm, d4), times = 10)
cat(sprintf("  1/2 coding: HR %.4f (Surv treats 2 as event); S(10) pkg %.4f/%.4f vs survfit %.4f/%.4f\n",
  h$hr, sd$experimental_estimate, sd$comparator_estimate, sf$surv[2], sf$surv[1]))
ok("1/2 status coding consistent across measures", tol(c(sd$experimental_estimate, sd$comparator_estimate), sf$surv[2:1]))
# logical status
d5 <- sim(150, 6); d5$status <- d5$status == 1
ok("logical status works for survdiff", !grepl("ERR", msg(ipdcontrast(d5, "survdiff", experimental = 1, t = 10))))
# arm as factor with experimental given as level
d6 <- sim(150, 7); d6$arm <- factor(ifelse(d6$arm == 1, "trt", "ctl"))
ok("factor arm", tol(ipdcontrast(d6, "hr", experimental = "trt")$estimate,
  coef(coxph(Surv(time, status) ~ I(arm == "trt"), d6))))
# NA in time
d7 <- sim(150, 8); d7$time[3] <- NA
cat("  NA time survdiff ->", msg(print(ipdcontrast(d7, "survdiff", experimental = 1, t = 10)[, 2:3])), "\n")
# t beyond last time in one arm with S already 0 there
d8 <- data.frame(time = c(1, 2, 3, 1, 5, 9), status = c(1, 1, 1, 0, 1, 0), arm = c(1, 1, 1, 0, 0, 0), study = "x")
cat("  t beyond arm with S=0 ->", msg(ipdcontrast(d8, "survdiff", experimental = 1, t = 4)), "\n")
