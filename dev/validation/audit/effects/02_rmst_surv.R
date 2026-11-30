# Audit esrmstdiff/esrmstratio/essurvdiff/essurvratio and the meta* wrappers' metadata enforcement.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
library(survival)
ok <- function(lab, x) cat(sprintf("%-60s %s\n", lab, if (isTRUE(x)) "OK" else paste("FAIL", format(x))))
tol <- function(a, b, e = 1e-10) isTRUE(all.equal(a, b, tolerance = e))
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
msg <- function(expr) tryCatch({expr; "none"}, warning = function(w) conditionMessage(w), error = function(e) paste("ERR:", conditionMessage(e)))

# RMST difference
r <- esrmstdiff(estimate = 1.2, lower = 0.2, upper = 2.2, tau = 24)
ok("rmstdiff CI: se", tol(r$sei, 2 / (2 * qnorm(.975))))
r <- esrmstdiff(experimental_estimate = 15, comparator_estimate = 13, experimental_se = .6, comparator_se = .5, tau = 24)
ok("rmstdiff arm: est, se", tol(c(r$yi, r$sei), c(2, sqrt(.36 + .25))))
ok("rmstdiff tau carried", r$tau == 24)
r <- esrmstdiff(experimental_estimate = 15, comparator_estimate = 13, experimental_se = .6, comparator_se = .5, covariance = .1)
ok("rmstdiff arm cov", tol(r$sei, sqrt(.36 + .25 - .2)))
cat("  arm RMST > tau accepted? ", msg(esrmstdiff(experimental_estimate = 30, comparator_estimate = 13,
  experimental_se = .6, comparator_se = .5, tau = 24)), "\n")
# RMST ratio
r <- esrmstratio(experimental_estimate = 15, comparator_estimate = 13, experimental_se = .6, comparator_se = .5)
ok("rmstratio arm: log ratio", tol(r$yi, log(15 / 13)))
ok("rmstratio arm: delta se", tol(r$sei, sqrt((.6 / 15)^2 + (.5 / 13)^2)))
r <- esrmstratio(ratio = 1.15, lower = 1.02, upper = 1.30)
ok("rmstratio CI: log-scale se", tol(r$sei, log(1.30 / 1.02) / (2 * qnorm(.975))))
cat("  rmstratio(ratio, se) [se of log ratio] ->", msg(esrmstratio(ratio = 1.15, se = .06)), "\n")
r <- esrmstratio(log_ratio = log(1.15), se = .06, direction = "comparator_vs_experimental")
ok("rmstratio reverse", tol(r$yi, -log(1.15)))
ok("arm + reversed direction errors", err(esrmstdiff(experimental_estimate = 15, comparator_estimate = 13,
  experimental_se = .6, comparator_se = .5, direction = "comparator_vs_experimental")))

# Survival difference / ratio
r <- essurvdiff(experimental_estimate = .6, comparator_estimate = .5, experimental_se = .04, comparator_se = .05, time = 12)
ok("survdiff arm", tol(c(r$yi, r$sei), c(.1, sqrt(.04^2 + .05^2))))
ok("survdiff time carried", r$time == 12)
r <- essurvratio(experimental_estimate = .6, comparator_estimate = .5, experimental_se = .04, comparator_se = .05, time = 12)
ok("survratio arm delta", tol(c(r$yi, r$sei), c(log(1.2), sqrt((.04 / .6)^2 + (.05 / .5)^2))))
ok("survdiff missing time errors", err(essurvdiff(estimate = .1, se = .05)))
ok("survdiff S=1 both arms se 0 errors", err(essurvdiff(experimental_estimate = 1, comparator_estimate = 1,
  experimental_se = 0, comparator_se = 0, time = 1)))
r <- essurvdiff(experimental_estimate = 1, comparator_estimate = .8, experimental_se = 0, comparator_se = .04, time = 1)
ok("survdiff S=1 one arm OK", tol(r$sei, .04))
ok("survratio S=0 errors", err(essurvratio(experimental_estimate = 0, comparator_estimate = .8,
  experimental_se = 0, comparator_se = .04, time = 1)))
ok("survdiff arm >1 errors", err(essurvdiff(experimental_estimate = 1.1, comparator_estimate = .8,
  experimental_se = 0.1, comparator_se = .04, time = 1)))
ok("survdiff CI wrong order errors", err(essurvdiff(estimate = .1, lower = .2, upper = 0, time = 12)))
ok("survdiff estimate > 1 errors", err(essurvdiff(estimate = 1.2, se = .1, time = 12)))
r <- essurvdiff(estimate = .1, lower = -.02, upper = .22, time = 12, level = .9)
ok("survdiff 90% CI se", tol(r$sei, .24 / (2 * qnorm(.95))))

# Compare arm route to survfit summary(): plain/log/log-log CIs back-transformed
set.seed(3); n <- 200; g <- rep(0:1, each = n)
tt <- rexp(2 * n, ifelse(g == 1, .05, .08)); cc <- runif(2 * n, 0, 30)
time <- pmin(tt, cc); st <- as.integer(tt <= cc)
sf <- summary(survfit(Surv(time, st) ~ g), times = 12)
r <- essurvdiff(experimental_estimate = sf$surv[2], comparator_estimate = sf$surv[1],
  experimental_se = sf$std.err[2], comparator_se = sf$std.err[1], time = 12)
cat(sprintf("  survfit S(12): %.4f %.4f se %.4f %.4f; contrast %.4f se %.4f\n",
  sf$surv[2], sf$surv[1], sf$std.err[2], sf$std.err[1], r$yi, r$sei))
ip <- ipdcontrast(data.frame(time, status = st, arm = g, study = "A"), "survdiff", experimental = 1, t = 12)
ok("ipdcontrast survdiff == survfit S(t), se", tol(c(ip$experimental_estimate, ip$comparator_estimate,
  ip$experimental_se, ip$comparator_se), c(sf$surv[2:1], sf$std.err[2:1]), 1e-8))
# Users with only arm CIs (default survfit = log): naive SE from (U-L)/2z vs true
sfl <- summary(survfit(Surv(time, st) ~ g, conf.type = "log-log"), times = 12)
cat(sprintf("  log-log CI naive SE %.4f vs Greenwood %.4f (no arm-CI input route in package)\n",
  (sfl$upper[2] - sfl$lower[2]) / (2 * qnorm(.975)), sfl$std.err[2]))

# Wrapper metadata enforcement
ok("metarmstdiff unequal tau errors", err(metarmstdiff(estimate = c(1, 2, 1.5), se = c(.5, .5, .5), tau = c(12, 24, 12))))
cat("  metarmstdiff missing tau all ->", msg(metarmstdiff(estimate = c(1, 2, 1.5), se = c(.5, .5, .5))), "\n")
ok("metarmstdiff some tau missing errors", err(metarmstdiff(estimate = c(1, 2, 1.5), se = c(.5, .5, .5), tau = c(12, NA, 12))))
ok("metarmstratio unequal tau errors", err(metarmstratio(log_ratio = c(.1, .2, .15), se = c(.05, .05, .05), tau = c(12, 24, 12))))
ok("metasurvdiff unequal time errors", err(metasurvdiff(estimate = c(.1, .2, .15), se = c(.05, .05, .05), time = c(12, 24, 12))))
ok("metasurvratio unequal time errors", err(metasurvratio(log_ratio = c(.1, .2, .15), se = c(.05, .05, .05), time = c(12, 24, 12))))
ok("metarmstdiff mixed outcome errors", err(metarmstdiff(estimate = c(1, 2, 1.5), se = .5, tau = 12, outcome = c("OS", "PFS", "OS"))))
ok("metarmstratio mixed outcome errors", err(metarmstratio(log_ratio = c(.1, .2, .15), se = .05, tau = 12, outcome = c("OS", "PFS", "OS"))))
ok("metarmstdiff mixed time_unit errors", err(metarmstdiff(estimate = c(1, 2, 1.5), se = .5, tau = 12, time_unit = c("months", "years", "months"))))
# Warnings recorded in fit$warnings: compare metarmstdiff vs metarmstratio for identical inputs
w1 <- suppressWarnings(metarmstdiff(estimate = c(1, 2, 1.5), se = .5, tau = 12, outcome = c("OS", "PFS", "OS"), allow_incompatible = TRUE))$warnings
w2 <- suppressWarnings(metarmstratio(log_ratio = c(.1, .2, .15), se = .05, tau = 12, outcome = c("OS", "PFS", "OS"), allow_incompatible = TRUE))$warnings
cat("  metarmstdiff $warnings:\n"); print(w1); cat("  metarmstratio $warnings:\n"); print(w2)
ok("metarmstratio keeps estimand warnings", any(grepl("outcome", w2)))
# tau metadata when tau differ by unit (12 months vs 1 year) not caught unless time_unit set: by design
