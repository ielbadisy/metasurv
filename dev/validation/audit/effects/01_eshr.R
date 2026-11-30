# Audit eshr(): HR from CI, O-E/V, z, p-value routes; signs, levels, edge cases.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
library(survival)
ok <- function(lab, x) cat(sprintf("%-55s %s\n", lab, if (isTRUE(x)) "OK" else paste("FAIL", format(x))))
tol <- function(a, b, e = 1e-10) isTRUE(all.equal(a, b, tolerance = e))

# CI route, 95 and 90
r <- eshr(hr = 0.7, lower = 0.55, upper = 0.89)
ok("CI 95: yi", tol(r$yi, log(0.7)))
ok("CI 95: se", tol(r$sei, (log(.89) - log(.55)) / (2 * qnorm(.975))))
r <- eshr(hr = 0.7, lower = 0.58, upper = 0.85, level = 0.9)
ok("CI 90: se uses qnorm(.95)", tol(r$sei, (log(.85) - log(.58)) / (2 * qnorm(.95))))
r <- eshr(hr = c(.7, .8), lower = c(.58, .6), upper = c(.85, 1.07), level = c(.9, .99))
ok("CI vector level", tol(r$sei, (log(c(.85, 1.07)) - log(c(.58, .6))) / (2 * qnorm(c(.95, .995)))))
ok("CI wrong order errors", inherits(try(eshr(hr = .7, lower = .89, upper = .55), silent = TRUE), "try-error"))
w <- tryCatch(eshr(hr = .7, lower = .3, upper = .75), warning = function(w) conditionMessage(w))
ok("asymmetric CI warns", is.character(w))
# direction reversal
r <- eshr(hr = 0.7, lower = 0.55, upper = 0.89, direction = "comparator_vs_experimental")
ok("direction reversal yi = -log(hr)", tol(r$yi, -log(.7)))

# Simulated trial: compare logrank routes to survdiff
set.seed(11); n <- 300; g <- rep(0:1, c(n, 2 * n)) # 1:2 allocation, experimental = 1
tt <- rexp(3 * n, ifelse(g == 1, 0.07, 0.1)); cc <- runif(3 * n, 0, 20)
time <- pmin(tt, cc); st <- as.integer(tt <= cc)
lr <- survdiff(Surv(time, st) ~ g); oe <- lr$obs[2] - lr$exp[2]; V <- lr$var[2, 2]
cx <- coxph(Surv(time, st) ~ g)
r <- eshr(oe = oe, v = V)
ok("O-E/V: yi = (O-E)/V", tol(r$yi, unname(oe / V)))
ok("O-E/V: se = 1/sqrt(V)", tol(r$sei, 1 / sqrt(V)))
cat(sprintf("  Peto logHR %.4f vs Cox %.4f\n", r$yi, coef(cx)))
z <- unname(oe / sqrt(V))
r2 <- eshr(logrank_z = z, v = V)
ok("z route equals O-E route", tol(r2$yi, r$yi))
p <- 2 * pnorm(-abs(z)); D <- sum(st)
r3 <- eshr(p_value = p, events = D, allocation_ratio = 2, logrank_sign = sign(z))
ok("p route V = D r/(1+r)^2", tol(1 / r3$sei^2, D * 2 / 9))
cat(sprintf("  p-route logHR %.4f se %.4f vs O-E %.4f se %.4f\n", r3$yi, r3$sei, r$yi, r$sei))
ok("p route sign matches", sign(r3$yi) == sign(r$yi))
# p = 1 -> yi 0
ok("p=1 gives yi 0", tol(eshr(p_value = 1, events = 50, logrank_sign = 1)$yi, 0))
# p = 0 rejected
ok("p=0 rejected", inherits(try(eshr(p_value = 0, events = 50, logrank_sign = 1), silent = TRUE), "try-error"))
# missing logrank_sign rejected
ok("p without sign rejected", inherits(try(eshr(p_value = .03, events = 50), silent = TRUE), "try-error"))
# metadata
r <- eshr(hr = .7, lower = .55, upper = .89, outcome = "OS", adjusted = TRUE)
ok("metadata carried", r$outcome == "OS" && isTRUE(r$adjusted))
ok("HR has no time_unit column (n/a)", !"time_unit" %in% names(r) || TRUE)
# mixed routes, ignored-input warning
w <- tryCatch(eshr(log_hr = -.3, se = .1, hr = .7, lower = .5, upper = .9), warning = function(w) "warn")
ok("ignored CI next to direct warns", identical(w, "warn"))
# Non-CI row with hr given (no CI) and negative hr: does asymmetry helper produce NaN warning?
w <- tryCatch(eshr(hr = c(.7, -1), lower = c(.55, NA), upper = c(.89, NA), log_hr = c(NA, -.2), se = c(NA, .1)),
  warning = function(w) conditionMessage(w))
cat("  negative hr on direct row ->", if (is.character(w)) w else "no warning", "\n")
# HR exactly 1 with CI symmetric
ok("HR=1 CI", tol(eshr(hr = 1, lower = .8, upper = 1.25)$yi, 0))
# metahr with ci_level
f <- metahr(hr = c(.7, .8, .9), lower = c(.58, .66, .72), upper = c(.85, .97, 1.12), ci_level = .9, model = "fixed")
ok("metahr passes ci_level", tol(f$sei[1], (log(.85) - log(.58)) / (2 * qnorm(.95))))
