# Full simulation study for metasurv.
# Input : optional args  reps (default 1000)  cores (default detectCores() - 2).
# Output: dev/validation/results/sim_full.csv (one row per scenario x measure x method)
#         dev/validation/results/sim_full_sessioninfo.txt
# Each simulated two-arm trial (1:1, exponential control hazard, PH or delayed effect,
# exponential dropout + administrative censoring) is summarised the way trials report:
# Cox HR, HR and CI rounded to 2 dp, log-rank O-E and V, log-rank p (3 dp), arm-level KM
# RMST at TAU and S(TIME) with SEs. Every summary goes through the user-facing es*()
# constructors and metasurv(). Study effects vary as log HR ~ N(mu, tau^2); targets on the
# other scales are E[g(theta)], so the normal random-effects model is misspecified there.
# The HR estimand of a study is its large-sample Cox coefficient bstar(theta), the root of the
# limiting score equation under the true hazards and censoring (= theta under PH; censoring
# dependent under the delayed effect); the HR target is E[bstar(theta)], computed exactly.
# PI coverage: for each fitted interval, the probability that a new study's true effect
# g(theta_new), theta_new ~ N(mu, tau^2) independent of the data, lies in it (400-point
# quantile grid), averaged over replications.
# Run from the package root: Rscript dev/validation/simulations/sim_full.R 1000 14

pkgload::load_all(quiet = TRUE)
library(survival)
a <- as.integer(commandArgs(TRUE))
REPS <- if (length(a) > 0) a[1] else 1000L
CORES <- if (length(a) > 1) a[2] else parallel::detectCores() - 2L
LAMBDA <- 0.08; DELAY <- 4; DROP <- 0.02; ADMIN <- 24; TAU <- 18; TIME <- 12; SEED <- 20261129
CI <- c(Wald = "Wald", HK = "HK", mHK = "mHK")
TAUM <- c("REML", "PM", "DL")
GRID <- expand.grid(k = c(3L, 5L, 10L, 20L), n = c(100L, 300L), mu = c(0, log(0.75)),
                    tau = c(0, 0.1, 0.3), scenario = c("PH", "delayed"), stringsAsFactors = FALSE)

# true survival of the experimental arm (theta = log HR after the delay)
S1 <- function(t, th, sc) if (sc == "PH") exp(-LAMBDA * exp(th) * t) else
  exp(-LAMBDA * pmin(t, DELAY) - LAMBDA * exp(th) * pmax(t - DELAY, 0))
S0 <- function(t) exp(-LAMBDA * t)
rmst <- function(f) integrate(f, 0, TAU, rel.tol = 1e-10)$value
truth1 <- function(th, sc) {
  r1 <- rmst(function(t) S1(t, th, sc)); r0 <- rmst(S0)
  s1 <- S1(TIME, th, sc); s0 <- S0(TIME)
  c(rmstdiff = r1 - r0, rmstratio = log(r1 / r0), survdiff = s1 - s0, survratio = log(s1 / s0))
}
QN <- qnorm((1:400 - 0.5) / 400)  # quantile grid for E[g(theta)] and PI coverage
h1 <- function(t, th, sc) LAMBDA * if (sc == "PH") exp(th) else ifelse(t < DELAY, 1, exp(th))
bstar <- function(th, sc) {
  if (sc == "PH") return(th)
  U <- function(b) {
    f <- function(t) { y0 <- S0(t) * exp(-DROP * t); y1 <- S1(t, th, sc) * exp(-DROP * t)
      y1 * h1(t, th, sc) - exp(b) * y1 / (y0 + exp(b) * y1) * (y0 * LAMBDA + y1 * h1(t, th, sc)) }
    integrate(f, 0, DELAY, rel.tol = 1e-10)$value + integrate(f, DELAY, ADMIN, rel.tol = 1e-10)$value
  }
  uniroot(U, c(-5, 5), tol = 1e-12)$root
}

sim_trial <- function(n, th, sc) {
  x <- rep(0:1, each = n / 2); e <- rexp(n)
  h1 <- LAMBDA * exp(th)
  t1 <- if (sc == "PH") e / h1 else
    ifelse(e <= LAMBDA * DELAY, e / LAMBDA, DELAY + (e - LAMBDA * DELAY) / h1)
  tt <- ifelse(x == 1, t1, e / LAMBDA)
  cc <- pmin(rexp(n, DROP), ADMIN)
  data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc), x = x)
}

summ_trial <- function(d) {
  f <- coxph(Surv(time, status) ~ x, d)
  lr <- survdiff(Surv(time, status) ~ x, d)
  km <- survfit(Surv(time, status) ~ x, d)
  rm <- summary(km, rmean = TAU)$table[, c("rmean", "se(rmean)")]
  st <- summary(km, times = TIME, extend = TRUE)
  b <- unname(coef(f)); s <- sqrt(vcov(f)[1])
  c(yi = b, sei = s, hr = round(exp(b), 2), lo = round(exp(b - 1.96 * s), 2),
    hi = round(exp(b + 1.96 * s), 2), oe = lr$obs[2] - lr$exp[2], v = lr$var[2, 2],
    p = max(round(1 - pchisq(lr$chisq, 1), 3), 0.001), sgn = sign(lr$obs[2] - lr$exp[2]),
    ev = sum(d$status), r0 = rm[1, 1], r1 = rm[2, 1], r0se = rm[1, 2], r1se = rm[2, 2],
    s0 = st$surv[1], s1 = st$surv[2], s0se = zse(st$std.err[1]), s1se = zse(st$std.err[2]))
}
# survival reports SE NaN when an arm's KM reaches 0; the Greenwood SE there is 0
zse <- function(x) if (is.nan(x)) 0 else x

# per-study yi/sei for every measure route, built with the package constructors
routes <- function(m) {
  m <- as.data.frame(t(m))
  arms <- function(fun, est, se, ...) fun(experimental_estimate = m[[est[2]]],
    comparator_estimate = m[[est[1]]], experimental_se = m[[se[2]]], comparator_se = m[[se[1]]], ...)
  rs <- c("r0", "r1"); rse <- c("r0se", "r1se"); ss <- c("s0", "s1"); sse <- c("s0se", "s1se")
  list(hr = m[c("yi", "sei")],
       hr_ci = eshr(hr = m$hr, lower = m$lo, upper = m$hi),
       hr_oev = eshr(oe = m$oe, v = m$v),
       hr_p = eshr(p_value = m$p, events = m$ev, allocation_ratio = 1, logrank_sign = m$sgn),
       rmstdiff = arms(esrmstdiff, rs, rse, tau = TAU),
       rmstratio = arms(esrmstratio, rs, rse, tau = TAU),
       survdiff = arms(essurvdiff, ss, sse, time = TIME),
       survratio = { m <- m[m$s0 > 0 & m$s1 > 0, ]; arms(essurvratio, ss, sse, time = TIME) })
}

# a study with S(TIME) = 0 in an arm has no log survival ratio and is left out of that analysis
fit1 <- function(r, tm, ci) {
  if (nrow(r) < 2) return(c(est = NA, lo = NA, hi = NA, tau2 = NA, plo = NA, phi = NA, kused = nrow(r)))
  f <- suppressWarnings(metasurv(yi = r$yi, sei = r$sei, measure = "sim", model = "random", methodtau = tm,
    hakn = ci != "Wald", adhochakn = ci == "mHK", prediction = "always"))$random
  c(est = f$estimate, lo = f$ci[1], hi = f$ci[2], tau2 = f$tau2,
    plo = if (is.null(f$prediction)) NA else f$prediction$interval[1],
    phi = if (is.null(f$prediction)) NA else f$prediction$interval[2], kused = nrow(r))
}

one_rep <- function(g) {
  th <- rnorm(g$k, g$mu, g$tau)
  r <- routes(vapply(th, function(t) summ_trial(sim_trial(g$n, t, g$scenario)), numeric(18)))
  meths <- rbind(expand.grid(measure = "hr", tm = TAUM, ci = CI, stringsAsFactors = FALSE),
                 expand.grid(measure = setdiff(names(r), "hr"), tm = "REML", ci = CI,
                             stringsAsFactors = FALSE))
  cbind(meths, t(mapply(function(ms, tm, ci) fit1(r[[ms]], tm, ci), meths$measure, meths$tm, meths$ci)))
}

run_scenario <- function(i) {
  g <- GRID[i, ]; set.seed(SEED + i)
  thg <- g$mu + g$tau * QN
  tg <- cbind(hr = vapply(thg, bstar, 0, sc = g$scenario),        # 400 x 5 study truths
              t(vapply(thg, truth1, numeric(4), sc = g$scenario)))
  targ <- colMeans(tg)
  res <- do.call(rbind, lapply(seq_len(REPS), function(j) one_rep(g)))
  res$base <- sub("_.*", "", res$measure)
  res$target <- targ[res$base]
  res$picov <- mapply(function(b, l, h) if (is.na(l)) NA else mean(tg[, b] >= l & tg[, b] <= h),
    res$base, res$plo, res$phi)
  out <- do.call(rbind, lapply(split(res, res[c("measure", "tm", "ci")], drop = TRUE), function(x) {
    tt <- x$target[1]; x <- x[is.finite(x$est) & is.finite(x$lo), ]
    cov <- mean(x$lo <= tt & tt <= x$hi)
    data.frame(measure = x$measure[1], methodtau = x$tm[1], ci = x$ci[1], target = tt,
      nsim = nrow(x), bias = mean(x$est) - tt, empse = sd(x$est), rmse = sqrt(mean((x$est - tt)^2)),
      coverage = cov, mcse_cov = sqrt(cov * (1 - cov) / nrow(x)), reject = mean(x$lo > 0 | x$hi < 0),
      ciwidth = mean(x$hi - x$lo), tau2 = mean(x$tau2), picov = mean(x$picov, na.rm = TRUE),
      kused = mean(x$kused), nfail = REPS - nrow(x))
  }))
  cbind(g[rep(1, nrow(out)), ], out, row.names = NULL)
}

t0 <- Sys.time()
out <- do.call(rbind, parallel::mclapply(seq_len(nrow(GRID)), run_scenario, mc.cores = CORES,
  mc.preschedule = FALSE))
dir.create("dev/validation/results", showWarnings = FALSE)
write.csv(out, "dev/validation/results/sim_full.csv", row.names = FALSE)
writeLines(c(sprintf("reps = %d; cores = %d; runtime = %.1f min", REPS, CORES,
  as.numeric(difftime(Sys.time(), t0, units = "mins"))), capture.output(sessionInfo())),
  "dev/validation/results/sim_full_sessioninfo.txt")
