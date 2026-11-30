# Bias and coverage of the pooled curve of one arm at month 24, by trials, trial size, heterogeneity and
# number of intervals (1000 replicates, 48 scenarios, exponential survival, normal log hazards).
# The target is the model's own mean, prod sin^2(E[asin sqrt(q)]), not the mean survival across trials;
# with heterogeneity it depends on the intervals. Replicates with a trial ending before month 24 are
# dropped (`used` is the share kept).
# In: nothing. Out: dev/validation/results/survcurve_sim.csv. Run from the package root.
pkgload::load_all(".", quiet = TRUE)
REPS <- 1000; LAM <- .05; END <- 24; QN <- qnorm((1:400 - .5) / 400)
G <- expand.grid(k = c(3, 5, 10, 20), n = c(50, 150), het = c(0, .3), m = c(4, 8, 24))
sim <- function(g) {
  tt <- seq_len(g$m) * END / g$m
  target <- sin(mean(asin(sqrt(exp(-LAM * exp(g$het * QN) * END / g$m)))))^(2 * g$m)
  one <- function() {
    x <- lapply(seq_len(g$k), function(i) {
      e <- rexp(g$n, LAM * exp(rnorm(1, 0, g$het))); cc <- pmin(rexp(g$n, .01), 30); t <- pmin(e, cc)
      if (max(t) >= END) msurv_intervals(t, as.numeric(e <= cc), tt)
    })
    if (any(vapply(x, is.null, NA))) return(c(NA, NA))
    get <- function(v) do.call(rbind, lapply(x, `[[`, v))
    a <- msurv_dlcurve(get("y"), get("v"))[g$m, ]
    c(a$surv - target, a$lower <= target & target <= a$upper)
  }
  x <- replicate(REPS, one()); ok <- is.finite(x[1, ])
  c(target = target, used = mean(ok), bias = mean(x[1, ok]), coverage = mean(x[2, ok]))
}
res <- parallel::mclapply(seq_len(nrow(G)), function(i) { set.seed(500 + i); sim(G[i, ]) },
  mc.cores = 14, mc.preschedule = FALSE)
write.csv(cbind(G, round(do.call(rbind, res), 3)), "dev/validation/results/survcurve_sim.csv", row.names = FALSE)
