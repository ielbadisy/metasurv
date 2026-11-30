# Shared setup for the pooling-engine audit: loads metasurv, metafor, meta; defines datasets.
suppressMessages({pkgload::load_all(".", quiet = TRUE)
  library(metafor); library(meta)})
fit <- function(d, ...) suppressWarnings(metasurv(d$yi, vi = d$vi, measure = "x", ...))
bcg <- as.data.frame(escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg))[, c("yi", "vi")]
sim <- function(k, tau2, seed, vr = c(0.01, 0.2)) {
  set.seed(seed); vi <- runif(k, vr[1], vr[2]); data.frame(yi = rnorm(k, -0.2, sqrt(vi + tau2)), vi = vi)
}
DATA <- list(
  bcg = bcg,
  molloy = as.data.frame(escalc("ZCOR", ri = ri, ni = ni, data = dat.molloy2014))[, c("yi", "vi")],
  hr3 = with(msurvhrexample, data.frame(yi = log(hr), vi = ((log(upper) - log(lower)) / (2 * qnorm(.975)))^2)),
  k2 = sim(2, 0.05, 1), k3 = sim(3, 0.05, 2), k5 = sim(5, 0.1, 3), k30 = sim(30, 0.08, 4),
  hugevar = transform(sim(8, 0.05, 5), vi = replace(vi, 3, 1e4)),
  tau0 = data.frame(yi = c(-.2, -.21, -.19, -.2, -.205, -.195), vi = c(.04, .05, .03, .06, .02, .05)),
  extreme = sim(10, 25, 6),
  tinyvar = transform(sim(10, 1e-6, 7, c(1e-6, 1e-5)))
)
tol <- function(a, b) { a <- as.numeric(unlist(a)); b <- as.numeric(unlist(b)); max(abs(a - b) / pmax(1, abs(b))) }
