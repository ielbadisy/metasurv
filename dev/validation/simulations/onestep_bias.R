# Large-sample error of the Peto one-step log HR, (O - E)/V, against the true log HR.
# Input : none. Output: dev/validation/results/onestep_bias.csv (ratio = experimental:control).
# One trial of N participants per row: proportional hazards, administrative censoring at ADMIN.
# Run from the package root: Rscript dev/validation/simulations/onestep_bias.R

library(survival)
N <- 400000; LAMBDA <- 0.08; ADMIN <- 24
set.seed(1)
one <- function(hr, r) {
  x <- rbinom(N, 1, r / (1 + r)); t <- rexp(N, LAMBDA * hr^x)
  d <- data.frame(x, s = as.integer(t <= ADMIN), t = pmin(t, ADMIN))
  l <- survdiff(Surv(t, s) ~ x, d)
  c(hr = hr, ratio = r, cox = exp(unname(coef(coxph(Surv(t, s) ~ x, d)))),
    onestep = exp((l$obs[2] - l$exp[2]) / l$var[2, 2]))
}
g <- expand.grid(hr = c(.25, .5, .75, 1.5, 2, 4), r = c(1 / 3, 1, 3))
write.csv(round(t(mapply(one, g$hr, g$r)), 4), "dev/validation/results/onestep_bias.csv", row.names = FALSE)
