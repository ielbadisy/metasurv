# Trim-and-fill R0 vs metafor on 600 simulated sets of rounded HRs (k 6-20, SE 0.08-0.4, half with
# small-study asymmetry), both sides = 1200 comparisons. Prints the reproducer, then the counts.
pkgload::load_all(quiet = TRUE)
hr <- c(1, 0.9, 1, 1, 0.8, 0.5, 1, 0.8); se <- c(0.2, 0.2, 0.1, 0.1, 0.2, 0.3, 0.3, 0.2)
x <- metasurv(yi = log(hr), sei = se, measure = "HR", methodtau = "DL", hakn = FALSE)
print(trimfill(x, side = "right", estimator = "R0")$k0)
print(metafor::trimfill(metafor::rma(log(hr), se^2, method = "DL"), side = "right", estimator = "R0")$k0)
set.seed(1); d <- 0; n <- 0; cr <- 0
for (i in 1:600) {
  k <- sample(6:20, 1); s <- runif(k, .08, .4); y <- log(round(exp(rnorm(k, -.2 + 1.5 * s * (runif(1) < .5), s)), 2))
  if (length(unique(y)) < 3) next
  for (sd in c("left", "right")) {
    a <- tryCatch(trimfill(suppressWarnings(metasurv(y, sei = s, measure = "HR", methodtau = "DL", hakn = FALSE)),
      side = sd, estimator = "R0")$k0, error = function(e) NA)
    b <- tryCatch(metafor::trimfill(metafor::rma(y, s^2, method = "DL"), side = sd, estimator = "R0")$k0,
      error = function(e) NA)
    n <- n + 1; cr <- cr + is.na(a); d <- d + (!is.na(a) & !is.na(b) & a != b)
  }
}
cat("cases", n, "metasurv errors", cr, "disagreements", d, "\n")
