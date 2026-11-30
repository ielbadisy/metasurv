# Trim-and-fill with tied effects (rounded hazard ratios, as in published reports): metasurv uses
# average ranks for ties (msurv_tfrank), metafor uses ties.method = "first". Counts disagreements.
source("dev/validation/audit/diag/common.R")
set.seed(1); out <- NULL
for (s in 1:300) {
  k <- sample(8:25, 1); hr <- round(exp(rnorm(k, -0.2, 0.25)), 1); se <- round(runif(k, 0.1, 0.4), 1)
  yi <- log(hr); vi <- se^2
  r <- rma(yi, vi, method = "DL"); x <- msfit(yi, vi, "DL", "z")
  for (e in c("L0", "R0")) for (sd in c("left", "right")) {
    tf <- function(o) tryCatch(suppressWarnings(trimfill(o, side = sd, estimator = e)$k0), error = function(err) -1)
    a <- tf(x); b <- tf(r)
    out <- rbind(out, data.frame(s, k, e, sd, ms = a, mf = b))
  }
}
dif <- subset(out, ms != mf)  # -1 = error
SAVE <- out
cat(sprintf("%d of %d tied configurations disagree in k0\n", nrow(dif), nrow(out))); print(head(dif, 10))
with(out, print(table(e, disagree = ms != mf)))
# Minimal reproducer (case s = 2 above): 8 rounded HRs. With mid-ranks, k - max|negative rank| - 1
# is no longer the length of the rightmost run of positive ranks minus 1 (Duval & Tweedie R0):
# iteration 1 ranks are -3.5 x4, 1, 6.5, 6.5, 8 -> run length 3, R0 = 2, but the code gives
# round(8 - 3.5 - 1) = round(3.5) = 4; trimming 4 leaves four identical effects, every deviation is
# then 0 or positive, max() of an empty set is -Inf and seq_len(k - Inf) errors.
hr <- c(1, 0.9, 1, 1, 0.8, 0.5, 1, 0.8); se <- c(0.2, 0.2, 0.1, 0.1, 0.2, 0.3, 0.3, 0.2)
REPRO <- list(yi = log(hr), vi = se^2)
set.seed(1); for (s in 1:2) { k <- sample(8:25, 1); hr2 <- round(exp(rnorm(k, -0.2, 0.25)), 1); se2 <- round(runif(k, 0.1, 0.4), 1) }
cat("repro matches loop case:", isTRUE(all.equal(log(hr2), REPRO$yi)) && isTRUE(all.equal(se2^2, REPRO$vi)), "\n")
x <- msfit(REPRO$yi, REPRO$vi, "DL", "z")
cat("metasurv R0 right:", tryCatch(trimfill(x, side = "right", estimator = "R0")$k0, error = conditionMessage), "\n")
cat("metafor  R0 right:", trimfill(rma(REPRO$yi, REPRO$vi, method = "DL"), side = "right", estimator = "R0")$k0, "\n")
y <- sort(-REPRO$yi); rs <- msurv_tfrank(y - c(rma(y, REPRO$vi[order(-REPRO$yi)], method = "DL")$beta), 1e-12)
cat("iteration-1 mid-ranks:", rs, "; code R0 =", 8 - max(-rs[rs < 0]) - 1,
  "; rightmost positive run - 1 =", sum(rs > max(-rs[rs < 0])) - 1, "\n")
