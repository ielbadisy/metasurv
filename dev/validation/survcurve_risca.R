# msurv_dlcurve() against RISCA 1.0.7 survival.summary() on RISCA::dataHepatology, for the studies followed
# to at least 6 or 12 months.
# In: RISCA. Out: results/survcurve_risca.csv (largest absolute difference in the curve and its limits).
# Run from the package root.
pkgload::load_all(".", quiet = TRUE); data(dataHepatology, package = "RISCA")
one <- function(tm, model) {
  d <- dataHepatology; d <- d[d$study %in% names(which(tapply(d$time, d$study, max) >= tm)) & d$time <= tm, ]
  d <- d[order(d$study, d$time), ]
  r <- RISCA::survival.summary(d$study, d$time, d$n.risk, d$survival, "Greenwood")
  q <- ave(d$survival, d$study, FUN = function(s) s / c(1, s[-length(s)]))
  f <- function(x) matrix(x, ncol = length(unique(d$time)), byrow = TRUE)
  a <- msurv_dlcurve(f(asin(sqrt((d$n.risk * q + .25) / (d$n.risk + .5)))), f(1 / (4 * (d$n.risk + .5))),
    model, 2 * pnorm(1.96) - 1)
  data.frame(months = tm, model, trials = length(unique(d$study)),
    maxdiff = max(abs(as.matrix(a) - r[[paste0("summary.", model)]][, 2:4])))
}
out <- do.call(rbind, Map(one, c(6, 6, 12, 12), c("random", "fixed")))
write.csv(out, "dev/validation/results/survcurve_risca.csv", row.names = FALSE)
