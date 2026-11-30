# Shared setup for the diagnostics audit: loads metasurv from source, metafor, meta, metadat,
# and defines chk() which records |a - b| against a tolerance. Output: RES (all checks).
PKG <- "."  # run from the package root
# metasurv loaded last so its generics (metareg, trimfill, funnel, baujat, radial) mask meta/metafor.
suppressMessages({library(metafor); library(meta); library(metadat); pkgload::load_all(PKG, quiet = TRUE)})
TOL <- c(closed = 1e-6, iter = 1e-4)
RES <- data.frame()
chk <- function(lab, a, b, tol = TOL["closed"]) {
  a <- unname(unlist(a)); b <- unname(unlist(b))
  d <- if (length(a) != length(b)) Inf else max(abs(a - b), 0, na.rm = TRUE)
  if (length(a) == length(b) && any(is.na(a) != is.na(b))) d <- Inf
  RES <<- rbind(RES, data.frame(check = lab, maxdiff = d, tol = tol, ok = d <= tol))
  if (d > tol) cat(sprintf("FAIL %-60s maxdiff = %.3g\n", lab, d))
  invisible(d <= tol)
}
report <- function() cat(sprintf("%d checks, %d failed\n", nrow(RES), sum(!RES$ok)))
# metasurv fit from yi/vi with metafor-like settings; test maps to (hakn, adhochakn).
# Tight metafor convergence so that the reference is accurate beyond 1e-6.
CTRL <- list(threshold = 1e-14, maxiter = 1e4, tol = 1e-14)
TESTS <- list(z = c(FALSE, FALSE), knha = c(TRUE, FALSE), adhoc = c(TRUE, TRUE))
msfit <- function(yi, vi, tau = "REML", test = "adhoc", model = "random", ...)
  suppressWarnings(metasurv(yi = yi, vi = vi, measure = "logHR", model = model, methodtau = tau,
    hakn = TESTS[[test]][1], adhochakn = TESTS[[test]][2], ...))
# Datasets: (yi, vi, data) with enough studies.
bcg <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
hack <- dat.hackshaw1998
pig <- dat.pignon2000; pig <- transform(pig, yi = OmE / V, vi = 1 / V)
DATA <- list(bcg = bcg, hack = hack, pig = pig)
