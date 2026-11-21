# Book pass 7 (Ch 16): metasurv() default interval, plot layout.

test_that("metasurv() defaults to modified Hartung-Knapp, like metahr()", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  d <- metafor::escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = metadat::dat.bcg)
  f <- metasurv(yi = d$yi, vi = d$vi, measure = "log RR")
  expect_true(f$hakn); expect_true(f$adhochakn)
  h <- metahr(log_hr = d$yi, se = sqrt(d$vi))
  expect_equal(f$random[c("estimate", "se", "ci", "ci_method")], h$random[c("estimate", "se", "ci", "ci_method")])
  m <- metafor::rma(d$yi, d$vi, test = "knha")
  expect_equal(metasurv(yi = d$yi, vi = d$vi, measure = "log RR", adhochakn = FALSE)$random$ci,
    c(m$ci.lb, m$ci.ub), tolerance = 1e-5)
  # hakn = FALSE restores the former Wald default, which matches rma(test = "z").
  z <- metafor::rma(d$yi, d$vi)
  expect_equal(metasurv(yi = d$yi, vi = d$vi, measure = "log RR", hakn = FALSE)$random$ci,
    c(z$ci.lb, z$ci.ub), tolerance = 1e-5)
  # metareg() inherits the Knapp-Hartung test.
  mr <- metareg(f, mods = ~ ablat, data = metadat::dat.bcg)
  expect_identical(mr$QM$distribution, "F")
  # The prediction interval default is unchanged: t(k - 2), conventional SE.
  se0 <- sqrt(f$random$tau2 + 1 / sum(f$random$weights))
  expect_equal(f$random$prediction$interval, f$random$estimate + c(-1, 1) * qt(0.975, f$k - 2) * se0)
})

pignon <- function() {
  skip_if_not_installed("metadat")
  pg <- metadat::dat.pignon2000
  suppressWarnings(metahr(oe = pg$OmE, v = pg$V, study = pg$trial, hakn = TRUE, adhochakn = FALSE))
}

test_that("funnel() draws no automatic title", {
  tf <- trimfill(pignon())
  pdf(NULL); on.exit(grDevices::dev.off())
  grDevices::dev.control("enable")
  funnel(tf, contours = c(0.9, 0.95, 0.99))
  expect_false(grepl("Funnel plot", paste(deparse(grDevices::recordPlot()[[1]]), collapse = " ")))
})

test_that("forest() axis text does not overlap on a short device", {
  rd <- ipdcontrast(ipd6(), "rmstdiff", experimental = "trt", tau = 3)
  fr <- metarmstdiff(estimate = rd$estimate, se = rd$se, tau = 3, study = rd$study)
  grDevices::png(tempfile(fileext = ".png"), 7, 3.4, units = "in", res = 72)
  on.exit(grDevices::dev.off())
  out <- forest(fr, prediction = TRUE, xlab = "RMST difference at 3 years (years)",
    label.left = "Favours control", label.right = "Favours treatment")
  # Centres at least 15% further apart than the two half heights.
  h <- 1.15 * graphics::strheight("Mg", cex = out$cex)
  expect_gt(-diff(out$texty[c("ticks", "xlab")]), h * (0.9 + 1) / 2)
  expect_gt(-diff(out$texty[c("xlab", "sides")]), h * (1 + 0.9) / 2)
  expect_gt(-diff(out$texty[c("sides", "footer")]), h * (0.9 + 0.85) / 2)
})

test_that("baujat() leaves room for the label of the top point", {
  fh <- pignon()
  pdf(NULL); on.exit(grDevices::dev.off())
  b <- baujat(fh, studlab = 5)
  top <- which.max(b$influence)
  expect_true(b$labelled[top])
  expect_gt(graphics::par("usr")[4], b$influence[top] + 1.5 * graphics::strheight("Mg", cex = 0.7))
})
