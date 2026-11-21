# Book pass 6 (Ch 16) fixes.

ipd6 <- function() {
  set.seed(6)
  d <- do.call(rbind, lapply(1:6, function(j) {
    n <- 40
    data.frame(study = paste("S", j), arm = rep(c("trt", "ctl"), each = n),
      time = rexp(2 * n, 0.25 + 0.05 * j), status = rbinom(2 * n, 1, 0.8))
  }))
  # Study 6: no event before 3 in the treatment arm, so its RMST(3) = 3 and S(3) = 1 with SE 0.
  s6 <- d$study == "S 6" & d$arm == "trt"
  d$time[s6] <- 3.5 + d$time[s6]
  d
}

test_that("an arm SE of 0 is accepted and matches metafor on the log ratio", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  rd <- ipdcontrast(ipd6(), "rmstdiff", experimental = "trt", tau = 3)
  expect_equal(rd$experimental_se[6], 0)
  fit <- with(rd, metarmstratio(experimental_estimate = experimental_estimate,
    comparator_estimate = comparator_estimate, experimental_se = experimental_se,
    comparator_se = comparator_se, tau = 3, study = study, adhochakn = FALSE))
  yi <- log(rd$experimental_estimate / rd$comparator_estimate)
  vi <- rd$experimental_se^2 / rd$experimental_estimate^2 + rd$comparator_se^2 / rd$comparator_estimate^2
  expect_equal(fit$yi, yi)
  expect_equal(fit$vi, vi)
  m <- metafor::rma(yi, vi, method = "REML", test = "knha")
  expect_equal(fit$random$estimate, as.numeric(m$b), tolerance = 1e-5)
  expect_equal(fit$random$ci, c(m$ci.lb, m$ci.ub), tolerance = 1e-4)
  expect_equal(fit$random$tau2, m$tau2, tolerance = 1e-5)

  sd <- ipdcontrast(ipd6(), "survdiff", experimental = "trt", t = 3)
  expect_equal(sd$experimental_estimate[6], 1)
  expect_no_warning(fs <- with(sd, metasurvratio(experimental_estimate = experimental_estimate,
    comparator_estimate = comparator_estimate, experimental_se = experimental_se,
    comparator_se = comparator_se, time = 3, study = study, prediction = "never")))
  expect_equal(fs$vi, with(sd, experimental_se^2 / experimental_estimate^2 +
    comparator_se^2 / comparator_estimate^2))
  expect_error(metarmstratio(experimental_estimate = 3, comparator_estimate = 3,
    experimental_se = 0, comparator_se = 0, tau = 3), "non-positive contrast variance")
  expect_error(metarmstdiff(experimental_estimate = 3, comparator_estimate = 2,
    experimental_se = -1, comparator_se = 1, tau = 3), "non-negative")
})

test_that("baujat() and radial() label selected studies without overlap", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  pg <- metadat::dat.pignon2000
  f <- metahr(oe = pg$OmE, v = pg$V, study = pg$trial)
  pdf(NULL)
  on.exit(grDevices::dev.off())
  b <- baujat(f, studlab = pg$trial == "UW-77")
  expect_equal(b$study[b$labelled], "UW-77")
  b2 <- baujat(f, studlab = c("UW-77", "Toulouse"))
  expect_setequal(b2$study[b2$labelled], c("Toulouse", "UW-77"))
  b5 <- baujat(f, studlab = 5)
  sc <- b5$contribution / max(b5$contribution) + b5$influence / max(b5$influence)
  expect_setequal(b5$study[b5$labelled], b5$study[order(-sc)[1:5]])
  expect_lt(sum(baujat(f)$labelled), 65)
  expect_equal(sum(baujat(f, overlap = TRUE)$labelled), 65)
  expect_false(any(baujat(f, studlab = FALSE)$labelled))
  r <- radial(f, studlab = 3)
  expect_s3_class(r, "data.frame")
})

test_that("ipdcontrast() flags a non-converged Cox fit and can fall back to log-rank", {
  d <- ipd6()
  d$status[d$study == "S 1" & d$arm == "trt"] <- 0
  expect_warning(h <- ipdcontrast(d, "hr", experimental = "trt"), "did not converge for S 1")
  expect_equal(h$converged, c(FALSE, rep(TRUE, 5)))
  expect_equal(h$method, rep("cox", 6))
  expect_warning(h2 <- ipdcontrast(d, "hr", experimental = "trt", nonconverged = "logrank"),
    "log-rank")
  expect_equal(h2[-1, ], h[-1, ], ignore_attr = TRUE)
  d1 <- d[d$study == "S 1", ]
  lr <- survival::survdiff(survival::Surv(time, status) ~ I(arm == "trt"), data = d1)
  oe <- lr$obs[2] - lr$exp[2]
  v <- lr$var[2, 2]
  expect_equal(h2$estimate[1], oe / v)
  expect_equal(h2$se[1], 1 / sqrt(v))
  expect_equal(h2$method[1], "logrank")
  expect_equal(eshr(oe = oe, v = v)$yi, h2$estimate[1])
})

test_that("predictionse = 'hakn' reproduces metafor's knha prediction interval", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  d <- metafor::escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = metadat::dat.bcg)
  m <- metafor::rma(d$yi, d$vi, test = "knha")
  p <- predict(m)
  f <- metasurv(yi = d$yi, vi = d$vi, measure = "log RR", hakn = TRUE, adhochakn = FALSE,
    predictiondf = "k-1", predictionse = "hakn")
  expect_equal(f$random$prediction$interval, c(p$pi.lb, p$pi.ub), tolerance = 1e-5)
  # The default is unchanged: t(k - 2) and the conventional SE.
  f0 <- metasurv(yi = d$yi, vi = d$vi, measure = "log RR", hakn = TRUE)
  se0 <- sqrt(f0$random$tau2 + 1 / sum(f0$random$weights))
  expect_equal(f0$random$prediction$interval,
    f0$random$estimate + c(-1, 1) * qt(0.975, f0$k - 2) * se0)
  expect_equal(metasurv(yi = d$yi, vi = d$vi, measure = "log RR", predictionse = "hakn")$random$prediction,
    metasurv(yi = d$yi, vi = d$vi, measure = "log RR")$random$prediction)
})

test_that("bubble() labels the y axis with the measure and draws no title by default", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  bcg <- metadat::dat.bcg
  d <- metafor::escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = bcg)
  mr <- metareg(metasurv(yi = d$yi, vi = d$vi, measure = "log RR"), mods = ~ ablat, data = bcg)
  pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control("enable")
  bubble(mr)
  txt <- paste(deparse(grDevices::recordPlot()[[1]]), collapse = " ")
  expect_match(txt, "log RR", fixed = TRUE)
  expect_false(grepl("Meta-regression", txt, fixed = TRUE))
  expect_false(grepl("\"raw\"", txt, fixed = TRUE))
})

test_that("forest() keeps a readable panel and footer on a narrow device", {
  rd <- ipdcontrast(ipd6(), "rmstdiff", experimental = "trt", tau = 3)
  fr <- metarmstdiff(estimate = rd$estimate, se = rd$se, tau = 3, study = rd$study)
  grDevices::png(tempfile(fileext = ".png"), 5, 4, units = "in", res = 72)
  on.exit(grDevices::dev.off())
  expect_no_warning(out <- forest(fr, prediction = TRUE))
  expect_gte(length(out$footer), 2)
  expect_lt(out$cex, msurvstyle()$cex)
  expect_true(all(graphics::strwidth(out$footer, cex = out$cex * 0.85) <= 1))
  expect_gte(length(out$ticks), 2)
  tk <- metasurv:::msurv_axis_ticks(c(-0.6, 0.7), FALSE, min_gap = 0.4)$at
  expect_true(all(diff(tk) >= 0.4))
  expect_equal(metasurv:::msurv_axis_ticks(c(-0.6, 0.7), FALSE)$at, seq(-0.6, 0.6, 0.2))
})

test_that("subgroup forest can collapse studies and sort within subgroups", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  pg <- metadat::dat.pignon2000
  f <- metahr(oe = pg$OmE, v = pg$V, study = pg$trial)
  sg <- subgroup(f, group = pg$grp)
  pdf(NULL)
  on.exit(grDevices::dev.off())
  short <- forest(sg, studies = FALSE)
  expect_equal(nrow(short$rows), 4)
  expect_equal(short$rows$kind, rep("pooled", 4))
  full <- forest(sg, sortvar = pg$OmE / pg$V)
  g1 <- full$rows$label[full$rows$kind == "study"][1:8]
  i1 <- which(pg$grp == 1)
  expect_equal(g1, pg$trial[i1][order((pg$OmE / pg$V)[i1])])
})
