test_that("Pignon O-E/V example reproduces metafor", {
  skip_if_not_installed("metadat")
  skip_if_not_installed("metafor")
  data("dat.pignon2000", package = "metadat")
  dat <- dat.pignon2000
  fit <- metasurv_hr(
    oe = dat$OmE, v = dat$V, study = dat$trial,
    outcome = "OS", population = "nonmetastatic HNSCC",
    adjusted = FALSE, model = "fixed"
  )
  ref <- metafor::rma.uni(dat$OmE / dat$V, vi = 1 / dat$V, method = "FE")
  expect_equal(fit$fixed$estimate, as.numeric(ref$b), tolerance = 1e-10)
  expect_equal(fit$fixed$se, ref$se, tolerance = 1e-10)
})

test_that("Riley OS and DFS examples reproduce separate metafor models", {
  skip_if_not_installed("metadat")
  skip_if_not_installed("metafor")
  data("dat.riley2003", package = "metadat")
  for (endpoint in c("OS", "DFS")) {
    dat <- dat.riley2003[dat.riley2003$outcome == endpoint, ]
    fit <- metasurv_hr(
      log_hr = dat$yi, se = dat$sei,
      study = paste(endpoint, dat$study), outcome = endpoint,
      population = "neuroblastoma", adjusted = FALSE,
      model = "random", method_tau = "DL", hakn = FALSE
    )
    ref <- metafor::rma.uni(dat$yi, vi = dat$vi, method = "DL")
    expect_equal(fit$random$estimate, as.numeric(ref$b), tolerance = 1e-8)
    expect_equal(fit$random$tau2, ref$tau2, tolerance = 1e-8)
  }
})
