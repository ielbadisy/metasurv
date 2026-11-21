fl_fit <- function() suppressWarnings(metahr(hr = c(0.72, 0.91, 0.64, 1.10, 0.85, 3.8),
  lower = c(0.55, 0.78, 0.44, 0.80, 0.60, 0.4), upper = c(0.94, 1.06, 0.93, 1.51, 1.20, 37),
  study = paste("Trial", LETTERS[1:6]), model = "both", prediction = "always"))

test_that("forest() returns its layout invisibly", {
  fit <- fl_fit()
  vis <- msurv_with_test_device(withVisible(forest(fit, prediction = TRUE)))
  expect_false(vis$visible)
  lay <- vis$value$layout
  expect_true(all(c("kind", "est", "lo", "hi", "size", "font", "y") %in% names(lay)))
  expect_identical(sum(lay$kind == "study"), 6L)
  expect_identical(lay$kind[lay$kind != "study" & lay$kind != "gap"], c("pooled", "pooled", "predict"))
  # Rows go down the page and squares scale with weight.
  expect_true(all(diff(lay$y) < 0))
  st <- lay[lay$kind == "study", ]
  expect_identical(which.max(st$size), which.min(fit$vi))
  expect_equal(max(st$size), 1)
})

test_that("forest() log axis uses round ticks and clips extreme intervals", {
  out <- msurv_with_test_device(forest(fl_fit()))
  expect_true(all(as.numeric(out$ticks) %in% c(2^(-8:8), c(1, 2, 5) %o% 10^(-3:3))))
  expect_lt(max(out$xlim), 37)
  expect_gte(max(out$xlim), 1.51)
  out <- msurv_with_test_device(forest(fl_fit(), at = c(0.5, 1, 2), xlim = c(0.4, 2.5)))
  expect_equal(as.numeric(out$ticks), c(0.5, 1, 2))
  expect_equal(out$xlim, c(0.4, 2.5))
})

test_that("forest() adds extra study columns from data =", {
  out <- msurv_with_test_device(forest(fl_fit(), data = data.frame(n = 101:106),
    leftcols = c("studlab", "n"), leftlabs = c("Study", "N")))
  expect_identical(out$leftcols, c("studlab", "n"))
  expect_true(any(grepl("Heterogeneity", out$footer)))
})

test_that("subgroup and sequence forests return their layouts invisibly", {
  fit <- fl_fit()
  sg <- suppressWarnings(subgroup(fit, group = rep(c("a", "b"), 3)))
  vis <- msurv_with_test_device(withVisible(forest(sg)))
  expect_false(vis$visible)
  lay <- vis$value$layout
  expect_identical(lay$kind[lay$kind == "header"], c("header", "header"))
  expect_identical(sum(lay$kind == "study"), 6L)
  expect_true(any(grepl("subgroup differences", vis$value$footer)))
  for (o in list(suppressWarnings(leaveoneout(fit)), suppressWarnings(cumulative(fit)))) {
    vis <- msurv_with_test_device(withVisible(forest(o)))
    expect_false(vis$visible)
    expect_identical(sum(vis$value$layout$kind == "study"), 6L)
  }
})
