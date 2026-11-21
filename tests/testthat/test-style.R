test_that("msurvstyle() defaults match the classic look", {
  st <- msurvstyle()
  expect_s3_class(st, "msurvstyle")
  expect_identical(st$theme, "classic")
  expect_identical(st$square, "gray25")
  expect_identical(st$diamond, "#2B5C8A")
  expect_identical(st$predict, "#A9C1D9")
  expect_identical(st$ci.format, "[%s; %s]")
  expect_equal(st$cex, 0.75)
  expect_identical(msurv_contour_cols(st, 3), grDevices::gray(seq(0.55, 0.92, length.out = 3)))
})

test_that("msurvstyle() applies themes and overrides, and rejects bad input", {
  expect_identical(msurvstyle("colour")$square, "#0072B2")
  expect_identical(msurvstyle("mono", diamond = "red")$diamond, "red")
  expect_length(msurv_contour_cols(msurvstyle("colour"), 4), 4)
  expect_error(msurvstyle(squares = "red"), "Unknown style element")
  expect_error(msurvstyle(square = "notacolour"), "valid colour")
  expect_error(msurvstyle(ci.format = "%s"), "two `%s`")
  expect_error(msurvstyle(lwd = -1), "positive")
  expect_error(msurv_style(list()), "msurvstyle")
  expect_output(print(msurvstyle()), "theme: classic")
})

test_that("style resolution: argument, then option, then default", {
  expect_identical(msurv_style(NULL)$theme, "classic")
  old <- options(metasurv.style = msurvstyle("mono"))
  on.exit(options(old))
  expect_identical(msurv_style(NULL)$theme, "mono")
  expect_identical(msurv_style("colour")$theme, "colour")
})

test_that("every plot draws with each theme and a custom CI format", {
  fit <- suppressWarnings(metahr(hr = c(0.72, 0.91, 0.64, 0.80),
    lower = c(0.55, 0.78, 0.44, 0.60), upper = c(0.94, 1.06, 0.93, 1.07),
    study = c("A", "B", "C", "D"), model = "both"))
  mr <- metareg(fit, ~ yr, data = data.frame(yr = 1:4))
  for (th in c("classic", "colour", "mono")) {
    msurv_with_test_device({
      expect_silent(forest(fit, style = th))
      expect_silent(forest(leaveoneout(fit), style = th))
      expect_silent(forest(cumulative(fit), style = th))
      expect_silent(forest(subgroup(fit, c("a", "a", "b", "b")), style = th))
      expect_silent(funnel(fit, contours = c(0.9, 0.95), style = th))
      expect_silent(funnel(trimfill(fit), style = th))
      expect_silent(bubble(mr, style = th))
      expect_silent(baujat(fit, style = th))
      expect_silent(radial(fit, style = th))
    })
  }
  st <- msurvstyle(ci.format = "(%s to %s)")
  msurv_with_test_device(out <- forest(fit, style = st))
  expect_true(is.list(out))
  expect_identical(msurv_fmt_ci(log(0.5), log(0.4), log(0.6), TRUE, 2, st$ci.format),
    "0.50 (0.40 to 0.60)")
})
