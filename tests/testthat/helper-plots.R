msurv_with_test_device <- function(code) {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file = file, width = 8, height = 6)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)
  force(code)
}
