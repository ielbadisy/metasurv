# Six-study IPD shared by the pass 6 and pass 7 tests.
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
