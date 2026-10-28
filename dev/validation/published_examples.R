# Reproduce two published survival meta-analysis examples from `metadat`.
if (!requireNamespace("metadat", quietly = TRUE) ||
    !requireNamespace("metafor", quietly = TRUE)) {
  stop("Install `metadat` and `metafor` to run published-example validation.")
}
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)

# Pignon et al. (2000): O-E/V meta-analysis of 65 head-and-neck cancer trials.
data("dat.pignon2000", package = "metadat")
pignon <- dat.pignon2000
fit_pignon <- metasurv_hr(
  oe = pignon$OmE, v = pignon$V, study = pignon$trial,
  outcome = "overall survival", experimental = "locoregional plus chemotherapy",
  comparator = "locoregional treatment", population = "nonmetastatic HNSCC",
  adjusted = FALSE, model = "fixed"
)
ref_pignon <- metafor::rma.uni(pignon$OmE / pignon$V, vi = 1 / pignon$V, method = "FE")
stopifnot(
  isTRUE(all.equal(fit_pignon$fixed$estimate, as.numeric(ref_pignon$b), tolerance = 1e-10)),
  isTRUE(all.equal(fit_pignon$fixed$se, ref_pignon$se, tolerance = 1e-10))
)

# Riley et al. (2003/2004): MYC-N prognostic HRs, kept separate for OS and DFS.
data("dat.riley2003", package = "metadat")
riley <- dat.riley2003
fit_riley <- lapply(c("OS", "DFS"), function(endpoint) {
  dat <- riley[riley$outcome == endpoint, ]
  fit <- suppressWarnings(metasurv_hr(
    log_hr = dat$yi, se = dat$sei, study = paste(endpoint, dat$study),
    outcome = endpoint, experimental = "amplified MYC-N",
    comparator = "normal/low MYC-N", population = "neuroblastoma",
    adjusted = FALSE, model = "random", method_tau = "DL", hakn = FALSE
  ))
  ref <- metafor::rma.uni(dat$yi, vi = dat$vi, method = "DL")
  stopifnot(
    isTRUE(all.equal(fit$random$estimate, as.numeric(ref$b), tolerance = 1e-8)),
    isTRUE(all.equal(fit$random$tau2, ref$tau2, tolerance = 1e-8))
  )
  fit
})
names(fit_riley) <- c("OS", "DFS")

cat("Published-example validation passed for Pignon et al. and Riley et al.\n")
