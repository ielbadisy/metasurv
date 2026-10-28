# Simulation study for metasurv inference under proportional and delayed effects.
# Run from the package root. The optional first command-line argument is the
# number of meta-analyses per scenario (default 500).

if (!requireNamespace("survival", quietly = TRUE)) {
  stop("Install `survival` to run this simulation.")
}
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)

simulate_event_time <- function(n, treatment, log_hr, scenario, delay = 4,
                                baseline = 0.1) {
  e <- stats::rexp(n)
  if (scenario == "PH") return(e / (baseline * exp(log_hr * treatment)))
  before <- baseline
  after <- baseline * exp(log_hr * treatment)
  ifelse(e <= before * delay, e / before, delay + (e - before * delay) / after)
}

estimate_trial <- function(n, log_hr, scenario, censor_rate) {
  treatment <- stats::rbinom(n, 1, 0.5)
  event <- simulate_event_time(n, treatment, log_hr, scenario)
  censor <- stats::rexp(n, censor_rate)
  observed <- pmin(event, censor)
  status <- as.integer(event <= censor)
  fit <- try(survival::coxph(survival::Surv(observed, status) ~ treatment), silent = TRUE)
  if (inherits(fit, "try-error")) return(c(yi = NA_real_, sei = NA_real_))
  c(yi = unname(stats::coef(fit)), sei = sqrt(diag(stats::vcov(fit)))[1])
}

reference_cache <- new.env(parent = emptyenv())
reference_effect <- function(scenario, log_hr, censor_rate) {
  if (scenario == "PH") return(log_hr)
  key <- paste(scenario, log_hr, censor_rate, sep = "|")
  if (exists(key, envir = reference_cache, inherits = FALSE)) {
    return(get(key, envir = reference_cache, inherits = FALSE))
  }
  set.seed(1049)
  value <- estimate_trial(200000, log_hr, scenario, censor_rate)["yi"]
  assign(key, value, envir = reference_cache)
  value
}

one_meta_analysis <- function(k, n, mean_log_hr, tau, scenario, censor_rate) {
  study_truth <- stats::rnorm(k, mean_log_hr, tau)
  estimates <- vapply(study_truth, function(theta) {
    estimate_trial(n, theta, scenario, censor_rate)
  }, numeric(2))
  valid <- is.finite(estimates[1, ]) & is.finite(estimates[2, ]) & estimates[2, ] > 0
  if (sum(valid) < 2L) return(NULL)
  suppressWarnings(msurv_meta(
    yi = estimates[1, valid], sei = estimates[2, valid], measure = "Simulated HR",
    model = "random", method_tau = "REML", hakn = TRUE, adhoc_hakn = TRUE,
    prediction = "always"
  ))
}

evaluate_scenario <- function(k, n, mean_log_hr, tau, scenario, censor_rate, reps) {
  target <- reference_effect(scenario, mean_log_hr, censor_rate)
  results <- replicate(reps, {
    fit <- one_meta_analysis(k, n, mean_log_hr, tau, scenario, censor_rate)
    if (is.null(fit)) return(rep(NA_real_, 6))
    ci <- fit$random$ci
    pi <- fit$random$prediction$interval
    c(
      estimate = fit$random$estimate,
      covered = ci[1] <= target && target <= ci[2],
      rejected_null = ci[1] > 0 || ci[2] < 0,
      tau2 = fit$random$tau2,
      pi_width = diff(pi),
      k_analyzed = fit$k
    )
  })
  estimates <- results["estimate", ]
  data.frame(
    k = k, n_per_study = n, true_log_hr = mean_log_hr, true_tau = tau,
    scenario = scenario, censor_rate = censor_rate, reps = reps,
    successful = sum(is.finite(estimates)),
    bias = mean(estimates - target, na.rm = TRUE),
    rmse = sqrt(mean((estimates - target)^2, na.rm = TRUE)),
    coverage = mean(results["covered", ], na.rm = TRUE),
    rejection_rate = mean(results["rejected_null", ], na.rm = TRUE),
    mean_tau2 = mean(results["tau2", ], na.rm = TRUE),
    mean_pi_width = mean(results["pi_width", ], na.rm = TRUE)
  )
}

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args)) as.integer(args[1]) else 500L
grid <- expand.grid(
  k = c(3L, 5L, 10L), n = c(60L, 200L),
  mean_log_hr = c(0, log(0.75)), tau = c(0, 0.2),
  scenario = c("PH", "delayed"), censor_rate = c(0.03, 0.1),
  stringsAsFactors = FALSE
)
set.seed(20260811)
results <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  with(grid[i, ], evaluate_scenario(
    k, n, mean_log_hr, tau, scenario, censor_rate, reps
  ))
}))
dir.create("dev/validation/results", recursive = TRUE, showWarnings = FALSE)
utils::write.csv(results, "dev/validation/results/survival_meta_simulation.csv",
  row.names = FALSE
)
print(results)
