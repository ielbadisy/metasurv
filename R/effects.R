#' Standardize Published RMST Difference Inputs
#'
#' Converts restricted mean survival time differences into standardized
#' meta-analytic inputs on the raw difference scale.
#'
#' @param estimate RMST difference.
#' @param lower Lower confidence limit for `estimate`.
#' @param upper Upper confidence limit for `estimate`.
#' @param se Standard error for `estimate`.
#' @param tau Optional RMST truncation time for each study.
#' @param study Optional study labels.
#' @param level Confidence level associated with `lower` and `upper`; a single
#'   value or one value per row.
#' @param experimental_estimate,comparator_estimate Optional arm-level RMST
#'   estimates used to construct the contrast.
#' @param experimental_se,comparator_se Standard errors of the arm estimates. An arm SE of 0
#'   (no events before the time point) is accepted as long as the contrast SE is
#'   positive.
#' @param covariance Optional covariance between the arm estimates; zero for
#'   independent randomized arms.
#' @param direction Orientation of the supplied contrast.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `tau`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `tau`.
#' @examples
#' esrmstdiff(experimental_estimate = c(18.2, 17.1, 19.0, 18.4, 17.8),
#'   comparator_estimate = c(16.0, 15.8, 16.9, 16.5, 16.2),
#'   experimental_se = c(0.8, 0.9, 0.7, 0.8, 0.9),
#'   comparator_se = c(0.7, 0.8, 0.8, 0.7, 0.8),
#'   tau = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
esrmstdiff <- function(estimate = NULL,
                               lower = NULL,
                               upper = NULL,
                               se = NULL,
                               experimental_estimate = NULL,
                               comparator_estimate = NULL,
                               experimental_se = NULL,
                               comparator_se = NULL,
                               covariance = 0,
                               tau = NULL,
                               study = NULL,
                               level = 0.95,
                               direction = "experimental_vs_comparator",
                               outcome = "unspecified",
                               experimental = "experimental",
                               comparator = "comparator",
                               population = "all participants",
                               adjusted = NULL,
                               time_unit = "unspecified",
                               study_id = NULL,
                               comparison_id = NULL,
                               shared_control_id = NULL,
                               effect_id = NULL) {
  contrast <- msurv_resolve_arm_contrast(
    estimate, se, experimental_estimate, comparator_estimate,
    experimental_se, comparator_se, covariance
  )
  estimate <- contrast$estimate
  se <- contrast$se
  n <- msurv_common_length(list(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    tau = tau,
    study = study
  ))

  tau <- msurv_prepare_positive_numeric(tau, n, "tau", required = FALSE)
  msurv_check_rmst_le_tau(experimental_estimate, comparator_estimate, tau)

  dat <- msurv_standardize_raw_effect(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    study = study,
    level = level,
    estimate_name = "estimate",
    metadata = list(tau = tau)
  )
  dat$extraction_method <- if (is.null(experimental_estimate)) "reported_contrast" else "arm_level_delta"
  msurv_attach_contract(dat, direction, outcome, experimental, comparator,
    population, adjusted, time_unit, study_id, comparison_id,
    shared_control_id, effect_id
  )
}

#' Standardize Published RMST Ratio Inputs
#'
#' Converts restricted mean survival time ratios into standardized meta-analytic
#' inputs on the log-ratio scale.
#'
#' @param ratio RMST ratio on the natural scale.
#' @param lower Lower confidence limit for `ratio`.
#' @param upper Upper confidence limit for `ratio`.
#' @param se Standard error for `log_ratio` (always on the log scale); `ratio` with `se` and no
#'   confidence limits is read as `log_ratio = log(ratio)`.
#' @param log_ratio Log RMST ratio.
#' @param tau Optional RMST truncation time for each study.
#' @param study Optional study labels.
#' @param level Confidence level associated with `lower` and `upper`; a single
#'   value or one value per row.
#' @param experimental_estimate,comparator_estimate Optional arm-level RMST
#'   estimates used to construct the ratio.
#' @param experimental_se,comparator_se Standard errors of the arm estimates. An arm SE of 0
#'   (no events before the time point) is accepted as long as the contrast SE is
#'   positive.
#' @param covariance Optional covariance between the arm estimates.
#' @param direction Orientation of the supplied ratio.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `tau`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `tau`.
#' @examples
#' esrmstratio(experimental_estimate = c(18.2, 17.1, 19.0, 18.4, 17.8),
#'   comparator_estimate = c(16.0, 15.8, 16.9, 16.5, 16.2),
#'   experimental_se = c(0.8, 0.9, 0.7, 0.8, 0.9),
#'   comparator_se = c(0.7, 0.8, 0.8, 0.7, 0.8),
#'   tau = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
esrmstratio <- function(ratio = NULL,
                                lower = NULL,
                                upper = NULL,
                                se = NULL,
                                log_ratio = NULL,
                                experimental_estimate = NULL,
                                comparator_estimate = NULL,
                                experimental_se = NULL,
                                comparator_se = NULL,
                                covariance = 0,
                                tau = NULL,
                                study = NULL,
                                level = 0.95,
                                direction = "experimental_vs_comparator",
                                outcome = "unspecified",
                                experimental = "experimental",
                                comparator = "comparator",
                                population = "all participants",
                                adjusted = NULL,
                                time_unit = "unspecified",
                                study_id = NULL,
                                comparison_id = NULL,
                                shared_control_id = NULL,
                                effect_id = NULL) {
  if (!is.null(experimental_estimate) && !is.null(log_ratio)) {
    stop("Supply either arm-level estimates or `log_ratio`, not both.", call. = FALSE)
  }
  contrast <- msurv_resolve_arm_contrast(
    ratio, se, experimental_estimate, comparator_estimate,
    experimental_se, comparator_se, covariance, ratio = TRUE
  )
  ratio <- contrast$estimate
  se <- contrast$se
  # The arm path gives the log ratio directly; dropping `ratio` avoids a spurious "ignored input" warning.
  if (!is.null(contrast$log_estimate)) {
    log_ratio <- contrast$log_estimate
    ratio <- NULL
  }
  n <- msurv_common_length(list(
    ratio = ratio,
    lower = lower,
    upper = upper,
    se = se,
    log_ratio = log_ratio,
    tau = tau,
    study = study
  ))

  tau <- msurv_prepare_positive_numeric(tau, n, "tau", required = FALSE)
  msurv_check_rmst_le_tau(experimental_estimate, comparator_estimate, tau)

  dat <- msurv_standardize_log_ratio(
    ratio = ratio,
    lower = lower,
    upper = upper,
    se = se,
    log_ratio = log_ratio,
    study = study,
    level = level,
    ratio_name = "ratio",
    log_name = "log_ratio",
    metadata = list(tau = tau)
  )
  dat$extraction_method <- if (is.null(experimental_estimate)) "reported_contrast" else "arm_level_delta"
  msurv_attach_contract(dat, direction, outcome, experimental, comparator,
    population, adjusted, time_unit, study_id, comparison_id,
    shared_control_id, effect_id
  )
}

#' Standardize Published Fixed-Time Survival Difference Inputs
#'
#' Converts fixed-time survival differences into standardized meta-analytic
#' inputs on the raw difference scale.
#'
#' @param estimate Fixed-time survival difference.
#' @param lower Lower confidence limit for `estimate`.
#' @param upper Upper confidence limit for `estimate`.
#' @param se Standard error for `estimate`.
#' @param time Fixed time point used to define the survival contrast.
#' @param study Optional study labels.
#' @param level Confidence level associated with `lower` and `upper`; a single
#'   value or one value per row.
#' @param experimental_estimate,comparator_estimate Optional arm-level survival
#'   probabilities used to construct the contrast.
#' @param experimental_se,comparator_se Standard errors of the arm estimates. An arm SE of 0
#'   (no events before the time point) is accepted as long as the contrast SE is
#'   positive.
#' @param covariance Optional covariance between the arm estimates.
#' @param direction Orientation of the supplied contrast.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `time`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `time`.
#' @examples
#' essurvdiff(experimental_estimate = c(0.62, 0.58, 0.66, 0.60, 0.64),
#'   comparator_estimate = c(0.52, 0.51, 0.57, 0.55, 0.54),
#'   experimental_se = c(0.04, 0.05, 0.03, 0.04, 0.04),
#'   comparator_se = c(0.04, 0.05, 0.04, 0.04, 0.05),
#'   time = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
essurvdiff <- function(estimate = NULL,
                              lower = NULL,
                              upper = NULL,
                              se = NULL,
                              experimental_estimate = NULL,
                              comparator_estimate = NULL,
                              experimental_se = NULL,
                              comparator_se = NULL,
                              covariance = 0,
                              time,
                              study = NULL,
                              level = 0.95,
                              direction = "experimental_vs_comparator",
                              outcome = "unspecified",
                              experimental = "experimental",
                              comparator = "comparator",
                              population = "all participants",
                              adjusted = NULL,
                              time_unit = "unspecified",
                              study_id = NULL,
                              comparison_id = NULL,
                              shared_control_id = NULL,
                              effect_id = NULL) {
  contrast <- msurv_resolve_arm_contrast(
    estimate, se, experimental_estimate, comparator_estimate,
    experimental_se, comparator_se, covariance,
    lower_bound = 0, upper_bound = 1
  )
  estimate <- contrast$estimate
  se <- contrast$se
  n <- msurv_common_length(list(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    time = time,
    study = study
  ))

  time <- msurv_prepare_positive_numeric(time, n, "time", required = TRUE)

  dat <- msurv_standardize_raw_effect(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    study = study,
    level = level,
    estimate_name = "estimate",
    lower_bound = -1,
    upper_bound = 1,
    metadata = list(time = time)
  )
  dat$extraction_method <- if (is.null(experimental_estimate)) "reported_contrast" else "arm_level_delta"
  msurv_attach_contract(dat, direction, outcome, experimental, comparator,
    population, adjusted, time_unit, study_id, comparison_id,
    shared_control_id, effect_id
  )
}

#' Standardize Published Fixed-Time Survival Ratio Inputs
#'
#' Converts fixed-time survival ratios into standardized meta-analytic inputs on
#' the log-ratio scale.
#'
#' @param ratio Fixed-time survival ratio on the natural scale.
#' @param lower Lower confidence limit for `ratio`.
#' @param upper Upper confidence limit for `ratio`.
#' @param se Standard error for `log_ratio` (always on the log scale); `ratio` with `se` and no
#'   confidence limits is read as `log_ratio = log(ratio)`.
#' @param log_ratio Log fixed-time survival ratio.
#' @param time Fixed time point used to define the survival contrast.
#' @param study Optional study labels.
#' @param level Confidence level associated with `lower` and `upper`; a single
#'   value or one value per row.
#' @param experimental_estimate,comparator_estimate Optional arm-level survival
#'   probabilities used to construct the ratio.
#' @param experimental_se,comparator_se Standard errors of the arm estimates. An arm SE of 0
#'   (no events before the time point) is accepted as long as the contrast SE is
#'   positive.
#' @param covariance Optional covariance between the arm estimates.
#' @param direction Orientation of the supplied ratio.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `time`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `time`.
#' @examples
#' essurvratio(experimental_estimate = c(0.62, 0.58, 0.66, 0.60, 0.64),
#'   comparator_estimate = c(0.52, 0.51, 0.57, 0.55, 0.54),
#'   experimental_se = c(0.04, 0.05, 0.03, 0.04, 0.04),
#'   comparator_se = c(0.04, 0.05, 0.04, 0.04, 0.05),
#'   time = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
essurvratio <- function(ratio = NULL,
                               lower = NULL,
                               upper = NULL,
                               se = NULL,
                               log_ratio = NULL,
                               experimental_estimate = NULL,
                               comparator_estimate = NULL,
                               experimental_se = NULL,
                               comparator_se = NULL,
                               covariance = 0,
                               time,
                               study = NULL,
                               level = 0.95,
                               direction = "experimental_vs_comparator",
                               outcome = "unspecified",
                               experimental = "experimental",
                               comparator = "comparator",
                               population = "all participants",
                               adjusted = NULL,
                               time_unit = "unspecified",
                               study_id = NULL,
                               comparison_id = NULL,
                               shared_control_id = NULL,
                               effect_id = NULL) {
  if (!is.null(experimental_estimate) && !is.null(log_ratio)) {
    stop("Supply either arm-level estimates or `log_ratio`, not both.", call. = FALSE)
  }
  contrast <- msurv_resolve_arm_contrast(
    ratio, se, experimental_estimate, comparator_estimate,
    experimental_se, comparator_se, covariance, ratio = TRUE,
    lower_bound = 0, upper_bound = 1
  )
  ratio <- contrast$estimate
  se <- contrast$se
  # The arm path gives the log ratio directly; dropping `ratio` avoids a spurious "ignored input" warning.
  if (!is.null(contrast$log_estimate)) {
    log_ratio <- contrast$log_estimate
    ratio <- NULL
  }
  n <- msurv_common_length(list(
    ratio = ratio,
    lower = lower,
    upper = upper,
    se = se,
    log_ratio = log_ratio,
    time = time,
    study = study
  ))

  time <- msurv_prepare_positive_numeric(time, n, "time", required = TRUE)

  dat <- msurv_standardize_log_ratio(
    ratio = ratio,
    lower = lower,
    upper = upper,
    se = se,
    log_ratio = log_ratio,
    study = study,
    level = level,
    ratio_name = "ratio",
    log_name = "log_ratio",
    metadata = list(time = time)
  )
  dat$extraction_method <- if (is.null(experimental_estimate)) "reported_contrast" else "arm_level_delta"
  msurv_attach_contract(dat, direction, outcome, experimental, comparator,
    population, adjusted, time_unit, study_id, comparison_id,
    shared_control_id, effect_id
  )
}

msurv_finalize_fit <- function(fit,
                               measure,
                               subclass,
                               natural_scale,
                               transform,
                               metadata = list(),
                               notes = character(),
                               warnings = character()) {
  fit$measure <- measure
  fit$natural_scale <- natural_scale
  fit$transform <- transform
  fit$metadata <- metadata
  fit$notes <- notes
  fit$warnings <- warnings
  class(fit) <- unique(c(subclass, "metasurv"))
  fit
}

#' Meta-Analysis of Hazard Ratios
#'
#' Fits a survival-native meta-analysis to published hazard-ratio summaries.
#'
#' @details Like the generic [metasurv()], this wrapper defaults to
#' `hakn = TRUE`: a Hartung-Knapp interval on `k - 1` df, with the variance
#' factor truncated below at 1 (`adhochakn = TRUE`).
#' `metafor::rma(test = "knha")` and `meta::metagen(method.random.ci = "HK")`
#' do not truncate; use `adhochakn = FALSE` to match them. The prediction
#' interval uses `t(k - 2)` and the conventional SE by default (Higgins et al.
#' 2009); `adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`
#' reproduces `predict()` on `metafor::rma(test = "knha")`. See the Details of
#' [metasurv()].
#'
#' @param level Confidence level for the pooled intervals.
#' @param ci_level Confidence level of the published study-level
#'   intervals in `lower` and `upper` (usually 0.95). It is kept separate
#'   from `level` so that a 90% pooled interval does not change how the
#'   published 95% intervals are converted to standard errors.
#' @inheritParams eshr
#' @inheritParams metasurv
#'
#' @return A fitted `metahr` object.
#' @param allow_incompatible Allow known incompatible estimand metadata with a
#'   warning. This does not make the effects scientifically comparable.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. The resulting independent-effects standard errors are not valid.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival",
#'   experimental = "active", comparator = "control",
#'   population = "intention-to-treat", adjusted = FALSE)
#' fit
#' summary(fit)
#' predict(fit, transf = TRUE)
#' @export
metahr <- function(hr = NULL,
                        lower = NULL,
                        upper = NULL,
                        se = NULL,
                        log_hr = NULL,
                        oe = NULL,
                        v = NULL,
                        logrank_z = NULL,
                        p_value = NULL,
                        events = NULL,
                        allocation_ratio = 1,
                        logrank_sign = NULL,
                        direction = "experimental_vs_comparator",
                        study = NULL,
                        outcome = "unspecified",
                        experimental = "experimental",
                        comparator = "comparator",
                        population = "all participants",
                        adjusted = NULL,
                        study_id = NULL,
                        comparison_id = NULL,
                        shared_control_id = NULL,
                        effect_id = NULL,
                        model = c("random", "fixed", "both"),
                        methodtau = c("REML", "PM", "DL"),
                        hakn = TRUE,
                        adhochakn = TRUE,
                        prediction = c("auto", "always", "never"),
                        predictiondf = c("k-2", "k-1"),
                        predictionse = c("conventional", "hakn"),
                        level = 0.95,
                        ci_level = 0.95,
                        allow_incompatible = FALSE,
                        allow_dependent = FALSE,
                        method_tau = NULL,
                        adhoc_hakn = NULL) {
  methodtau <- msurv_deprecated_arg(methodtau, method_tau, "methodtau", "method_tau")
  adhochakn <- msurv_deprecated_arg(adhochakn, adhoc_hakn, "adhochakn", "adhoc_hakn")
  dat <- eshr(
    hr = hr,
    lower = lower,
    upper = upper,
    se = se,
    log_hr = log_hr,
    oe = oe,
    v = v,
    logrank_z = logrank_z,
    p_value = p_value,
    events = events,
    allocation_ratio = allocation_ratio,
    logrank_sign = logrank_sign,
    direction = direction,
    study = study,
    level = ci_level,
    outcome = outcome,
    experimental = experimental,
    comparator = comparator,
    population = population,
    adjusted = adjusted,
    study_id = study_id,
    comparison_id = comparison_id,
    shared_control_id = shared_control_id,
    effect_id = effect_id
  )

  warnings <- msurv_check_estimand_contract(
    dat, c("outcome", "population", "adjusted"),
    allow_incompatible, allow_dependent
  )

  metasurv(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "Hazard ratio",
    model = model,
    methodtau = methodtau,
    hakn = hakn,
    adhochakn = adhochakn,
    prediction = prediction,
    predictiondf = predictiondf,
    predictionse = predictionse,
    level = level,
    analysis_scale = "log(HR)",
    natural_scale = "hazard ratio",
    transform = "exp",
    subclass = "metahr",
    input_data = dat,
    metadata = list(ph_assumption_note = "Hazard-ratio synthesis assumes a meaningful proportional-hazards contrast; aggregate HRs alone do not diagnose non-proportional hazards."),
    notes = "Hazard-ratio synthesis is reported on the natural HR scale but fitted on the log(HR) scale.",
    warnings = warnings
  )
}

#' Meta-Analysis of RMST Differences
#'
#' Fits a meta-analysis to restricted mean survival time differences.
#'
#' @details Like the generic [metasurv()], this wrapper defaults to
#' `hakn = TRUE`: a Hartung-Knapp interval on `k - 1` df, with the variance
#' factor truncated below at 1 (`adhochakn = TRUE`).
#' `metafor::rma(test = "knha")` and `meta::metagen(method.random.ci = "HK")`
#' do not truncate; use `adhochakn = FALSE` to match them. The prediction
#' interval uses `t(k - 2)` and the conventional SE by default (Higgins et al.
#' 2009); `adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`
#' reproduces `predict()` on `metafor::rma(test = "knha")`. See the Details of
#' [metasurv()].
#'
#' @param level Confidence level for the pooled intervals.
#' @param ci_level Confidence level of the published study-level
#'   intervals in `lower` and `upper` (usually 0.95). It is kept separate
#'   from `level` so that a 90% pooled interval does not change how the
#'   published 95% intervals are converted to standard errors.
#' @inheritParams esrmstdiff
#' @inheritParams metasurv
#' @param allow_incompatible Logical; if `FALSE`, incompatible RMST truncation
#'   times stop with an error. If `TRUE`, a warning is issued and the model is
#'   fit anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metarmstdiff` object.
#' @examples
#' metarmstdiff(experimental_estimate = c(18.2, 17.1, 19.0, 18.4, 17.8),
#'   comparator_estimate = c(16.0, 15.8, 16.9, 16.5, 16.2),
#'   experimental_se = c(0.8, 0.9, 0.7, 0.8, 0.9),
#'   comparator_se = c(0.7, 0.8, 0.8, 0.7, 0.8),
#'   tau = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
metarmstdiff <- function(estimate = NULL,
                               lower = NULL,
                               upper = NULL,
                               se = NULL,
                               experimental_estimate = NULL,
                               comparator_estimate = NULL,
                               experimental_se = NULL,
                               comparator_se = NULL,
                               covariance = 0,
                               tau = NULL,
                               study = NULL,
                               direction = "experimental_vs_comparator",
                               outcome = "unspecified",
                               experimental = "experimental",
                               comparator = "comparator",
                               population = "all participants",
                               adjusted = NULL,
                               time_unit = "unspecified",
                               study_id = NULL,
                               comparison_id = NULL,
                               shared_control_id = NULL,
                               effect_id = NULL,
                               model = c("random", "fixed", "both"),
                               methodtau = c("REML", "PM", "DL"),
                               hakn = TRUE,
                               adhochakn = TRUE,
                               prediction = c("auto", "always", "never"),
                               predictiondf = c("k-2", "k-1"),
                               predictionse = c("conventional", "hakn"),
                               level = 0.95,
                               ci_level = 0.95,
                               allow_incompatible = FALSE,
                               allow_dependent = FALSE,
                               method_tau = NULL,
                               adhoc_hakn = NULL) {
  methodtau <- msurv_deprecated_arg(methodtau, method_tau, "methodtau", "method_tau")
  adhochakn <- msurv_deprecated_arg(adhochakn, adhoc_hakn, "adhochakn", "adhoc_hakn")
  dat <- esrmstdiff(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    experimental_estimate = experimental_estimate,
    comparator_estimate = comparator_estimate,
    experimental_se = experimental_se,
    comparator_se = comparator_se,
    covariance = covariance,
    tau = tau,
    study = study,
    level = ci_level,
    direction = direction, outcome = outcome, experimental = experimental,
    comparator = comparator, population = population, adjusted = adjusted,
    time_unit = time_unit, study_id = study_id, comparison_id = comparison_id,
    shared_control_id = shared_control_id, effect_id = effect_id
  )

  warnings <- msurv_check_equal_metadata(
    dat$tau,
    arg = "tau",
    label = "RMST truncation times",
    allow_incompatible = allow_incompatible,
    missing_policy = "warn"
  )
  warnings <- c(warnings, msurv_check_estimand_contract(
    dat, c("outcome", "population", "adjusted", "time_unit"),
    allow_incompatible, allow_dependent
  ))

  metasurv(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "RMST difference",
    model = model,
    methodtau = methodtau,
    hakn = hakn,
    adhochakn = adhochakn,
    prediction = prediction,
    predictiondf = predictiondf,
    predictionse = predictionse,
    level = level,
    analysis_scale = "RMST difference",
    natural_scale = "RMST difference",
    transform = "identity",
    subclass = "metarmstdiff",
    input_data = dat,
    metadata = list(tau = msurv_unique_non_missing(dat$tau)),
    warnings = warnings
  )
}

#' Meta-Analysis of RMST Ratios
#'
#' Fits a meta-analysis to restricted mean survival time ratios.
#'
#' @details Like the generic [metasurv()], this wrapper defaults to
#' `hakn = TRUE`: a Hartung-Knapp interval on `k - 1` df, with the variance
#' factor truncated below at 1 (`adhochakn = TRUE`).
#' `metafor::rma(test = "knha")` and `meta::metagen(method.random.ci = "HK")`
#' do not truncate; use `adhochakn = FALSE` to match them. The prediction
#' interval uses `t(k - 2)` and the conventional SE by default (Higgins et al.
#' 2009); `adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`
#' reproduces `predict()` on `metafor::rma(test = "knha")`. See the Details of
#' [metasurv()].
#'
#' @param level Confidence level for the pooled intervals.
#' @param ci_level Confidence level of the published study-level
#'   intervals in `lower` and `upper` (usually 0.95). It is kept separate
#'   from `level` so that a 90% pooled interval does not change how the
#'   published 95% intervals are converted to standard errors.
#' @inheritParams esrmstratio
#' @inheritParams metasurv
#' @param allow_incompatible Logical; if `FALSE`, incompatible RMST truncation
#'   times stop with an error. If `TRUE`, a warning is issued and the model is
#'   fit anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metarmstratio` object.
#' @examples
#' metarmstratio(experimental_estimate = c(18.2, 17.1, 19.0, 18.4, 17.8),
#'   comparator_estimate = c(16.0, 15.8, 16.9, 16.5, 16.2),
#'   experimental_se = c(0.8, 0.9, 0.7, 0.8, 0.9),
#'   comparator_se = c(0.7, 0.8, 0.8, 0.7, 0.8),
#'   tau = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
metarmstratio <- function(ratio = NULL,
                                lower = NULL,
                                upper = NULL,
                                se = NULL,
                                log_ratio = NULL,
                                experimental_estimate = NULL,
                                comparator_estimate = NULL,
                                experimental_se = NULL,
                                comparator_se = NULL,
                                covariance = 0,
                                tau = NULL,
                                study = NULL,
                                direction = "experimental_vs_comparator",
                                outcome = "unspecified",
                                experimental = "experimental",
                                comparator = "comparator",
                                population = "all participants",
                                adjusted = NULL,
                                time_unit = "unspecified",
                                study_id = NULL,
                                comparison_id = NULL,
                                shared_control_id = NULL,
                                effect_id = NULL,
                                model = c("random", "fixed", "both"),
                                methodtau = c("REML", "PM", "DL"),
                                hakn = TRUE,
                                adhochakn = TRUE,
                                prediction = c("auto", "always", "never"),
                                predictiondf = c("k-2", "k-1"),
                                predictionse = c("conventional", "hakn"),
                                level = 0.95,
                                ci_level = 0.95,
                                allow_incompatible = FALSE,
                                allow_dependent = FALSE,
                                method_tau = NULL,
                                adhoc_hakn = NULL) {
  methodtau <- msurv_deprecated_arg(methodtau, method_tau, "methodtau", "method_tau")
  adhochakn <- msurv_deprecated_arg(adhochakn, adhoc_hakn, "adhochakn", "adhoc_hakn")
  dat <- esrmstratio(
    ratio = ratio,
    lower = lower,
    upper = upper,
    se = se,
    log_ratio = log_ratio,
    experimental_estimate = experimental_estimate,
    comparator_estimate = comparator_estimate,
    experimental_se = experimental_se,
    comparator_se = comparator_se,
    covariance = covariance,
    tau = tau,
    study = study,
    level = ci_level,
    direction = direction, outcome = outcome, experimental = experimental,
    comparator = comparator, population = population, adjusted = adjusted,
    time_unit = time_unit, study_id = study_id, comparison_id = comparison_id,
    shared_control_id = shared_control_id, effect_id = effect_id
  )
  warnings <- msurv_check_equal_metadata(
    dat$tau,
    arg = "tau",
    label = "RMST truncation times",
    allow_incompatible = allow_incompatible,
    missing_policy = "warn"
  )
  warnings <- c(warnings, msurv_check_estimand_contract(
    dat, c("outcome", "population", "adjusted", "time_unit"),
    allow_incompatible, allow_dependent
  ))

  metasurv(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "RMST ratio",
    model = model,
    methodtau = methodtau,
    hakn = hakn,
    adhochakn = adhochakn,
    prediction = prediction,
    predictiondf = predictiondf,
    predictionse = predictionse,
    level = level,
    analysis_scale = "log(RMST ratio)",
    natural_scale = "RMST ratio",
    transform = "exp",
    subclass = "metarmstratio",
    input_data = dat,
    metadata = list(tau = msurv_unique_non_missing(dat$tau)),
    warnings = warnings
  )
}

#' Meta-Analysis of Fixed-Time Survival Differences
#'
#' Fits a meta-analysis to fixed-time survival differences.
#'
#' @details Like the generic [metasurv()], this wrapper defaults to
#' `hakn = TRUE`: a Hartung-Knapp interval on `k - 1` df, with the variance
#' factor truncated below at 1 (`adhochakn = TRUE`).
#' `metafor::rma(test = "knha")` and `meta::metagen(method.random.ci = "HK")`
#' do not truncate; use `adhochakn = FALSE` to match them. The prediction
#' interval uses `t(k - 2)` and the conventional SE by default (Higgins et al.
#' 2009); `adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`
#' reproduces `predict()` on `metafor::rma(test = "knha")`. See the Details of
#' [metasurv()].
#'
#' @param level Confidence level for the pooled intervals.
#' @param ci_level Confidence level of the published study-level
#'   intervals in `lower` and `upper` (usually 0.95). It is kept separate
#'   from `level` so that a 90% pooled interval does not change how the
#'   published 95% intervals are converted to standard errors.
#' @inheritParams essurvdiff
#' @inheritParams metasurv
#' @param allow_incompatible Logical; if `FALSE`, incompatible fixed time points
#'   stop with an error. If `TRUE`, a warning is issued and the model is fit
#'   anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metasurvdiff` object.
#' @examples
#' metasurvdiff(experimental_estimate = c(0.62, 0.58, 0.66, 0.60, 0.64),
#'   comparator_estimate = c(0.52, 0.51, 0.57, 0.55, 0.54),
#'   experimental_se = c(0.04, 0.05, 0.03, 0.04, 0.04),
#'   comparator_se = c(0.04, 0.05, 0.04, 0.04, 0.05),
#'   time = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
metasurvdiff <- function(estimate = NULL,
                              lower = NULL,
                              upper = NULL,
                              se = NULL,
                              experimental_estimate = NULL,
                              comparator_estimate = NULL,
                              experimental_se = NULL,
                              comparator_se = NULL,
                              covariance = 0,
                              time,
                              study = NULL,
                              direction = "experimental_vs_comparator",
                              outcome = "unspecified",
                              experimental = "experimental",
                              comparator = "comparator",
                              population = "all participants",
                              adjusted = NULL,
                              time_unit = "unspecified",
                              study_id = NULL,
                              comparison_id = NULL,
                              shared_control_id = NULL,
                              effect_id = NULL,
                              model = c("random", "fixed", "both"),
                              methodtau = c("REML", "PM", "DL"),
                              hakn = TRUE,
                              adhochakn = TRUE,
                              prediction = c("auto", "always", "never"),
                              predictiondf = c("k-2", "k-1"),
                              predictionse = c("conventional", "hakn"),
                              level = 0.95,
                              ci_level = 0.95,
                              allow_incompatible = FALSE,
                              allow_dependent = FALSE,
                              method_tau = NULL,
                              adhoc_hakn = NULL) {
  methodtau <- msurv_deprecated_arg(methodtau, method_tau, "methodtau", "method_tau")
  adhochakn <- msurv_deprecated_arg(adhochakn, adhoc_hakn, "adhochakn", "adhoc_hakn")
  dat <- essurvdiff(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    experimental_estimate = experimental_estimate,
    comparator_estimate = comparator_estimate,
    experimental_se = experimental_se,
    comparator_se = comparator_se,
    covariance = covariance,
    time = time,
    study = study,
    level = ci_level,
    direction = direction, outcome = outcome, experimental = experimental,
    comparator = comparator, population = population, adjusted = adjusted,
    time_unit = time_unit, study_id = study_id, comparison_id = comparison_id,
    shared_control_id = shared_control_id, effect_id = effect_id
  )

  warnings <- msurv_check_equal_metadata(
    dat$time,
    arg = "time",
    label = "Fixed-time survival time points",
    allow_incompatible = allow_incompatible,
    missing_policy = "error"
  )
  warnings <- c(warnings, msurv_check_estimand_contract(
    dat, c("outcome", "population", "adjusted", "time_unit"),
    allow_incompatible, allow_dependent
  ))

  metasurv(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "Fixed-time survival difference",
    model = model,
    methodtau = methodtau,
    hakn = hakn,
    adhochakn = adhochakn,
    prediction = prediction,
    predictiondf = predictiondf,
    predictionse = predictionse,
    level = level,
    analysis_scale = "Survival difference",
    natural_scale = "survival difference",
    transform = "identity",
    subclass = "metasurvdiff",
    input_data = dat,
    metadata = list(time = msurv_unique_non_missing(dat$time)),
    warnings = warnings
  )
}

#' Meta-Analysis of Fixed-Time Survival Ratios
#'
#' Fits a meta-analysis to fixed-time survival ratios.
#'
#' @details Like the generic [metasurv()], this wrapper defaults to
#' `hakn = TRUE`: a Hartung-Knapp interval on `k - 1` df, with the variance
#' factor truncated below at 1 (`adhochakn = TRUE`).
#' `metafor::rma(test = "knha")` and `meta::metagen(method.random.ci = "HK")`
#' do not truncate; use `adhochakn = FALSE` to match them. The prediction
#' interval uses `t(k - 2)` and the conventional SE by default (Higgins et al.
#' 2009); `adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`
#' reproduces `predict()` on `metafor::rma(test = "knha")`. See the Details of
#' [metasurv()].
#'
#' @param level Confidence level for the pooled intervals.
#' @param ci_level Confidence level of the published study-level
#'   intervals in `lower` and `upper` (usually 0.95). It is kept separate
#'   from `level` so that a 90% pooled interval does not change how the
#'   published 95% intervals are converted to standard errors.
#' @inheritParams essurvratio
#' @inheritParams metasurv
#' @param allow_incompatible Logical; if `FALSE`, incompatible fixed time points
#'   stop with an error. If `TRUE`, a warning is issued and the model is fit
#'   anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metasurvratio` object.
#' @examples
#' metasurvratio(experimental_estimate = c(0.62, 0.58, 0.66, 0.60, 0.64),
#'   comparator_estimate = c(0.52, 0.51, 0.57, 0.55, 0.54),
#'   experimental_se = c(0.04, 0.05, 0.03, 0.04, 0.04),
#'   comparator_se = c(0.04, 0.05, 0.04, 0.04, 0.05),
#'   time = 24, time_unit = "months", study = paste("Trial", 1:5))
#' @export
metasurvratio <- function(ratio = NULL,
                               lower = NULL,
                               upper = NULL,
                               se = NULL,
                               log_ratio = NULL,
                               experimental_estimate = NULL,
                               comparator_estimate = NULL,
                               experimental_se = NULL,
                               comparator_se = NULL,
                               covariance = 0,
                               time,
                               study = NULL,
                               direction = "experimental_vs_comparator",
                               outcome = "unspecified",
                               experimental = "experimental",
                               comparator = "comparator",
                               population = "all participants",
                               adjusted = NULL,
                               time_unit = "unspecified",
                               study_id = NULL,
                               comparison_id = NULL,
                               shared_control_id = NULL,
                               effect_id = NULL,
                               model = c("random", "fixed", "both"),
                               methodtau = c("REML", "PM", "DL"),
                               hakn = TRUE,
                               adhochakn = TRUE,
                               prediction = c("auto", "always", "never"),
                               predictiondf = c("k-2", "k-1"),
                               predictionse = c("conventional", "hakn"),
                               level = 0.95,
                               ci_level = 0.95,
                               allow_incompatible = FALSE,
                               allow_dependent = FALSE,
                               method_tau = NULL,
                               adhoc_hakn = NULL) {
  methodtau <- msurv_deprecated_arg(methodtau, method_tau, "methodtau", "method_tau")
  adhochakn <- msurv_deprecated_arg(adhochakn, adhoc_hakn, "adhochakn", "adhoc_hakn")
  dat <- essurvratio(
    ratio = ratio,
    lower = lower,
    upper = upper,
    se = se,
    log_ratio = log_ratio,
    experimental_estimate = experimental_estimate,
    comparator_estimate = comparator_estimate,
    experimental_se = experimental_se,
    comparator_se = comparator_se,
    covariance = covariance,
    time = time,
    study = study,
    level = ci_level,
    direction = direction, outcome = outcome, experimental = experimental,
    comparator = comparator, population = population, adjusted = adjusted,
    time_unit = time_unit, study_id = study_id, comparison_id = comparison_id,
    shared_control_id = shared_control_id, effect_id = effect_id
  )

  warnings <- msurv_check_equal_metadata(
    dat$time,
    arg = "time",
    label = "Fixed-time survival time points",
    allow_incompatible = allow_incompatible,
    missing_policy = "error"
  )
  warnings <- c(warnings, msurv_check_estimand_contract(
    dat, c("outcome", "population", "adjusted", "time_unit"),
    allow_incompatible, allow_dependent
  ))

  metasurv(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "Fixed-time survival ratio",
    model = model,
    methodtau = methodtau,
    hakn = hakn,
    adhochakn = adhochakn,
    prediction = prediction,
    predictiondf = predictiondf,
    predictionse = predictionse,
    level = level,
    analysis_scale = "log(Survival ratio)",
    natural_scale = "survival ratio",
    transform = "exp",
    subclass = "metasurvratio",
    input_data = dat,
    metadata = list(time = msurv_unique_non_missing(dat$time)),
    warnings = warnings
  )
}
