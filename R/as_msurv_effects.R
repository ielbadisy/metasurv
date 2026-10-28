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
#' @param level Confidence level associated with `lower` and `upper`.
#' @param experimental_estimate,comparator_estimate Optional arm-level RMST
#'   estimates used to construct the contrast.
#' @param experimental_se,comparator_se Standard errors of the arm estimates.
#' @param covariance Optional covariance between the arm estimates; zero for
#'   independent randomized arms.
#' @param direction Orientation of the supplied contrast.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `tau`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `tau`.
#' @export
as_msurv_rmst_diff <- function(estimate = NULL,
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
#' @param se Standard error for `log_ratio`.
#' @param log_ratio Log RMST ratio.
#' @param tau Optional RMST truncation time for each study.
#' @param study Optional study labels.
#' @param level Confidence level associated with `lower` and `upper`.
#' @param experimental_estimate,comparator_estimate Optional arm-level RMST
#'   estimates used to construct the ratio.
#' @param experimental_se,comparator_se Standard errors of the arm estimates.
#' @param covariance Optional covariance between the arm estimates.
#' @param direction Orientation of the supplied ratio.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `tau`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `tau`.
#' @export
as_msurv_rmst_ratio <- function(ratio = NULL,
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
  if (!is.null(contrast$log_estimate)) log_ratio <- contrast$log_estimate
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
#' @param level Confidence level associated with `lower` and `upper`.
#' @param experimental_estimate,comparator_estimate Optional arm-level survival
#'   probabilities used to construct the contrast.
#' @param experimental_se,comparator_se Standard errors of the arm estimates.
#' @param covariance Optional covariance between the arm estimates.
#' @param direction Orientation of the supplied contrast.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `time`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `time`.
#' @export
as_msurv_survdiff <- function(estimate = NULL,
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
#' @param se Standard error for `log_ratio`.
#' @param log_ratio Log fixed-time survival ratio.
#' @param time Fixed time point used to define the survival contrast.
#' @param study Optional study labels.
#' @param level Confidence level associated with `lower` and `upper`.
#' @param experimental_estimate,comparator_estimate Optional arm-level survival
#'   probabilities used to construct the ratio.
#' @param experimental_se,comparator_se Standard errors of the arm estimates.
#' @param covariance Optional covariance between the arm estimates.
#' @param direction Orientation of the supplied ratio.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param time_unit Unit of `time`.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A data frame with `study`, `yi`, `sei`, `vi`, and `time`.
#' @export
as_msurv_survratio <- function(ratio = NULL,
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
  if (!is.null(contrast$log_estimate)) log_ratio <- contrast$log_estimate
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

#' Standardize Published Median Survival Difference Inputs
#'
#' Converts median survival time differences into standardized meta-analytic
#' inputs on the raw difference scale.
#'
#' @param estimate Median survival difference.
#' @param lower Lower confidence limit for `estimate`.
#' @param upper Upper confidence limit for `estimate`.
#' @param se Standard error for `estimate`.
#' @param study Optional study labels.
#' @param level Confidence level associated with `lower` and `upper`.
#'
#' @return A data frame with `study`, `yi`, `sei`, and `vi`.
#' @export
as_msurv_median <- function(estimate = NULL,
                            lower = NULL,
                            upper = NULL,
                            se = NULL,
                            study = NULL,
                            level = 0.95) {
  .Deprecated(msg = paste0(
    "Median-survival pooling is outside metasurv V1. Use ",
    "`metamedian::metamedian_survival()` for validated median methods."
  ))
  msurv_standardize_raw_effect(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    study = study,
    level = level,
    estimate_name = "estimate"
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
#' @inheritParams as_msurv_hr
#' @inheritParams msurv_meta
#'
#' @return A fitted `metasurv_hr` object.
#' @param allow_incompatible Allow known incompatible estimand metadata with a
#'   warning. This does not make the effects scientifically comparable.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. The resulting independent-effects standard errors are not valid.
#' @export
metasurv_hr <- function(hr = NULL,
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
                        method_tau = c("REML", "PM", "DL"),
                        hakn = TRUE,
                        adhoc_hakn = TRUE,
                        prediction = c("auto", "always", "never"),
                        level = 0.95,
                        allow_incompatible = FALSE,
                        allow_dependent = FALSE) {
  dat <- as_msurv_hr(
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
    level = level,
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

  msurv_meta(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "Hazard ratio",
    model = model,
    method_tau = method_tau,
    hakn = hakn,
    adhoc_hakn = adhoc_hakn,
    prediction = prediction,
    level = level,
    analysis_scale = "log(HR)",
    natural_scale = "hazard ratio",
    transform = "exp",
    subclass = "metasurv_hr",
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
#' @inheritParams as_msurv_rmst_diff
#' @inheritParams msurv_meta
#' @param allow_incompatible Logical; if `FALSE`, incompatible RMST truncation
#'   times stop with an error. If `TRUE`, a warning is issued and the model is
#'   fit anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metasurv_rmst_diff` object.
#' @export
metasurv_rmst_diff <- function(estimate = NULL,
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
                               method_tau = c("REML", "PM", "DL"),
                               hakn = TRUE,
                               adhoc_hakn = TRUE,
                               prediction = c("auto", "always", "never"),
                               level = 0.95,
                               allow_incompatible = FALSE,
                               allow_dependent = FALSE) {
  dat <- as_msurv_rmst_diff(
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
    level = level,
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

  msurv_meta(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "RMST difference",
    model = model,
    method_tau = method_tau,
    hakn = hakn,
    adhoc_hakn = adhoc_hakn,
    prediction = prediction,
    level = level,
    analysis_scale = "RMST difference",
    natural_scale = "RMST difference",
    transform = "identity",
    subclass = "metasurv_rmst_diff",
    input_data = dat,
    metadata = list(tau = msurv_unique_non_missing(dat$tau)),
    warnings = warnings
  )
}

#' Meta-Analysis of RMST Ratios
#'
#' Fits a meta-analysis to restricted mean survival time ratios.
#'
#' @inheritParams as_msurv_rmst_ratio
#' @inheritParams msurv_meta
#' @param allow_incompatible Logical; if `FALSE`, incompatible RMST truncation
#'   times stop with an error. If `TRUE`, a warning is issued and the model is
#'   fit anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metasurv_rmst_ratio` object.
#' @export
metasurv_rmst_ratio <- function(ratio = NULL,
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
                                method_tau = c("REML", "PM", "DL"),
                                hakn = TRUE,
                                adhoc_hakn = TRUE,
                                prediction = c("auto", "always", "never"),
                                level = 0.95,
                                allow_incompatible = FALSE,
                                allow_dependent = FALSE) {
  dat <- as_msurv_rmst_ratio(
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
    level = level,
    direction = direction, outcome = outcome, experimental = experimental,
    comparator = comparator, population = population, adjusted = adjusted,
    time_unit = time_unit, study_id = study_id, comparison_id = comparison_id,
    shared_control_id = shared_control_id, effect_id = effect_id
  )
  warnings <- c(warnings, msurv_check_estimand_contract(
    dat, c("outcome", "population", "adjusted", "time_unit"),
    allow_incompatible, allow_dependent
  ))

  warnings <- msurv_check_equal_metadata(
    dat$tau,
    arg = "tau",
    label = "RMST truncation times",
    allow_incompatible = allow_incompatible,
    missing_policy = "warn"
  )

  msurv_meta(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "RMST ratio",
    model = model,
    method_tau = method_tau,
    hakn = hakn,
    adhoc_hakn = adhoc_hakn,
    prediction = prediction,
    level = level,
    analysis_scale = "log(RMST ratio)",
    natural_scale = "RMST ratio",
    transform = "exp",
    subclass = "metasurv_rmst_ratio",
    input_data = dat,
    metadata = list(tau = msurv_unique_non_missing(dat$tau)),
    warnings = warnings
  )
}

#' Meta-Analysis of Fixed-Time Survival Differences
#'
#' Fits a meta-analysis to fixed-time survival differences.
#'
#' @inheritParams as_msurv_survdiff
#' @inheritParams msurv_meta
#' @param allow_incompatible Logical; if `FALSE`, incompatible fixed time points
#'   stop with an error. If `TRUE`, a warning is issued and the model is fit
#'   anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metasurv_survdiff` object.
#' @export
metasurv_survdiff <- function(estimate = NULL,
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
                              method_tau = c("REML", "PM", "DL"),
                              hakn = TRUE,
                              adhoc_hakn = TRUE,
                              prediction = c("auto", "always", "never"),
                              level = 0.95,
                              allow_incompatible = FALSE,
                              allow_dependent = FALSE) {
  dat <- as_msurv_survdiff(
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
    level = level,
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

  msurv_meta(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "Fixed-time survival difference",
    model = model,
    method_tau = method_tau,
    hakn = hakn,
    adhoc_hakn = adhoc_hakn,
    prediction = prediction,
    level = level,
    analysis_scale = "Survival difference",
    natural_scale = "survival difference",
    transform = "identity",
    subclass = "metasurv_survdiff",
    input_data = dat,
    metadata = list(time = msurv_unique_non_missing(dat$time)),
    warnings = warnings
  )
}

#' Meta-Analysis of Fixed-Time Survival Ratios
#'
#' Fits a meta-analysis to fixed-time survival ratios.
#'
#' @inheritParams as_msurv_survratio
#' @inheritParams msurv_meta
#' @param allow_incompatible Logical; if `FALSE`, incompatible fixed time points
#'   stop with an error. If `TRUE`, a warning is issued and the model is fit
#'   anyway.
#' @param allow_dependent Allow repeated studies or shared controls with a
#'   warning. Independent-effects inference is then not valid.
#'
#' @return A fitted `metasurv_survratio` object.
#' @export
metasurv_survratio <- function(ratio = NULL,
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
                               method_tau = c("REML", "PM", "DL"),
                               hakn = TRUE,
                               adhoc_hakn = TRUE,
                               prediction = c("auto", "always", "never"),
                               level = 0.95,
                               allow_incompatible = FALSE,
                               allow_dependent = FALSE) {
  dat <- as_msurv_survratio(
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
    level = level,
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

  msurv_meta(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "Fixed-time survival ratio",
    model = model,
    method_tau = method_tau,
    hakn = hakn,
    adhoc_hakn = adhoc_hakn,
    prediction = prediction,
    level = level,
    analysis_scale = "log(Survival ratio)",
    natural_scale = "survival ratio",
    transform = "exp",
    subclass = "metasurv_survratio",
    input_data = dat,
    metadata = list(time = msurv_unique_non_missing(dat$time)),
    warnings = warnings
  )
}

#' Meta-Analysis of Median Survival Differences
#'
#' Fits a meta-analysis to median survival time differences.
#'
#' @inheritParams as_msurv_median
#' @inheritParams msurv_meta
#'
#' @return A fitted `metasurv_median` object.
#' @export
metasurv_median <- function(estimate = NULL,
                            lower = NULL,
                            upper = NULL,
                            se = NULL,
                            study = NULL,
                            model = c("random", "fixed", "both"),
                            method_tau = c("REML", "PM", "DL"),
                            hakn = TRUE,
                            adhoc_hakn = TRUE,
                            prediction = c("auto", "always", "never"),
                            level = 0.95) {
  dat <- as_msurv_median(
    estimate = estimate,
    lower = lower,
    upper = upper,
    se = se,
    study = study,
    level = level
  )

  msurv_meta(
    yi = dat$yi,
    vi = dat$vi,
    study = dat$study,
    measure = "Median survival difference",
    model = model,
    method_tau = method_tau,
    hakn = hakn,
    adhoc_hakn = adhoc_hakn,
    prediction = prediction,
    level = level,
    analysis_scale = "Median survival difference",
    natural_scale = "median survival difference",
    transform = "identity",
    subclass = "metasurv_median",
    input_data = dat
  )
}
