msurv_assert_probability <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0 || x >= 1) {
    stop(sprintf("`%s` must be a single number strictly between 0 and 1.", arg),
      call. = FALSE
    )
  }
}

msurv_prepare_level <- function(level, n, arg = "level") {
  if (!is.numeric(level) || !length(level) || anyNA(level) ||
      any(level <= 0 | level >= 1)) {
    stop(sprintf("`%s` must contain numbers strictly between 0 and 1.", arg),
      call. = FALSE
    )
  }
  as.numeric(msurv_recycle_or_fail(level, n, arg))
}

msurv_ci_asymmetry_warning <- function(est, lower, upper, rows, scale_label) {
  a <- upper - est
  b <- est - lower
  asym <- abs(a - b) / (a + b)
  bad <- rows & is.finite(asym) & asym > 0.25
  if (any(bad)) {
    warning(sprintf(paste0(
      "Rows %s have confidence intervals that are clearly asymmetric on the %s ",
      "scale (half-widths differ by more than 25%%). The standard error is the ",
      "average of the two half-widths; check for a typo or an interval reported ",
      "on another scale."), paste(which(bad), collapse = ", "), scale_label),
      call. = FALSE
    )
  }
  invisible(bad)
}

msurv_ignored_input_warning <- function(rows, what) {
  if (any(rows)) {
    warning(sprintf(
      "Rows %s also supply %s, which were ignored; check that the inputs describe the same estimate.",
      paste(which(rows), collapse = ", "), what
    ), call. = FALSE)
  }
}

msurv_assert_choice <- function(x, choices, arg) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !x %in% choices) {
    stop(sprintf(
      "`%s` must be one of: %s.",
      arg,
      paste(sprintf("`%s`", choices), collapse = ", ")
    ), call. = FALSE)
  }
}

msurv_common_length <- function(args) {
  lengths <- vapply(args, length, integer(1))
  lengths <- lengths[lengths > 0L]

  if (!length(lengths)) {
    return(0L)
  }

  n <- max(lengths)

  if (any(!lengths %in% c(1L, n))) {
    stop("All non-NULL inputs must have the same length or length one.",
      call. = FALSE
    )
  }

  n
}

msurv_recycle_or_fail <- function(x, n, arg) {
  if (is.null(x)) {
    return(rep(NA, n))
  }

  if (length(x) == 1L) {
    return(rep(x, n))
  }

  if (length(x) != n) {
    stop(sprintf("`%s` must have length one or length %d.", arg, n),
      call. = FALSE
    )
  }

  x
}

msurv_prepare_study <- function(study, n) {
  study <- msurv_recycle_or_fail(study, n, "study")

  if (all(is.na(study))) {
    return(sprintf("Study %d", seq_len(n)))
  }

  study <- as.character(study)

  if (anyNA(study) || any(!nzchar(study))) {
    stop("`study` must be non-missing and non-empty when supplied.",
      call. = FALSE
    )
  }

  study
}

msurv_prepare_positive_numeric <- function(x, n, arg, required = FALSE) {
  x <- as.numeric(msurv_recycle_or_fail(x, n, arg))

  if (required && anyNA(x)) {
    stop(sprintf("`%s` is required for every row.", arg), call. = FALSE)
  }

  if (any(!is.na(x) & (!is.finite(x) | x <= 0))) {
    stop(sprintf("`%s` must contain finite positive values.", arg),
      call. = FALSE
    )
  }

  x
}

msurv_standardize_log_ratio <- function(ratio = NULL,
                                        lower = NULL,
                                        upper = NULL,
                                        se = NULL,
                                        log_ratio = NULL,
                                        study = NULL,
                                        level = 0.95,
                                        ratio_name = "ratio",
                                        log_name = "log_ratio",
                                        metadata = list()) {
  n <- msurv_common_length(c(
    list(
      ratio = ratio,
      lower = lower,
      upper = upper,
      se = se,
      log_ratio = log_ratio,
      study = study
    ),
    metadata
  ))

  if (!n) {
    stop("At least one input vector must be supplied.", call. = FALSE)
  }

  ratio <- as.numeric(msurv_recycle_or_fail(ratio, n, ratio_name))
  lower <- as.numeric(msurv_recycle_or_fail(lower, n, "lower"))
  upper <- as.numeric(msurv_recycle_or_fail(upper, n, "upper"))
  se <- as.numeric(msurv_recycle_or_fail(se, n, "se"))
  log_ratio <- as.numeric(msurv_recycle_or_fail(log_ratio, n, log_name))
  study <- msurv_prepare_study(study, n)
  level <- msurv_prepare_level(level, n)
  # a natural-scale ratio with the SE of its log (no CI) is the direct input in disguise
  rs <- !is.na(ratio) & !is.na(se) & is.na(log_ratio) & is.na(lower) & is.na(upper)
  log_ratio[rs] <- log(ratio[rs]); ratio[rs] <- NA

  metadata_out <- lapply(names(metadata), function(name) {
    metadata[[name]]
  })
  names(metadata_out) <- names(metadata)

  direct_complete <- !is.na(log_ratio) & !is.na(se)
  ci_complete <- !is.na(ratio) & !is.na(lower) & !is.na(upper)

  direct_partial <- xor(!is.na(log_ratio), !is.na(se))
  ci_count <- (!is.na(ratio)) + (!is.na(lower)) + (!is.na(upper))
  ci_partial <- ci_count > 0L & ci_count < 3L

  invalid_direct <- !direct_complete & direct_partial
  invalid_ci <- !direct_complete & ci_partial
  missing_row <- !direct_complete & !ci_complete
  msurv_ignored_input_warning(
    direct_complete & ci_count > 0L,
    sprintf("`%s`, `lower` or `upper` next to a complete (`%s`, `se`) input", ratio_name, log_name)
  )

  if (any(invalid_direct)) {
    stop(sprintf(
      "Rows %s supply only part of the direct input; each direct row needs both `%s` and `se`.",
      paste(which(invalid_direct), collapse = ", "),
      log_name
    ), call. = FALSE)
  }

  if (any(invalid_ci)) {
    stop(sprintf(
      "Rows %s supply only part of the confidence interval input; each CI row needs `%s`, `lower`, and `upper`.",
      paste(which(invalid_ci), collapse = ", "),
      ratio_name
    ), call. = FALSE)
  }

  if (any(missing_row)) {
    stop(sprintf(
      "Rows %s do not contain a complete ratio input. Supply either (`%s`, `se`) or (`%s`, `lower`, `upper`).",
      paste(which(missing_row), collapse = ", "),
      log_name,
      ratio_name
    ), call. = FALSE)
  }

  yi <- numeric(n)
  sei <- numeric(n)

  if (any(direct_complete)) {
    bad_log <- direct_complete & !is.finite(log_ratio)
    bad_se <- direct_complete & (!is.finite(se) | se <= 0)

    if (any(bad_log)) {
      stop(sprintf("Rows %s have non-finite `%s` values.",
        paste(which(bad_log), collapse = ", "),
        log_name
      ), call. = FALSE)
    }

    if (any(bad_se)) {
      stop(sprintf(
        "Rows %s have invalid `se` values; `se` must be finite and positive.",
        paste(which(bad_se), collapse = ", ")
      ), call. = FALSE)
    }

    yi[direct_complete] <- log_ratio[direct_complete]
    sei[direct_complete] <- se[direct_complete]
  }

  if (any(!direct_complete)) {
    ci_rows <- !direct_complete
    bad_ratio <- ci_rows & (
      !is.finite(ratio) | !is.finite(lower) | !is.finite(upper) |
        ratio <= 0 | lower <= 0 | upper <= 0
    )
    bad_order <- ci_rows & !(lower <= ratio & ratio <= upper & lower < upper)

    if (any(bad_ratio)) {
      stop(sprintf(
        "Rows %s have invalid ratio inputs; `%s`, `lower`, and `upper` must be finite and strictly positive.",
        paste(which(bad_ratio), collapse = ", "),
        ratio_name
      ), call. = FALSE)
    }

    if (any(bad_order)) {
      stop(sprintf(
        "Rows %s have incoherent confidence intervals; each row must satisfy `lower <= %s <= upper` with `lower < upper`.",
        paste(which(bad_order), collapse = ", "),
        ratio_name
      ), call. = FALSE)
    }

    zcrit <- stats::qnorm((1 + level[ci_rows]) / 2)
    yi[ci_rows] <- log(ratio[ci_rows])
    sei[ci_rows] <- (log(upper[ci_rows]) - log(lower[ci_rows])) / (2 * zcrit)
    msurv_ci_asymmetry_warning(log(ratio), log(lower), log(upper), ci_rows, "log")
  }

  out <- data.frame(
    study = study,
    yi = yi,
    sei = sei,
    vi = sei^2,
    stringsAsFactors = FALSE
  )

  for (name in names(metadata_out)) {
    out[[name]] <- metadata_out[[name]]
  }

  rownames(out) <- NULL
  out
}

msurv_standardize_raw_effect <- function(estimate = NULL,
                                         lower = NULL,
                                         upper = NULL,
                                         se = NULL,
                                         study = NULL,
                                         level = 0.95,
                                         estimate_name = "estimate",
                                         lower_bound = NULL,
                                         upper_bound = NULL,
                                         metadata = list()) {
  n <- msurv_common_length(c(
    list(
      estimate = estimate,
      lower = lower,
      upper = upper,
      se = se,
      study = study
    ),
    metadata
  ))

  if (!n) {
    stop("At least one input vector must be supplied.", call. = FALSE)
  }

  estimate <- as.numeric(msurv_recycle_or_fail(estimate, n, estimate_name))
  lower <- as.numeric(msurv_recycle_or_fail(lower, n, "lower"))
  upper <- as.numeric(msurv_recycle_or_fail(upper, n, "upper"))
  se <- as.numeric(msurv_recycle_or_fail(se, n, "se"))
  study <- msurv_prepare_study(study, n)
  level <- msurv_prepare_level(level, n)

  metadata_out <- lapply(names(metadata), function(name) {
    metadata[[name]]
  })
  names(metadata_out) <- names(metadata)

  direct_complete <- !is.na(estimate) & !is.na(se)
  msurv_ignored_input_warning(
    direct_complete & (!is.na(lower) | !is.na(upper)),
    "`lower` or `upper` next to a complete (estimate, `se`) input"
  )
  ci_complete <- !is.na(estimate) & !is.na(lower) & !is.na(upper)
  invalid_direct <- is.na(estimate) & !is.na(se)
  ci_count <- (!is.na(estimate)) + (!is.na(lower)) + (!is.na(upper))
  invalid_ci <- !direct_complete & ci_count > 0L & ci_count < 3L
  missing_row <- !direct_complete & !ci_complete

  if (any(invalid_direct)) {
    stop(sprintf(
      "Rows %s supply only part of the direct input; each direct row needs both `%s` and `se`.",
      paste(which(invalid_direct), collapse = ", "),
      estimate_name
    ), call. = FALSE)
  }

  if (any(invalid_ci)) {
    stop(sprintf(
      "Rows %s supply only part of the confidence interval input; each CI row needs `%s`, `lower`, and `upper`.",
      paste(which(invalid_ci), collapse = ", "),
      estimate_name
    ), call. = FALSE)
  }

  if (any(missing_row)) {
    stop(sprintf(
      "Rows %s do not contain a complete effect input. Supply either (`%s`, `se`) or (`%s`, `lower`, `upper`).",
      paste(which(missing_row), collapse = ", "),
      estimate_name,
      estimate_name
    ), call. = FALSE)
  }

  yi <- numeric(n)
  sei <- numeric(n)

  validate_bounds <- function(x, rows, arg) {
    if (!is.null(lower_bound) && any(rows & x < lower_bound, na.rm = TRUE)) {
      stop(sprintf(
        "Rows %s have `%s` values below the supported lower bound of %s.",
        paste(which(rows & x < lower_bound), collapse = ", "),
        arg,
        lower_bound
      ), call. = FALSE)
    }

    if (!is.null(upper_bound) && any(rows & x > upper_bound, na.rm = TRUE)) {
      stop(sprintf(
        "Rows %s have `%s` values above the supported upper bound of %s.",
        paste(which(rows & x > upper_bound), collapse = ", "),
        arg,
        upper_bound
      ), call. = FALSE)
    }
  }

  if (any(direct_complete)) {
    bad_estimate <- direct_complete & !is.finite(estimate)
    bad_se <- direct_complete & (!is.finite(se) | se <= 0)

    if (any(bad_estimate)) {
      stop(sprintf("Rows %s have non-finite `%s` values.",
        paste(which(bad_estimate), collapse = ", "),
        estimate_name
      ), call. = FALSE)
    }

    validate_bounds(estimate, direct_complete, estimate_name)

    if (any(bad_se)) {
      stop(sprintf(
        "Rows %s have invalid `se` values; `se` must be finite and positive.",
        paste(which(bad_se), collapse = ", ")
      ), call. = FALSE)
    }

    yi[direct_complete] <- estimate[direct_complete]
    sei[direct_complete] <- se[direct_complete]
  }

  if (any(!direct_complete)) {
    ci_rows <- !direct_complete
    bad_ci <- ci_rows & (!is.finite(estimate) | !is.finite(lower) | !is.finite(upper))
    bad_order <- ci_rows & !(lower <= estimate & estimate <= upper & lower < upper)

    if (any(bad_ci)) {
      stop(sprintf(
        "Rows %s have invalid confidence interval inputs; `%s`, `lower`, and `upper` must be finite.",
        paste(which(bad_ci), collapse = ", "),
        estimate_name
      ), call. = FALSE)
    }

    validate_bounds(estimate, ci_rows, estimate_name)
    # Wald limits of a bounded quantity may legitimately cross the bound,
    # so only the point estimate is range-checked.

    if (any(bad_order)) {
      stop(sprintf(
        "Rows %s have incoherent confidence intervals; each row must satisfy `lower <= %s <= upper` with `lower < upper`.",
        paste(which(bad_order), collapse = ", "),
        estimate_name
      ), call. = FALSE)
    }

    zcrit <- stats::qnorm((1 + level[ci_rows]) / 2)
    yi[ci_rows] <- estimate[ci_rows]
    sei[ci_rows] <- (upper[ci_rows] - lower[ci_rows]) / (2 * zcrit)
    msurv_ci_asymmetry_warning(estimate, lower, upper, ci_rows, "analysis")
  }

  out <- data.frame(
    study = study,
    yi = yi,
    sei = sei,
    vi = sei^2,
    stringsAsFactors = FALSE
  )

  for (name in names(metadata_out)) {
    out[[name]] <- metadata_out[[name]]
  }

  rownames(out) <- NULL
  out
}

msurv_unique_non_missing <- function(x) {
  unique(x[!is.na(x)])
}

msurv_prepare_character <- function(x, n, arg, default = "unspecified") {
  if (is.null(x)) {
    return(rep(default, n))
  }

  x <- as.character(msurv_recycle_or_fail(x, n, arg))
  if (anyNA(x) || any(!nzchar(trimws(x)))) {
    stop(sprintf("`%s` must contain non-missing, non-empty values.", arg),
      call. = FALSE
    )
  }
  x
}

msurv_prepare_logical <- function(x, n, arg) {
  if (is.null(x)) {
    return(rep(NA, n))
  }
  x <- msurv_recycle_or_fail(x, n, arg)
  if (!is.logical(x) || anyNA(x)) {
    stop(sprintf("`%s` must contain non-missing logical values.", arg),
      call. = FALSE
    )
  }
  x
}

msurv_estimand_metadata <- function(n,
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
  study_id <- if (is.null(study_id)) sprintf("study-%d", seq_len(n)) else
    msurv_prepare_character(study_id, n, "study_id")
  comparison_id <- if (is.null(comparison_id)) sprintf("comparison-%d", seq_len(n)) else
    msurv_prepare_character(comparison_id, n, "comparison_id")
  effect_id <- if (is.null(effect_id)) sprintf("effect-%d", seq_len(n)) else
    msurv_prepare_character(effect_id, n, "effect_id")

  shared_control <- if (is.null(shared_control_id)) {
    rep(NA_character_, n)
  } else {
    as.character(msurv_recycle_or_fail(shared_control_id, n, "shared_control_id"))
  }
  if (any(!is.na(shared_control) & !nzchar(trimws(shared_control)))) {
    stop("`shared_control_id` values must be non-empty when supplied.", call. = FALSE)
  }

  data.frame(
    outcome = msurv_prepare_character(outcome, n, "outcome"),
    experimental = msurv_prepare_character(experimental, n, "experimental"),
    comparator = msurv_prepare_character(comparator, n, "comparator"),
    population = msurv_prepare_character(population, n, "population"),
    adjusted = msurv_prepare_logical(adjusted, n, "adjusted"),
    time_unit = msurv_prepare_character(time_unit, n, "time_unit"),
    study_id = study_id,
    comparison_id = comparison_id,
    shared_control_id = shared_control,
    effect_id = effect_id,
    stringsAsFactors = FALSE
  )
}

msurv_bind_metadata <- function(dat, metadata) {
  for (name in names(metadata)) {
    dat[[name]] <- metadata[[name]]
  }
  dat
}

msurv_resolve_arm_contrast <- function(estimate, se,
                                       experimental_estimate, comparator_estimate,
                                       experimental_se, comparator_se,
                                       covariance = 0,
                                       ratio = FALSE,
                                       lower_bound = NULL,
                                       upper_bound = NULL) {
  arm_input <- !is.null(experimental_estimate) || !is.null(comparator_estimate) ||
    !is.null(experimental_se) || !is.null(comparator_se)
  if (!arm_input) return(list(estimate = estimate, se = se, log_estimate = NULL))
  if (!is.null(estimate) || !is.null(se)) {
    stop("Supply either a direct contrast or arm-level estimates, not both.", call. = FALSE)
  }
  n <- msurv_common_length(list(
    experimental_estimate, comparator_estimate, experimental_se,
    comparator_se, covariance
  ))
  e <- as.numeric(msurv_recycle_or_fail(experimental_estimate, n, "experimental_estimate"))
  control <- as.numeric(msurv_recycle_or_fail(comparator_estimate, n, "comparator_estimate"))
  se_e <- as.numeric(msurv_recycle_or_fail(experimental_se, n, "experimental_se"))
  se_c <- as.numeric(msurv_recycle_or_fail(comparator_se, n, "comparator_se"))
  cov_ec <- as.numeric(msurv_recycle_or_fail(covariance, n, "covariance"))
  # An arm SE of 0 is legitimate (no events before tau or t: RMST = tau, S(t) = 1); only the
  # contrast variance below must be positive.
  if (any(!is.finite(c(e, control, se_e, se_c, cov_ec))) || any(se_e < 0) || any(se_c < 0)) {
    stop("Arm estimates, SEs, and covariance must be finite; arm SEs must be non-negative.",
      call. = FALSE)
  }
  if (ratio && any(e <= 0 | control <= 0)) {
    stop("Arm estimates must be positive for a ratio contrast.", call. = FALSE)
  }
  if (!is.null(lower_bound) && any(e < lower_bound | control < lower_bound)) {
    stop(sprintf("Arm estimates must not be below %s.", lower_bound), call. = FALSE)
  }
  if (!is.null(upper_bound) && any(e > upper_bound | control > upper_bound)) {
    stop(sprintf("Arm estimates must not exceed %s.", upper_bound), call. = FALSE)
  }
  variance <- if (ratio) {
    se_e^2 / e^2 + se_c^2 / control^2 - 2 * cov_ec / (e * control)
  } else {
    se_e^2 + se_c^2 - 2 * cov_ec
  }
  if (any(!is.finite(variance) | variance <= 0)) {
    stop(sprintf("Rows %s: the arm-level inputs imply a non-positive contrast variance ",
      paste(which(!is.finite(variance) | variance <= 0), collapse = ", ")),
      "(for example both arm SEs are 0).", call. = FALSE)
  }
  list(
    estimate = if (ratio) e / control else e - control,
    se = sqrt(variance),
    log_estimate = if (ratio) log(e / control) else NULL
  )
}

msurv_attach_contract <- function(dat,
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
  n <- nrow(dat)
  direction <- msurv_prepare_character(direction, n, "direction")
  if (any(!direction %in% c("experimental_vs_comparator", "comparator_vs_experimental"))) {
    stop("`direction` must be `experimental_vs_comparator` or `comparator_vs_experimental`.",
      call. = FALSE
    )
  }
  reverse <- direction == "comparator_vs_experimental"
  if (any(reverse & dat$extraction_method == "arm_level_delta")) {
    stop(paste0(
      "`direction` cannot be reversed for arm-level input: ",
      "`experimental_estimate` and `comparator_estimate` already fix the orientation."
    ), call. = FALSE)
  }
  dat$yi[reverse] <- -dat$yi[reverse]
  dat$direction <- "experimental_vs_comparator"
  metadata <- msurv_estimand_metadata(
    n, outcome, experimental, comparator, population, adjusted, time_unit,
    if (is.null(study_id)) dat$study else study_id,
    comparison_id, shared_control_id, effect_id
  )
  msurv_bind_metadata(dat, metadata)
}

msurv_check_estimand_contract <- function(dat,
                                          fields,
                                          allow_incompatible = FALSE,
                                          allow_dependent = FALSE) {
  warnings <- character()

  for (field in fields) {
    values <- dat[[field]]
    known <- !is.na(values) & values != "unspecified"
    if (any(!known)) {
      warnings <- c(warnings, sprintf(
        "Estimand metadata `%s` is unspecified for one or more effects.", field
      ))
    }
    if (sum(known) && length(unique(values[known])) > 1L) {
      msg <- sprintf(
        "Incompatible `%s` values across effects: %s.",
        field,
        paste(unique(values[known]), collapse = ", ")
      )
      if (!allow_incompatible) stop(msg, call. = FALSE)
      warning(msg, call. = FALSE)
      warnings <- c(warnings, msg)
    }
  }

  duplicate_studies <- duplicated(dat$study_id) | duplicated(dat$study_id, fromLast = TRUE)
  controls <- dat$shared_control_id
  known_controls <- !is.na(controls)
  duplicate_controls <- known_controls & (duplicated(controls) | duplicated(controls, fromLast = TRUE))
  duplicate_effects <- duplicated(dat$effect_id)

  if (any(duplicate_effects)) {
    stop("`effect_id` values must be unique.", call. = FALSE)
  }

  if (any(duplicate_studies) || any(duplicate_controls)) {
    msg <- paste0(
      "Potentially dependent effects were detected through repeated `study_id` ",
      "or `shared_control_id` values. Independent inverse-variance pooling is invalid."
    )
    if (!allow_dependent) stop(msg, call. = FALSE)
    warning(msg, call. = FALSE)
    warnings <- c(warnings, msg)
  }

  unique(warnings)
}

msurv_check_equal_metadata <- function(x,
                                       arg,
                                       label,
                                       allow_incompatible = FALSE,
                                       missing_policy = c("allow", "warn", "error")) {
  missing_policy <- match.arg(missing_policy)
  values <- x[!is.na(x)]

  if (!length(values)) {
    if (missing_policy == "warn") {
      msg <- sprintf("%s were not supplied, so compatibility could not be checked.", label)
      warning(msg, call. = FALSE)
      return(msg)
    }

    if (missing_policy == "error") {
      stop(sprintf("%s are required for every study.", label), call. = FALSE)
    }

    return(character())
  }

  if (anyNA(x)) {
    msg <- sprintf("%s are missing for some studies, so compatibility is incomplete.", label)

    if (!allow_incompatible && missing_policy != "allow") {
      stop(msg, call. = FALSE)
    }

    warning(msg, call. = FALSE)
    return(msg)
  }

  uniq <- unique(values)

  if (length(uniq) > 1L) {
    msg <- sprintf(
      "%s are incompatible across studies: %s.",
      label,
      paste(uniq, collapse = ", ")
    )

    if (!allow_incompatible) {
      stop(msg, call. = FALSE)
    }

    warning(msg, call. = FALSE)
    return(msg)
  }

  character()
}

# Deprecation path for renamed arguments: returns the old value (with a
# warning) when the deprecated spelling was supplied, else the new value.
msurv_deprecated_arg <- function(new, old, newname, oldname) {
  if (is.null(old)) return(new)
  warning(sprintf("`%s` is deprecated; use `%s` instead.", oldname, newname),
    call. = FALSE)
  old
}

# An arm-level RMST is an area under S(t) <= 1 on [0, tau], so it cannot exceed tau.
msurv_check_rmst_le_tau <- function(e, c, tau) {
  if (is.null(e) || is.null(tau)) return(invisible())
  bad <- (e > tau | c > tau) %in% TRUE
  if (any(bad)) stop("Arm-level RMST exceeds `tau` in row(s) ", paste(which(bad), collapse = ", "),
    "; an RMST cannot be larger than its truncation time.", call. = FALSE)
}
