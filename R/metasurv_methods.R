msurv_preferred_model <- function(object, model = NULL) {
  if (!is.null(model)) {
    model <- match.arg(model, c("fixed", "random"))

    if (is.null(object[[model]])) {
      stop(sprintf("Model `%s` is not available in this object.", model),
        call. = FALSE
      )
    }

    return(model)
  }

  if (!is.null(object$random)) {
    return("random")
  }

  "fixed"
}

#' @export
print.metasurv <- function(x, ...) {
  model <- msurv_preferred_model(x)
  result <- x[[model]]
  natural <- msurv_transform_result(result, x$transform)

  cat(sprintf("metasurv object (%s)\n", x$measure))
  cat(sprintf("Studies: %d\n", x$k))
  cat(sprintf("Available models: %s\n",
    paste(c(if (!is.null(x$fixed)) "fixed", if (!is.null(x$random)) "random"),
      collapse = ", "
    )
  ))
  cat(sprintf("Reported scale: %s\n", x$natural_scale))
  cat(sprintf("Preferred result: %s\n", model))
  cat(sprintf(
    "Pooled estimate (%s): %.4f",
    x$natural_scale,
    natural$estimate
  ))
  cat(sprintf(
    " [%.4f, %.4f]\n",
    natural$ci[1],
    natural$ci[2]
  ))
  cat(msurv_format_test(result$test), "\n", sep = "")

  if (!is.null(x$random)) {
    cat(sprintf("tau^2 (%s): %.6f\n", x$methodtau, x$random$tau2))
    if (!is.null(x$random$prediction)) {
      pred <- msurv_transform_value(x$random$prediction$interval, x$transform)
      cat(sprintf(
        "Prediction interval (%s): [%.4f, %.4f]\n",
        x$random$prediction$method,
        pred[1],
        pred[2]
      ))
    }
  }

  invisible(x)
}

#' @export
summary.metasurv <- function(object, ...) {
  structure(
    list(
      measure = object$measure,
      model = object$model,
      k = object$k,
      fixed = object$fixed,
      random = object$random,
      prediction = if (!is.null(object$random)) object$random$prediction else NULL,
      heterogeneity = object$heterogeneity,
      level = object$level,
      transform = object$transform,
      natural_scale = object$natural_scale,
      notes = object$notes,
      warnings = object$warnings,
      metadata = object$metadata
    ),
    class = "summary.metasurv"
  )
}

#' @export
print.summary.metasurv <- function(x, ...) {
  cat(sprintf("Summary of %s\n", x$measure))
  cat(sprintf("Studies: %d\n", x$k))

  if (!is.null(x$fixed)) {
    fixed_nat <- msurv_transform_result(x$fixed, x$transform)
    cat(sprintf(
      "Fixed-effect: %.4f [%.4f, %.4f]; %s\n",
      fixed_nat$estimate,
      fixed_nat$ci[1],
      fixed_nat$ci[2],
      msurv_format_test(x$fixed$test)
    ))
  }

  if (!is.null(x$random)) {
    random_nat <- msurv_transform_result(x$random, x$transform)
    cat(sprintf(
      "Random-effects: %.4f [%.4f, %.4f] (%s CI, tau^2 = %.6f)\n",
      random_nat$estimate,
      random_nat$ci[1],
      random_nat$ci[2],
      x$random$ci_method,
      x$random$tau2
    ))
    cat("  ", msurv_format_test(x$random$test), "\n", sep = "")
    if (!is.null(x$prediction)) {
      pred <- msurv_transform_value(x$prediction$interval, x$transform)
      cat(sprintf(
        "Prediction interval: [%.4f, %.4f] (%s)\n",
        pred[1],
        pred[2],
        x$prediction$method
      ))
    }
  }

  if (is.finite(x$heterogeneity$Q)) {
    cat(sprintf(
      "Heterogeneity: Q = %.4f (df = %d, p %s), I^2 = %.1f%%, H^2 = %.4f\n",
      x$heterogeneity$Q,
      x$heterogeneity$Q_df,
      msurv_format_p(x$heterogeneity$Q_p),
      x$heterogeneity$I2,
      x$heterogeneity$H2
    ))
    cat(sprintf(
      "tau^2 interval: [%.6f, %.6f]; I^2 interval: [%.1f%%, %.1f%%]\n",
      x$heterogeneity$tau2_ci[1], x$heterogeneity$tau2_ci[2],
      x$heterogeneity$I2_ci[1], x$heterogeneity$I2_ci[2]
    ))
  }

  if (length(x$notes)) {
    cat("Notes:\n")
    for (note in x$notes) {
      cat(sprintf("- %s\n", note))
    }
  }

  if (length(x$warnings)) {
    cat("Warnings:\n")
    for (warning_msg in x$warnings) {
      cat(sprintf("- %s\n", warning_msg))
    }
  }

  invisible(x)
}

#' @export
coef.metasurv <- function(object, model = NULL, transf = FALSE, ...) {
  which_model <- msurv_preferred_model(object, model)
  estimate <- object[[which_model]]$estimate

  if (transf) {
    estimate <- msurv_transform_value(estimate, object$transform)
  }

  stats::setNames(estimate, which_model)
}

#' @export
vcov.metasurv <- function(object, model = NULL, ...) {
  which_model <- msurv_preferred_model(object, model)
  se <- object[[which_model]]$se
  out <- matrix(se^2, nrow = 1L, ncol = 1L)
  dimnames(out) <- list(which_model, which_model)
  out
}

#' @export
confint.metasurv <- function(object, parm, level = object$level, model = NULL, transf = FALSE, ...) {
  msurv_assert_probability(level, "level")
  dots <- list(...)
  interval_type <- if (!is.null(dots$type)) match.arg(dots$type, c("confidence", "prediction")) else "confidence"
  which_model <- msurv_preferred_model(object, model)

  if (interval_type == "prediction") {
    if (which_model != "random" || is.null(object$random$prediction)) {
      stop("No prediction interval is stored. Use a random-effects fit with at least five studies or explicitly set `prediction = \"always\"`.",
        call. = FALSE
      )
    }
    prediction <- object$random$prediction
    crit <- if (is.finite(prediction$df)) {
      stats::qt((1 + level) / 2, prediction$df)
    } else {
      stats::qnorm((1 + level) / 2)
    }
    ci <- object$random$estimate + c(-1, 1) * crit * prediction$se
  } else {
    result <- object[[which_model]]
    uses_t <- which_model == "random" && grepl("Hartung-Knapp", result$ci_method, fixed = TRUE)
    crit <- if (uses_t) {
      stats::qt((1 + level) / 2, object$k - 1L)
    } else {
      stats::qnorm((1 + level) / 2)
    }
    ci <- result$estimate + c(-1, 1) * crit * result$se
  }

  if (transf) {
    ci <- msurv_transform_value(ci, object$transform)
  }

  out <- matrix(ci, nrow = 1L, ncol = 2L)
  colnames(out) <- c("lower", "upper")
  rownames(out) <- which_model
  out
}

#' Leave-One-Out Influence on the Pooled Estimate
#'
#' Refits the selected model after omitting each study and reports the pooled estimate, its
#' change and `tau2`. Case diagnostics such as Cook's distance or DFFITS are not computed. Repeated or correlated
#' effects must be handled before fitting; this diagnostic does not repair
#' dependence.
#'
#' @param model A fitted `metasurv` object.
#' @param ... Unused.
#' @return A data frame of omitted studies, pooled estimates, changes from the
#'   full fit, and heterogeneity estimates.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' influence(fit)
#' @export
#' @importFrom stats influence
influence.metasurv <- function(model, ...) {
  if (model$k < 3L) {
    stop("Leave-one-out diagnostics require at least three studies.", call. = FALSE)
  }
  selected <- msurv_preferred_model(model)
  full <- model[[selected]]$estimate
  rows <- lapply(seq_len(model$k), function(i) {
    keep <- seq_len(model$k) != i
    fit <- suppressWarnings(metasurv(
      yi = model$yi[keep], vi = model$vi[keep], study = model$study[keep],
      measure = model$measure, model = selected, methodtau = model$methodtau,
      hakn = model$hakn, adhochakn = model$adhochakn, level = model$level,
      analysis_scale = model$analysis_scale, natural_scale = model$natural_scale,
      transform = model$transform
    ))
    result <- fit[[selected]]
    data.frame(
      omitted = model$study[i], estimate = result$estimate,
      delta = result$estimate - full,
      tau2 = if (selected == "random") result$tau2 else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  class(out) <- c("influence.metasurv", "data.frame")
  out
}

#' Compare Random-Effects Inference Methods
#'
#' Reports conventional Wald, unmodified Hartung-Knapp, and modified
#' Hartung-Knapp intervals using the same fitted heterogeneity estimate. This is
#' a sensitivity analysis, not a procedure for selecting whichever interval
#' gives the preferred conclusion. A fixed-effect analysis is not included:
#' that model is appropriate only when a scientifically justified common-effect
#' assumption is made before inspecting the results.
#'
#' @param object A fitted `metasurv` object containing a random-effects model.
#' @param level Confidence level.
#' @param transf Back-transform ratio measures to their natural scale.
#' @return A data frame with method-specific intervals and a logical
#'   `significant` column. Attribute `conclusion_agreement` indicates whether
#'   all three methods agree about exclusion of the null value.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' metasurvsens(fit)
#' @export
metasurvsens <- function(object, level = object$level, transf = TRUE) {
  msurv_assert_probability(level, "level")
  if (is.null(object$random) || object$k < 2L) {
    stop("Sensitivity intervals require a random-effects fit with at least two studies.",
      call. = FALSE
    )
  }
  weights <- 1 / (object$vi + object$random$tau2)
  estimate <- object$random$estimate
  conventional_se <- sqrt(1 / sum(weights))
  q <- sum(weights * (object$yi - estimate)^2) / (object$k - 1L)
  hk_se <- sqrt(q / sum(weights))
  methods <- c("Conventional Wald", "Hartung-Knapp", "Modified Hartung-Knapp")
  ses <- c(conventional_se, hk_se, max(conventional_se, hk_se))
  critical <- c(
    stats::qnorm((1 + level) / 2),
    rep(stats::qt((1 + level) / 2, object$k - 1L), 2L)
  )
  lower <- estimate - critical * ses
  upper <- estimate + critical * ses
  significant <- lower > 0 | upper < 0
  reported_estimate <- rep(estimate, 3L)
  if (transf) {
    reported_estimate <- msurv_transform_value(reported_estimate, object$transform)
    lower <- msurv_transform_value(lower, object$transform)
    upper <- msurv_transform_value(upper, object$transform)
  }
  out <- data.frame(
    method = methods, estimate = reported_estimate, se_analysis = ses,
    lower = lower, upper = upper, significant = significant,
    stringsAsFactors = FALSE
  )
  attr(out, "conclusion_agreement") <- length(unique(significant)) == 1L
  class(out) <- c("metasurvsens", "data.frame")
  out
}

#' @export
predict.metasurv <- function(object, transf = FALSE, ...) {
  if (is.null(object$random) || is.null(object$random$prediction)) {
    stop("No prediction interval is stored. Use a random-effects fit with at least five studies or explicitly set `prediction = \"always\"`.",
      call. = FALSE
    )
  }

  interval <- object$random$prediction$interval

  if (transf) {
    interval <- msurv_transform_value(interval, object$transform)
  }

  structure(
    list(
      interval = interval,
      method = object$random$prediction$method,
      df = object$random$prediction$df
    ),
    class = "prediction.metasurv"
  )
}

#' @export
fitted.metasurv <- function(object, model = NULL, transf = FALSE, ...) {
  which_model <- msurv_preferred_model(object, model)
  estimate <- object[[which_model]]$estimate

  if (transf) {
    estimate <- msurv_transform_value(estimate, object$transform)
  }

  stats::setNames(rep(estimate, object$k), object$study)
}

msurv_format_p <- function(p) if (p < 1e-4) "< 0.0001" else sprintf("= %.4g", p)

msurv_format_test <- function(t) {
  if (is.null(t) || !is.finite(t$statistic)) return("Test of mu = 0: not available")
  sprintf("Test of mu = 0: %s, p %s",
    if (is.finite(t$df)) sprintf("t = %.4f (df = %d)", t$statistic, as.integer(t$df))
    else sprintf("z = %.4f", t$statistic), msurv_format_p(t$pvalue))
}

#' @export
print.prediction.metasurv <- function(x, digits = 4, ...) {
  cat(sprintf("Prediction interval: [%.*f, %.*f]\nMethod: %s\n", digits, x$interval[1], digits, x$interval[2], x$method))
  invisible(x)
}
