msurv_resolve_precision <- function(sei, vi, n) {
  if (is.null(sei) && is.null(vi)) {
    stop("Supply either `sei` or `vi`.", call. = FALSE)
  }

  if (!is.null(sei)) {
    sei <- as.numeric(msurv_recycle_or_fail(sei, n, "sei"))
  }

  if (!is.null(vi)) {
    vi <- as.numeric(msurv_recycle_or_fail(vi, n, "vi"))
  }

  if (!is.null(sei) && any(!is.finite(sei) | sei <= 0)) {
    stop("`sei` must contain finite positive values.", call. = FALSE)
  }

  if (!is.null(vi) && any(!is.finite(vi) | vi <= 0)) {
    stop("`vi` must contain finite positive values.", call. = FALSE)
  }

  if (is.null(vi)) {
    vi <- sei^2
  } else if (is.null(sei)) {
    sei <- sqrt(vi)
  } else {
    if (any(abs(sei^2 - vi) > sqrt(.Machine$double.eps) * pmax(vi, sei^2))) {
      stop("`sei` and `vi` are inconsistent; `vi` must equal `sei^2`.", call. = FALSE)
    }
  }

  list(sei = sei, vi = vi)
}

# Test of H0: mu = 0. df = Inf gives the Wald z test; finite df the Hartung-Knapp t test.
msurv_test <- function(estimate, se, df = Inf) {
  stat <- estimate / se
  list(statistic = stat, df = df, pvalue = 2 * stats::pt(abs(stat), df, lower.tail = FALSE))
}

msurv_fit_fixed <- function(yi, vi, level) {
  weights <- 1 / vi
  estimate <- sum(weights * yi) / sum(weights)
  se <- sqrt(1 / sum(weights))
  crit <- stats::qnorm((1 + level) / 2)
  ci <- c(estimate - crit * se, estimate + crit * se)

  list(
    estimate = estimate,
    se = se,
    ci = ci,
    weights = weights,
    weight_percent = 100 * weights / sum(weights),
    ci_method = "Wald",
    test = msurv_test(estimate, se)
  )
}

msurv_q_statistic <- function(yi, vi) {
  k <- length(yi)

  if (k <= 1L) {
    return(list(Q = NA_real_, df = 0, p = NA_real_))
  }

  weights <- 1 / vi
  mean_fe <- sum(weights * yi) / sum(weights)
  q <- sum(weights * (yi - mean_fe)^2)

  list(
    Q = q,
    df = k - 1L,
    p = stats::pchisq(q, df = k - 1L, lower.tail = FALSE)
  )
}

msurv_tau2_dl <- function(yi, vi) {
  q <- msurv_q_statistic(yi, vi)

  if (q$df <= 0L) {
    return(0)
  }

  weights <- 1 / vi
  c_val <- sum(weights) - sum(weights^2) / sum(weights)

  if (c_val <= 0) {
    return(0)
  }

  max((q$Q - q$df) / c_val, 0)
}

msurv_tau2_pm <- function(yi, vi) {
  k <- length(yi)

  if (k <= 1L) {
    return(0)
  }

  estimating_function <- function(tau2) {
    weights <- 1 / (vi + tau2)
    mu <- sum(weights * yi) / sum(weights)
    sum(weights * (yi - mu)^2) - (k - 1)
  }

  if (estimating_function(0) <= 0) {
    return(0)
  }

  upper <- max(1, msurv_tau2_dl(yi, vi), stats::var(yi))
  upper <- if (is.finite(upper) && upper > 0) upper else 1

  while (estimating_function(upper) > 0 && upper < 1e7) {
    upper <- upper * 2
  }

  stats::uniroot(estimating_function, c(0, upper), tol = 1e-10)$root
}

msurv_tau2_reml <- function(yi, vi) {
  msurv_tau2_reml_x(yi, vi, matrix(1, length(yi), 1))
}

# The iterative estimators work on data rescaled by the mean within-study
# variance, so that their tolerances and search limits are relative rather
# than absolute; tau^2 is then scaled back. DL is closed form and unaffected.
msurv_tau2 <- function(yi, vi, methodtau) {
  s <- mean(vi)
  ys <- yi / sqrt(s)
  vs <- vi / s
  s * switch(methodtau,
    "DL" = msurv_tau2_dl(ys, vs),
    "PM" = msurv_tau2_pm(ys, vs),
    "REML" = msurv_tau2_reml(ys, vs)
  )
}

msurv_fit_random <- function(yi, vi, level, methodtau, hakn, adhochakn,
                             prediction_policy, predictiondf = "k-2",
                             predictionse = "conventional") {
  tau2 <- msurv_tau2(yi, vi, methodtau)
  weights <- 1 / (vi + tau2)
  estimate <- sum(weights * yi) / sum(weights)

  if (hakn && length(yi) > 1L) {
    q <- sum(weights * (yi - estimate)^2) / (length(yi) - 1L)
    hk_se <- sqrt(q / sum(weights))
    conventional_se <- sqrt(1 / sum(weights))
    se <- if (adhochakn) max(hk_se, conventional_se) else hk_se
    df <- length(yi) - 1L
    crit <- stats::qt((1 + level) / 2, df = df)
    ci_method <- if (adhochakn && conventional_se > hk_se) {
      "Modified Hartung-Knapp"
    } else {
      "Hartung-Knapp"
    }
  } else {
    se <- sqrt(1 / sum(weights))
    df <- Inf
    crit <- stats::qnorm((1 + level) / 2)
    ci_method <- "Wald"
  }

  ci <- c(estimate - crit * se, estimate + crit * se)
  make_prediction <- prediction_policy == "always" ||
    (prediction_policy == "auto" && length(yi) >= 5L)
  prediction <- NULL
  if (make_prediction && length(yi) >= 3L) {
    # Higgins, Thompson and Spiegelhalter (2009): conventional SE of the
    # pooled mean (not the Hartung-Knapp SE) and a t distribution with k - 2
    # degrees of freedom, whatever interval is used for the mean. The k - 1
    # option matches metafor's predict.rma() with test = "t".
    pred_df <- length(yi) - if (predictiondf == "k-1") 1L else 2L
    pred_crit <- stats::qt((1 + level) / 2, df = pred_df)
    pred_se <- sqrt(tau2 + if (predictionse == "hakn") se^2 else 1 / sum(weights))
    prediction <- list(
      interval = c(estimate - pred_crit * pred_se, estimate + pred_crit * pred_se),
      se = pred_se,
      method = sprintf("Higgins-Thompson-Spiegelhalter t (k - %d df)%s", length(yi) - pred_df,
        if (predictionse == "hakn" && ci_method != "Wald") sprintf(", %s SE", ci_method) else ""),
      df = pred_df
    )
  }

  list(
    estimate = estimate,
    se = se,
    ci = ci,
    tau2 = tau2,
    weights = weights,
    weight_percent = 100 * weights / sum(weights),
    ci_method = ci_method,
    test = msurv_test(estimate, se, df),
    prediction = prediction
  )
}

msurv_tau2_interval <- function(yi, vi, level) {
  k <- length(yi)
  if (k <= 1L) return(c(NA_real_, NA_real_))
  s <- mean(vi)
  s * msurv_tau2_interval_unit(yi / sqrt(s), vi / s, level)
}

msurv_tau2_interval_unit <- function(yi, vi, level) {
  k <- length(yi)
  df <- k - 1L
  q_tau <- function(tau2) {
    w <- 1 / (vi + tau2)
    mu <- sum(w * yi) / sum(w)
    sum(w * (yi - mu)^2)
  }
  solve_target <- function(target) {
    if (q_tau(0) <= target) return(0)
    upper <- max(1, stats::var(yi))
    while (q_tau(upper) > target && upper < 1e12) upper <- upper * 2
    if (q_tau(upper) > target) return(Inf)
    stats::uniroot(function(x) q_tau(x) - target, c(0, upper), tol = 1e-10)$root
  }
  alpha <- 1 - level
  c(
    solve_target(stats::qchisq(1 - alpha / 2, df)),
    solve_target(stats::qchisq(alpha / 2, df))
  )
}

msurv_heterogeneity <- function(yi, vi, tau2, level) {
  q <- msurv_q_statistic(yi, vi)

  if (q$df <= 0L || !is.finite(q$Q)) {
    return(list(
      Q = q$Q,
      Q_df = q$df,
      Q_p = q$p,
      I2 = NA_real_,
      H2 = NA_real_,
      tau2 = tau2,
      tau2_ci = c(NA_real_, NA_real_),
      I2_ci = c(NA_real_, NA_real_)
    ))
  }

  # I^2 and H^2 are defined from the model's tau^2 and the typical
  # within-study variance (Higgins and Thompson 2002, eq. 9; metafor
  # convention), so the point estimates and the Q-profile intervals use one
  # definition. With DL this equals (Q - df) / Q exactly.
  weights <- 1 / vi
  typical_variance <- q$df / (sum(weights) - sum(weights^2) / sum(weights))
  i2 <- 100 * tau2 / (tau2 + typical_variance)
  h2 <- 1 + tau2 / typical_variance

  tau2_ci <- msurv_tau2_interval(yi, vi, level)
  i2_ci <- 100 * tau2_ci / (tau2_ci + typical_variance)
  list(
    Q = q$Q,
    Q_df = q$df,
    Q_p = q$p,
    I2 = i2,
    H2 = h2,
    tau2 = tau2,
    tau2_ci = tau2_ci,
    I2_ci = i2_ci,
    interval_method = "Q-profile; I2 and H2 from tau2 and the typical within-study variance"
  )
}

msurv_transform_value <- function(x, transform) {
  switch(transform,
    "exp" = exp(x),
    "identity" = x
  )
}

msurv_transform_result <- function(result, transform) {
  if (is.null(result)) {
    return(NULL)
  }

  list(
    estimate = msurv_transform_value(result$estimate, transform),
    ci = msurv_transform_value(result$ci, transform)
  )
}

#' Generic Inverse-Variance Meta-Analysis Engine
#'
#' Fits fixed-effect and random-effects inverse-variance models to standardized
#' study-level estimates.
#'
#' @details
#' **Prediction interval.** The default prediction interval follows Higgins,
#' Thompson and Spiegelhalter (2009) and IntHout et al. (2016):
#' `mu +/- t(k - 2) * sqrt(tau2 + SE(mu)^2)`. The `k - 2` degrees of freedom
#' account for estimating both `mu` and `tau2`. metafor's `predict.rma()`
#' uses a normal quantile by default and `t(k - 1)` when the model is fitted
#' with `test = "t"`, which gives a slightly narrower interval; set
#' `predictiondf = "k-1"` to reproduce the latter. The
#' degrees of freedom used are stored in `fit$random$prediction$df`.
#' With `hakn = TRUE` (the default) the prediction interval still uses the
#' conventional SE of the mean unless `predictionse = "hakn"`. To match the three common
#' conventions on the same fit:
#' * metasurv default: `t(k - 2)`, conventional SE (Higgins et al. 2009).
#' * `metafor::rma(test = "knha")` then `predict()`: `t(k - 1)`, Knapp-Hartung
#'   SE; use `adhochakn = FALSE, predictiondf = "k-1", predictionse = "hakn"`
#'   (with the default `hakn = TRUE`).
#' * `meta::metagen(method.random.ci = "HK")`: `t(k - 1)`, conventional SE; use
#'   `predictiondf = "k-1"`.
#'
#' **Confidence interval of the mean.** `metasurv()` and the endpoint
#' wrappers [metahr()], [metarmstdiff()], [metarmstratio()], [metasurvdiff()]
#' and [metasurvratio()] all default to `hakn = TRUE` (Hartung-Knapp, t on
#' `k - 1` df), the interval recommended for random-effects meta-analysis of
#' few trials (before metasurv 0.1.1, `metasurv()` defaulted to the Wald
#' interval, `hakn = FALSE`, as `metafor::rma()` does). `adhochakn = TRUE`
#' (the default) truncates the Hartung-Knapp variance factor below at 1
#' (Knapp and Hartung 2003 ad hoc modification; `meta`'s
#' `adhoc.hakn.ci = "se"`), so the interval is never narrower than the Wald
#' one with the same `tau2`. `metafor::rma(test = "knha")` and
#' `meta::metagen(method.random.ci = "HK")` use the untruncated factor by
#' default; set `adhochakn = FALSE` to reproduce them, and `hakn = FALSE` to
#' reproduce `metafor::rma()` with its default `test = "z"`. [metareg()]
#' inherits `hakn` and `adhochakn` from the fit, so by default it reports
#' Knapp-Hartung t and F tests.
#' The method actually used is stored in `fit$random$ci_method`.
#'
#' @references
#' Higgins JPT, Thompson SG, Spiegelhalter DJ (2009). A re-evaluation of
#' random-effects meta-analysis. Journal of the Royal Statistical Society,
#' Series A 172, 137-159.
#'
#' Knapp G, Hartung J (2003). Improved tests for a random effects
#' meta-regression with a single covariate. Statistics in Medicine 22,
#' 2693-2710.
#'
#' IntHout J, Ioannidis JPA, Rovers MM, Goeman JJ (2016). Plea for routinely
#' presenting prediction intervals in meta-analysis. BMJ Open 6, e010247.
#'
#' @param yi Study-level effect estimates on the analysis scale.
#' @param sei Study-level standard errors.
#' @param vi Study-level variances.
#' @param study Optional study labels.
#' @param measure Short measure code used in the fitted object metadata.
#' @param model One of `"fixed"`, `"random"`, or `"both"`.
#' @param methodtau Random-effects heterogeneity estimator. One of `"REML"`,
#'   `"PM"`, or `"DL"`.
#' @param hakn Logical; if `TRUE` (the default since 0.1.1), use a
#'   Hartung-Knapp interval for the random-effects result; `FALSE` gives the
#'   Wald interval.
#' @param adhochakn Logical; prevent Hartung-Knapp standard errors from being
#'   smaller than the conventional random-effects standard error.
#' @param prediction Prediction-interval policy: `"auto"` computes an interval
#'   with at least five studies, `"always"` overrides that safeguard (at least
#'   three studies are still needed), and `"never"` suppresses it. The interval
#'   is `mu +/- t(k - 2) * sqrt(tau2 + SE(mu)^2)` with the conventional
#'   random-effects SE (Higgins, Thompson and Spiegelhalter 2009), whether or
#'   not `hakn` is used for the confidence interval of the mean.
#' @param predictiondf Degrees of freedom of the t quantile in the prediction
#'   interval: `"k-2"` (default) or `"k-1"`. See Details.
#' @param predictionse Standard error of the mean used in the prediction
#'   interval: `"conventional"` (default), `sqrt(1 / sum(w))`, or `"hakn"`,
#'   the SE used for the confidence interval of the mean (the Hartung-Knapp SE,
#'   truncated when `adhochakn = TRUE`; identical to the conventional SE when
#'   `hakn = FALSE`). See Details.
#' @param method_tau,adhoc_hakn Deprecated spellings of `methodtau` and
#'   `adhochakn`; still accepted with a deprecation warning and removed in a
#'   future release.
#' @param level Confidence level.
#' @param analysis_scale Label for the analysis scale.
#' @param natural_scale Label for the natural reporting scale.
#' @param transform Natural-scale transform: `"identity"` or `"exp"`.
#' @param subclass Additional S3 subclass for endpoint-specific wrappers.
#' @param input_data Standardized input data stored in the fitted object.
#' @param metadata Additional endpoint-specific metadata to store.
#' @param notes Character vector of endpoint-specific notes.
#' @param warnings Character vector of endpoint-specific warnings.
#'
#' @return A fitted `metasurv` object. Its `fixed` and `random` elements hold the pooled
#'   `estimate` and `se` on the analysis scale, the `ci`, the `ci_method`, the weights and
#'   `test`, the test of a zero pooled effect: `statistic`, `df` (`Inf` for the Wald z test,
#'   `k - 1` for the Hartung-Knapp t test) and the two-sided `pvalue`. `random` also holds
#'   `tau2` and the `prediction` interval. `heterogeneity` holds Q, I2, H2, the Q-profile
#'   intervals and `tau2_method`, the estimator behind its tau2 (DerSimonian-Laird for a
#'   fixed-effect fit).
#' @examples
#' metasurv(yi = log(c(0.72, 0.91, 0.64, 1.05, 0.83)), sei = c(0.14, 0.08, 0.19, 0.11, 0.10),
#'   study = paste("Trial", 1:5), measure = "Hazard ratio", transform = "exp")
#' @export
metasurv <- function(yi,
                       sei = NULL,
                       vi = NULL,
                       study = NULL,
                       measure,
                       model = c("random", "fixed", "both"),
                       methodtau = c("REML", "PM", "DL"),
                       hakn = TRUE,
                       adhochakn = TRUE,
                       prediction = c("auto", "always", "never"),
                       predictiondf = c("k-2", "k-1"),
                       predictionse = c("conventional", "hakn"),
                       level = 0.95,
                       analysis_scale = "raw",
                       natural_scale = "raw",
                       transform = c("identity", "exp"),
                       subclass = "metasurv",
                       input_data = NULL,
                       metadata = list(),
                       notes = character(),
                       warnings = character(),
                       method_tau = NULL,
                       adhoc_hakn = NULL) {
  methodtau <- msurv_deprecated_arg(methodtau, method_tau, "methodtau", "method_tau")
  adhochakn <- msurv_deprecated_arg(adhochakn, adhoc_hakn, "adhochakn", "adhoc_hakn")
  model <- match.arg(model)
  methodtau <- match.arg(methodtau)
  transform <- match.arg(transform)
  prediction <- match.arg(prediction)
  predictiondf <- match.arg(predictiondf)
  predictionse <- match.arg(predictionse)
  msurv_assert_probability(level, "level")

  yi <- as.numeric(yi)

  if (any(!is.finite(yi))) {
    stop("`yi` must contain finite numeric values.", call. = FALSE)
  }

  n <- length(yi)

  if (!n) {
    stop("`yi` must contain at least one study.", call. = FALSE)
  }

  study <- msurv_prepare_study(study, n)
  precision <- msurv_resolve_precision(sei = sei, vi = vi, n = n)

  # A fixed-effect fit has no tau^2 of its own; heterogeneity is then summarised
  # with the DerSimonian-Laird moment estimate, so I^2 = (Q - df) / Q.
  tau2 <- msurv_tau2(yi, precision$vi, if (model == "fixed") "DL" else methodtau)
  heterogeneity <- msurv_heterogeneity(yi, precision$vi, tau2, level)
  heterogeneity$tau2_method <- if (model == "fixed") "DL" else methodtau
  fixed <- NULL
  random <- NULL

  if (model %in% c("fixed", "both")) {
    fixed <- msurv_fit_fixed(yi, precision$vi, level)
  }

  if (model %in% c("random", "both")) {
    random <- msurv_fit_random(
      yi, precision$vi, level, methodtau, hakn, adhochakn, prediction,
      predictiondf, predictionse
    )
    if (n < 5L) {
      small_k <- paste0(
        "Only ", n, if (n == 1L) " study is" else " studies are", " available. ",
        "Heterogeneity is highly uncertain; ",
        if (hakn) "Hartung-Knapp inference may be strongly conservative, and "
        else "the Wald interval may be too narrow, and ",
        "non-significance is not evidence of no effect."
      )
      warning(small_k, call. = FALSE)
      warnings <- unique(c(warnings, small_k))
      if (prediction == "auto") {
        prediction_note <- paste0(
          "The prediction interval was suppressed because fewer than five ",
          "studies were available. Use `prediction = \"always\"` only for an ",
          "explicit sensitivity analysis."
        )
        warning(prediction_note, call. = FALSE)
        warnings <- unique(c(warnings, prediction_note))
      } else if (prediction == "always" && n < 3L) {
        prediction_note <- "A prediction interval needs at least three studies; none was computed."
        warning(prediction_note, call. = FALSE)
        warnings <- unique(c(warnings, prediction_note))
      }
    }
    if (n > 1L) {
      weights_re <- 1 / (precision$vi + random$tau2)
      conventional_se <- sqrt(1 / sum(weights_re))
      hk_scale <- sum(weights_re * (yi - random$estimate)^2) / (n - 1L)
      hk_se <- sqrt(hk_scale / sum(weights_re))
      zcrit <- stats::qnorm((1 + level) / 2)
      tcrit <- stats::qt((1 + level) / 2, n - 1L)
      ses <- c(conventional_se, hk_se, max(conventional_se, hk_se))
      crits <- c(zcrit, tcrit, tcrit)
      significant <- abs(random$estimate) > crits * ses
      if (length(unique(significant)) > 1L) {
        instability <- paste0(
          "Conclusions differ across conventional, Hartung-Knapp, and modified ",
          "Hartung-Knapp inference. Treat the random-effects conclusion as unstable ",
          "and inspect `metasurvsens()`."
        )
        warning(instability, call. = FALSE)
        warnings <- unique(c(warnings, instability))
      }
    }
  }

  structure(
    list(
      call = match.call(),
      data = input_data,
      measure = measure,
      study = study,
      yi = yi,
      sei = precision$sei,
      vi = precision$vi,
      k = n,
      model = model,
      methodtau = methodtau,
      method_tau = methodtau,
      hakn = hakn,
      adhochakn = adhochakn,
      adhoc_hakn = adhochakn,
      prediction_policy = prediction,
      predictiondf = predictiondf,
      predictionse = predictionse,
      level = level,
      analysis_scale = analysis_scale,
      natural_scale = natural_scale,
      transform = transform,
      fixed = fixed,
      random = random,
      heterogeneity = heterogeneity,
      metadata = metadata,
      notes = notes,
      warnings = warnings
    ),
    class = unique(c(subclass, "metasurv"))
  )
}
