#' Standardize Published Hazard-Ratio Inputs
#'
#' Converts reported or reconstructed hazard-ratio summaries to log hazard
#' ratios and sampling variances. Supported routes are a reported log-HR and
#' SE, an HR and confidence interval, log-rank observed-minus-expected (`oe`)
#' and variance (`v`), a signed log-rank statistic and `v`, or a two-sided
#' log-rank p-value with the total number of events and allocation ratio.
#'
#' @param hr,lower,upper Reported HR and confidence limits.
#' @param se,log_hr Reported log-HR standard error and log-HR. `se` is always on the log scale;
#'   `hr` with `se` and no confidence limits is read as `log_hr = log(hr)`.
#' @param oe,v Log-rank observed-minus-expected statistic and its variance.
#'   The Peto one-step estimate `oe / v` is close to the Cox estimate when the
#'   hazard ratio is moderate and allocation is balanced. Its error grows with
#'   the effect and with unbalanced allocation, and can be towards or away from
#'   the null; prefer a reported HR and CI when one is available.
#' @param logrank_z Signed standard-normal log-rank statistic.
#' @param p_value Two-sided log-rank p-value. A value reported as a bound (for
#'   example `p < 0.001`) gives a conservative, too small, absolute z.
#' @param events Total events used with `p_value` to approximate `v`.
#' @param allocation_ratio Experimental-to-comparator allocation ratio.
#' @param logrank_sign Direction of the effect for the p-value route: the sign
#'   of the log hazard ratio, i.e. of O - E in the experimental arm. Use `-1`
#'   when the experimental arm had fewer events than expected (HR below 1) and
#'   `1` otherwise. Raw event counts are not a valid guide under unequal
#'   allocation.
#' @param direction Scale on which the supplied effect is expressed. Effects
#'   supplied as comparator versus experimental are inverted to the canonical
#'   experimental-versus-comparator scale.
#' @param study Optional display labels.
#' @param level Confidence level associated with `lower` and `upper`; a single
#'   value or one value per row. The standard error is
#'   `(log(upper) - log(lower)) / (2 * qnorm((1 + level) / 2))`, the average of
#'   the two half-widths on the log scale.
#' @param outcome,experimental,comparator,population,adjusted Estimand metadata.
#' @param study_id,comparison_id,shared_control_id,effect_id Dependence metadata.
#'
#' @return A standardized data frame including `yi`, `sei`, `vi`, extraction
#'   method, and estimand metadata.
#' @examples
#' # reported HR and confidence interval
#' eshr(hr = 0.76, lower = 0.61, upper = 0.95, outcome = "overall survival")
#' # log-rank observed minus expected events and its variance
#' eshr(oe = -5, v = 25, outcome = "overall survival")
#' @export
eshr <- function(hr = NULL,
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
                        level = 0.95,
                        outcome = "unspecified",
                        experimental = "experimental",
                        comparator = "comparator",
                        population = "all participants",
                        adjusted = NULL,
                        study_id = NULL,
                        comparison_id = NULL,
                        shared_control_id = NULL,
                        effect_id = NULL) {
  n <- msurv_common_length(list(
    hr = hr, lower = lower, upper = upper, se = se, log_hr = log_hr,
    oe = oe, v = v, logrank_z = logrank_z, p_value = p_value,
    events = events, allocation_ratio = allocation_ratio,
    logrank_sign = logrank_sign, direction = direction, study = study,
    outcome = outcome, experimental = experimental, comparator = comparator,
    population = population, adjusted = adjusted, study_id = study_id,
    comparison_id = comparison_id, shared_control_id = shared_control_id,
    effect_id = effect_id
  ))
  if (!n) stop("At least one hazard-ratio input must be supplied.", call. = FALSE)

  numeric_input <- function(x, arg) {
    as.numeric(msurv_recycle_or_fail(x, n, arg))
  }
  hr <- numeric_input(hr, "hr")
  lower <- numeric_input(lower, "lower")
  upper <- numeric_input(upper, "upper")
  se <- numeric_input(se, "se")
  log_hr <- numeric_input(log_hr, "log_hr")
  oe <- numeric_input(oe, "oe")
  v <- numeric_input(v, "v")
  logrank_z <- numeric_input(logrank_z, "logrank_z")
  p_value <- numeric_input(p_value, "p_value")
  events <- numeric_input(events, "events")
  allocation_ratio <- numeric_input(allocation_ratio, "allocation_ratio")
  logrank_sign <- numeric_input(logrank_sign, "logrank_sign")
  study <- msurv_prepare_study(study, n)
  level <- msurv_prepare_level(level, n)
  direction <- msurv_prepare_character(direction, n, "direction")
  if (any(!direction %in% c("experimental_vs_comparator", "comparator_vs_experimental"))) {
    stop("`direction` must be `experimental_vs_comparator` or `comparator_vs_experimental`.",
      call. = FALSE
    )
  }

  # `se` is always the SE of the log HR, so (`hr`, `se`) without a CI is the direct route
  rs <- !is.na(hr) & !is.na(se) & is.na(log_hr) & is.na(lower) & is.na(upper)
  log_hr[rs] <- log(hr[rs]); hr[rs] <- NA
  direct <- !is.na(log_hr) & !is.na(se)
  ci <- !direct & !is.na(hr) & !is.na(lower) & !is.na(upper)
  oe_route <- !direct & !ci & !is.na(oe) & !is.na(v)
  z_route <- !direct & !ci & !oe_route & !is.na(logrank_z) & !is.na(v)
  p_route <- !direct & !ci & !oe_route & !z_route &
    !is.na(p_value) & !is.na(events) & !is.na(logrank_sign)
  complete <- direct | ci | oe_route | z_route | p_route
  supplied <- cbind(
    direct = !is.na(log_hr) | !is.na(se),
    ci = !is.na(hr) | !is.na(lower) | !is.na(upper),
    oe = !is.na(oe),
    z = !is.na(logrank_z),
    p = !is.na(p_value) | !is.na(events) | !is.na(logrank_sign),
    v = !is.na(v)
  )
  used <- cbind(direct = direct, ci = ci, oe = oe_route, z = z_route,
    p = p_route, v = oe_route | z_route)
  msurv_ignored_input_warning(
    complete & rowSums(supplied & !used) > 0L,
    "inputs for another hazard-ratio route"
  )
  if (any(!complete)) {
    stop(sprintf(
      paste0("Rows %s lack a complete HR input. Supply (`log_hr`, `se`), ",
        "(`hr`, `lower`, `upper`), (`oe`, `v`), (`logrank_z`, `v`), or ",
        "(`p_value`, `events`, `logrank_sign`)."),
      paste(which(!complete), collapse = ", ")
    ), call. = FALSE)
  }

  yi <- sei <- numeric(n)
  method <- character(n)
  if (any(direct)) {
    if (any(!is.finite(log_hr[direct])) || any(!is.finite(se[direct]) | se[direct] <= 0)) {
      stop("Direct `log_hr` values must be finite and `se` values positive.", call. = FALSE)
    }
    yi[direct] <- log_hr[direct]
    sei[direct] <- se[direct]
    method[direct] <- "reported_log_hr"
  }
  if (any(ci)) {
    valid <- is.finite(hr[ci]) & is.finite(lower[ci]) & is.finite(upper[ci]) &
      hr[ci] > 0 & lower[ci] > 0 & upper[ci] > 0 &
      lower[ci] <= hr[ci] & hr[ci] <= upper[ci] & lower[ci] < upper[ci]
    if (!all(valid)) stop("HR confidence intervals must be finite, positive, and satisfy `lower <= hr <= upper` with `lower < upper`.", call. = FALSE)
    zcrit <- stats::qnorm((1 + level[ci]) / 2)
    yi[ci] <- log(hr[ci])
    sei[ci] <- (log(upper[ci]) - log(lower[ci])) / (2 * zcrit)
    method[ci] <- "reported_hr_ci"
    msurv_ci_asymmetry_warning(log(hr), log(lower), log(upper), ci, "log")
  }
  if (any(oe_route)) {
    if (any(!is.finite(oe[oe_route])) || any(!is.finite(v[oe_route]) | v[oe_route] <= 0)) {
      stop("`oe` must be finite and `v` must be finite and positive.", call. = FALSE)
    }
    yi[oe_route] <- oe[oe_route] / v[oe_route]
    sei[oe_route] <- 1 / sqrt(v[oe_route])
    method[oe_route] <- "logrank_oe_v"
  }
  if (any(z_route)) {
    if (any(!is.finite(logrank_z[z_route])) || any(!is.finite(v[z_route]) | v[z_route] <= 0)) {
      stop("`logrank_z` must be finite and `v` must be finite and positive.", call. = FALSE)
    }
    sei[z_route] <- 1 / sqrt(v[z_route])
    yi[z_route] <- logrank_z[z_route] * sei[z_route]
    method[z_route] <- "logrank_z_v"
  }
  if (any(p_route)) {
    valid <- is.finite(p_value[p_route]) & p_value[p_route] > 0 & p_value[p_route] <= 1 &
      is.finite(events[p_route]) & events[p_route] > 0 &
      is.finite(allocation_ratio[p_route]) & allocation_ratio[p_route] > 0 &
      logrank_sign[p_route] %in% c(-1, 1)
    if (!all(valid)) stop("The p-value route requires `0 < p_value <= 1`, positive events/allocation ratio, and `logrank_sign` equal to -1 or 1.", call. = FALSE)
    approx_v <- events[p_route] * allocation_ratio[p_route] / (1 + allocation_ratio[p_route])^2
    z <- stats::qnorm(p_value[p_route] / 2, lower.tail = FALSE) * logrank_sign[p_route]
    sei[p_route] <- 1 / sqrt(approx_v)
    yi[p_route] <- z * sei[p_route]
    method[p_route] <- "logrank_p_events_approximation"
  }

  reverse <- direction == "comparator_vs_experimental"
  yi[reverse] <- -yi[reverse]
  direction[] <- "experimental_vs_comparator"
  dat <- data.frame(study = study, yi = yi, sei = sei, vi = sei^2,
    extraction_method = method, direction = direction, stringsAsFactors = FALSE
  )
  metadata <- msurv_estimand_metadata(
    n, outcome, experimental, comparator, population, adjusted,
    study_id = if (is.null(study_id)) study else study_id,
    comparison_id = comparison_id,
    shared_control_id = shared_control_id, effect_id = effect_id
  )
  msurv_bind_metadata(dat, metadata)
}
