#' Reconstruct Individual Data From a Published Kaplan-Meier Curve
#'
#' Implements the algorithm of Guyot et al. (2012) to recover approximate
#' individual time-to-event data for one arm from digitised Kaplan-Meier
#' coordinates, the published numbers at risk and, optionally, the total
#' number of events.
#'
#' Digitised points are cleaned before reconstruction: missing values are
#' dropped, negative times are set to 0, points are sorted by time, survival is clipped to `[0, 1]` and
#' forced to be non-increasing, the origin `(0, 1)` is added if absent, and a
#' point is inserted at every risk-table time not already digitised.
#'
#' Within each risk-table interval, censoring is assumed uniform and the
#' number censored is tuned until the reconstructed number at risk matches the
#' published one. In the last interval the censoring rate is carried forward
#' from earlier intervals, or tuned to match `totevents` when supplied.
#' Because `totevents` only acts on the last interval, the reconstructed
#' total can still differ slightly from it when earlier intervals split their
#' losses between events and censoring differently from the truth.
#'
#' **Rare events.** The reconstruction recovers the events implied by the
#' digitised drops, `n at risk x (1 - S(t_j) / S(t_(j-1)))` rounded at each
#' point, and on an exact Kaplan-Meier input it reproduces the true events
#' even when survival stays above 0.99. On a rare-event curve each event moves
#' survival by about `1 / n`, below the resolution of most digitisations (with
#' 70,000 patients, a survival error of 0.0001 is 7 events), so a few percent
#' of the events can be missing, typically when the curve flattens between
#' digitised points or is digitised short of the end of follow-up. This is a
#' limit of the input, not of the algorithm: `totevents` can only add the
#' missing events inside the last risk-table interval, and a warning reports
#' the remaining difference. Digitise densely where the curve steps, out to
#' the last risk-table time, and check `sum(ipd$status)` against the
#' published events.
#'
#' Two departures from the published code are deliberate: when the last
#' interval holds a single digitised point no censoring is placed in it (the
#' original indexing wrote over the previous point), and censoring counts
#' carried forward are the clipped, non-negative ones.
#'
#' @param time Digitised times, in the curve's time unit.
#' @param surv Digitised survival probabilities on the 0 to 1 scale.
#' @param trisk Times at which numbers at risk are reported. The first must be
#'   0.
#' @param nrisk Numbers at risk at `trisk`.
#' @param totevents Optional total number of events in the arm.
#' @param maxiter Maximum number of censoring adjustments per interval.
#'
#' @return A data frame of class `kmipd` with columns `time` and `status`
#'   (1 = event, 0 = censored), one row per reconstructed patient.
#'
#' @references Guyot P, Ades AE, Ouwens MJ, Welton NJ. Enhanced secondary
#'   analysis of survival data: reconstructing the data from published
#'   Kaplan-Meier survival curves. BMC Medical Research Methodology.
#'   2012;12:9.
#'
#' @examples
#' km <- data.frame(
#'   time = c(0, 2, 4, 6, 8, 10, 12),
#'   surv = c(1, 0.90, 0.78, 0.66, 0.58, 0.50, 0.45)
#' )
#' ipd <- reconstructkm(km$time, km$surv, trisk = c(0, 4, 8, 12),
#'   nrisk = c(100, 75, 52, 30))
#' table(ipd$status)
#' @export
reconstructkm <- function(time, surv, trisk, nrisk, totevents = NULL,
                          maxiter = 1000L) {
  if (length(time) != length(surv)) {
    stop("`time` and `surv` must have the same length.", call. = FALSE)
  }
  if (length(trisk) != length(nrisk) || length(trisk) < 1L) {
    stop("`trisk` and `nrisk` must have the same, non-zero length.",
      call. = FALSE)
  }
  if (any(!is.finite(trisk)) || any(!is.finite(nrisk)) || any(nrisk < 0)) {
    stop("`trisk` and `nrisk` must be finite and `nrisk` non-negative.",
      call. = FALSE)
  }
  if (trisk[1] != 0) {
    stop("The first risk-table time must be 0.", call. = FALSE)
  }
  if (is.unsorted(trisk, strictly = TRUE) || is.unsorted(rev(nrisk))) {
    stop("`trisk` must increase and `nrisk` must not increase.", call. = FALSE)
  }
  if (length(maxiter) != 1L || !is.finite(maxiter) || maxiter < 1) {
    stop("`maxiter` must be a single number of at least 1.", call. = FALSE)
  }
  if (!is.null(totevents) &&
      (length(totevents) != 1L || !is.finite(totevents) || totevents < 0)) {
    stop("`totevents` must be a single non-negative number.", call. = FALSE)
  }

  km <- msurv_clean_km(time, surv, trisk)
  t_s <- km$time
  s <- km$surv
  nrisk <- round(nrisk)
  n_int <- length(trisk)

  # Risk-table times after the last digitised point carry no curve data.
  inside <- trisk <= max(t_s)
  if (any(!inside & nrisk > 0)) {
    warning(sprintf(paste0(
      "Risk-table times %s lie after the last digitised point and were dropped; ",
      "patients still at risk there are censored at the last point. Digitise ",
      "the curve out to the last risk-table time to keep that follow-up."),
      paste(trisk[!inside & nrisk > 0], collapse = ", ")), call. = FALSE)
  }
  trisk <- trisk[inside]
  nrisk <- nrisk[inside]
  n_int <- length(trisk)

  # Index range of digitised points inside each risk-table interval.
  lower <- vapply(trisk, function(x) min(which(t_s >= x)), numeric(1))
  lower <- as.integer(lower)
  upper <- c(lower[-1] - 1L, length(t_s))
  keep <- lower <= length(t_s) & lower <= upper
  if (!all(keep)) {
    trisk <- trisk[keep]
    nrisk <- nrisk[keep]
    lower <- lower[keep]
    upper <- upper[keep]
    n_int <- length(trisk)
  }
  n_t <- upper[n_int]

  n_censor <- numeric(n_int)
  n_hat <- rep(nrisk[1] + 1, n_t + 1L)
  cen <- numeric(n_t)
  d <- numeric(n_t)
  km_hat <- rep(1, n_t)
  last_i <- rep(1L, n_int)

  spread_censoring <- function(nc, from, to, idx_lo, idx_hi) {
    out <- numeric(idx_hi - idx_lo + 1L)
    if (nc <= 0) return(out)
    cen_t <- from + seq_len(nc) * (to - from) / (nc + 1)
    breaks <- t_s[idx_lo:(idx_hi + 1L)]
    for (j in seq_along(out)) {
      lo_b <- breaks[j]
      hi_b <- breaks[j + 1L]
      out[j] <- if (j == 1L) {
        sum(cen_t >= lo_b & cen_t <= hi_b)
      } else {
        sum(cen_t > lo_b & cen_t <= hi_b)
      }
    }
    out
  }

  run_interval <- function(i, last, first_interval) {
    n_hat[lower[i]] <<- nrisk[i]
    for (k in lower[i]:upper[i]) {
      if (first_interval && k == lower[i]) {
        d[k] <<- 0
        km_hat[k] <<- 1
      } else {
        d[k] <<- if (km_hat[last] > 0 && n_hat[k] > 0) {
          max(0, round(n_hat[k] * (1 - s[k] / km_hat[last])))
        } else {
          0
        }
        d[k] <<- min(d[k], max(n_hat[k], 0))
        km_hat[k] <<- if (n_hat[k] > 0) {
          km_hat[last] * (1 - d[k] / n_hat[k])
        } else {
          km_hat[last]
        }
      }
      n_hat[k + 1L] <<- n_hat[k] - d[k] - cen[k]
      if (n_hat[k + 1L] < 0) {
        n_hat[k + 1L] <<- 0
        cen[k] <<- max(n_hat[k] - d[k], 0)
      }
      if (d[k] != 0) last <- k
    }
    last
  }

  # Intervals with a published number at risk at both ends.
  if (n_int > 1L) {
    for (i in seq_len(n_int - 1L)) {
      n_censor[i] <- round(nrisk[i] * s[lower[i + 1L]] / s[lower[i]] -
        nrisk[i + 1L])
      if (!is.finite(n_censor[i])) n_censor[i] <- 0
      seen <- numeric(0)
      best <- list(gap = Inf)
      for (iter in seq_len(maxiter)) {
        n_censor[i] <- min(max(n_censor[i], 0), nrisk[i])
        cen[lower[i]:upper[i]] <- spread_censoring(n_censor[i],
          t_s[lower[i]], t_s[lower[i + 1L]], lower[i], upper[i])
        last <- run_interval(i, last_i[i], i == 1L)
        gap <- n_hat[lower[i + 1L]] - nrisk[i + 1L]
        if (abs(gap) < best$gap) {
          best <- list(gap = abs(gap), nc = n_censor[i])
        }
        done <- gap == 0 || (gap < 0 && n_censor[i] == 0)
        if (done || n_censor[i] %in% seen) break
        seen <- c(seen, n_censor[i])
        n_censor[i] <- n_censor[i] + gap
      }
      if (!done) {
        n_censor[i] <- best$nc
        cen[lower[i]:upper[i]] <- spread_censoring(n_censor[i],
          t_s[lower[i]], t_s[lower[i + 1L]], lower[i], upper[i])
        last <- run_interval(i, last_i[i], i == 1L)
        gap <- n_hat[lower[i + 1L]] - nrisk[i + 1L]
        if (gap > 0) {
          # Patients the interval could not account for are censored at its
          # end, so the output stays consistent with the published risk set.
          cen[upper[i]] <- cen[upper[i]] + gap
          n_hat[lower[i + 1L]] <- nrisk[i + 1L]
          warning(sprintf(paste0(
            "Interval starting at time %s did not converge; %d patients were ",
            "censored at its end to match the next number at risk."),
            format(trisk[i]), as.integer(gap)), call. = FALSE)
        }
      }
      if (n_hat[lower[i + 1L]] < nrisk[i + 1L]) {
        warning(sprintf(paste0("The digitised drops imply %d patients at risk at time %s, ",
          "fewer than the published %d; the reconstruction continues from %d. Check the ",
          "digitisation of this interval."), as.integer(n_hat[lower[i + 1L]]), format(trisk[i + 1L]),
          as.integer(nrisk[i + 1L]), as.integer(n_hat[lower[i + 1L]])), call. = FALSE)
        nrisk[i + 1L] <- n_hat[lower[i + 1L]]
      }
      last_i[i + 1L] <- last
    }
  }

  # Last interval: no published number at risk at its end.
  li <- n_int
  # The initial guess is capped at the number at risk (Guyot step 6); the
  # total-events adjustment is not (step 8), and run_interval() removes any
  # censorings in excess of the patients still at risk.
  fit_last <- function(nc, cap = nrisk[li]) {
    nc <- min(max(round(nc), 0), cap)
    cen[lower[li]:upper[li]] <<- 0
    if (nc > 0 && upper[li] > lower[li]) {
      cen[lower[li]:(upper[li] - 1L)] <<- spread_censoring(nc,
        t_s[lower[li]], t_s[upper[li]], lower[li], upper[li] - 1L)
    }
    run_interval(li, last_i[li], li == 1L)
    nc
  }
  if (n_int > 1L && t_s[upper[n_int - 1L]] > t_s[lower[1]]) {
    n_censor[li] <- round(sum(n_censor[seq_len(n_int - 1L)]) *
      (t_s[upper[li]] - t_s[lower[li]]) /
      (t_s[upper[n_int - 1L]] - t_s[lower[1]]))
  } else {
    n_censor[li] <- 0
  }
  n_censor[li] <- fit_last(n_censor[li])

  if (!is.null(totevents)) {
    sum_before <- if (n_int > 1L) sum(d[seq_len(upper[n_int - 1L])]) else 0
    if (n_int > 1L && sum_before >= totevents) {
      # Guyot: no events or censorings inside the last interval; everyone
      # left is censored at the last digitised time.
      n_censor[li] <- 0
      cen[lower[li]:upper[li]] <- 0
      d[lower[li]:upper[li]] <- 0
    } else {
      seen <- numeric(0)
      for (iter in seq_len(maxiter)) {
        sumd <- sum(d[seq_len(n_t)])
        gap <- sumd - totevents
        if (gap == 0 || (gap < 0 && n_censor[li] == 0) ||
            n_censor[li] %in% seen) {
          break
        }
        seen <- c(seen, n_censor[li])
        n_censor[li] <- fit_last(n_censor[li] + gap, cap = Inf)
      }
    }
    got <- sum(d[seq_len(n_t)])
    if (got != totevents) {
      warning(sprintf(paste0("The reconstruction has %d events, not the ",
        "reported %d: `totevents` can only be matched within the last ",
        "risk-table interval."), as.integer(got), as.integer(totevents)),
        call. = FALSE)
    }
  }

  # Expand counts to one row per patient.
  n0 <- nrisk[1]
  ev_time <- rep(t_s[seq_len(n_t)], d[seq_len(n_t)])
  mid <- c((t_s[-n_t] + t_s[-1]) / 2, t_s[n_t])
  cen_time <- rep(mid, cen[seq_len(n_t)])
  n_rest <- max(n0 - length(ev_time) - length(cen_time), 0)
  out <- data.frame(
    time = c(ev_time, cen_time, rep(t_s[n_t], n_rest)),
    status = c(rep(1L, length(ev_time)), rep(0L, length(cen_time) + n_rest))
  )
  out <- out[seq_len(min(nrow(out), n0)), , drop = FALSE]
  out <- out[order(out$time, -out$status), , drop = FALSE]
  rownames(out) <- NULL
  class(out) <- c("kmipd", "data.frame")
  out
}

msurv_clean_km <- function(time, surv, trisk) {
  ok <- is.finite(time) & is.finite(surv)
  time <- time[ok]
  surv <- pmin(pmax(surv[ok], 0), 1)
  # Digitising error can place points slightly before the origin.
  time <- pmax(time, 0)
  ord <- order(time, -surv)
  time <- time[ord]
  surv <- cummin(surv[ord])
  if (!length(time) || time[1] > 0 || surv[1] < 1) {
    time <- c(0, time)
    surv <- c(1, surv)
  }
  surv[time == 0] <- 1
  extra <- setdiff(trisk[trisk <= max(time)], time)
  if (length(extra)) {
    s_extra <- vapply(extra, function(x) min(surv[time <= x]), numeric(1))
    time <- c(time, extra)
    surv <- c(surv, s_extra)
    ord <- order(time, -surv)
    time <- time[ord]
    surv <- cummin(surv[ord])
  }
  dup <- duplicated(data.frame(time, surv))
  list(time = time[!dup], surv = surv[!dup])
}

#' Study-Level Survival Contrasts From Individual Data
#'
#' Computes one treatment contrast per study from individual or reconstructed
#' time-to-event data: the Cox hazard ratio, the restricted mean survival time
#' (RMST) difference at `tau`, or the Kaplan-Meier survival difference at
#' `t`. The output feeds directly into [metahr()], [metarmstdiff()] or
#' [metasurvdiff()].
#'
#' RMST and its variance follow the Kaplan-Meier area formula used by
#' `survRM2`. Survival at `t` uses Greenwood's variance. The hazard ratio is
#' from a Cox model with Efron ties.
#'
#' @param data A data frame with one row per patient.
#' @param measure One of `"hr"`, `"rmstdiff"` or `"survdiff"`.
#' @param experimental Value of `arm` that identifies the experimental arm.
#'   The other arm of the study is the comparator. A study with more than two
#'   arms stops: keep the two arms to compare.
#' @param tau RMST truncation time. One value, or one per study (matched by
#'   name when `tau` is named, otherwise in order of first appearance of each
#'   study in `data`). Required for `"rmstdiff"`; [commontau()] gives a safe
#'   common choice.
#' @param t Time point for `"survdiff"`.
#' @param time,status,arm,study Column names in `data`.
#' @param nonconverged For `"hr"`: what to do with a study whose Cox fit does
#'   not converge (typically all events in one arm, so the log HR runs off to
#'   infinity with a huge SE). `"keep"` (default) returns the Cox estimate as
#'   is; `"logrank"` replaces it by the Peto log-rank estimate
#'   `log HR = (O - E) / V`, `SE = 1 / sqrt(V)` from [survival::survdiff()],
#'   the same as `metahr(oe = , v = )`. Either way the study is flagged in the
#'   `converged` column and a warning names it.
#'
#' @return A data frame with `study`, `estimate`, `se`, and the arm-level
#'   estimates when relevant (`experimental_estimate`, `comparator_estimate`,
#'   `experimental_se`, `comparator_se`). For `"hr"`, `estimate` is the log
#'   hazard ratio and `se` its standard error, as taken by
#'   `metahr(log_hr = , se = )`; the column `hr` gives the hazard ratio,
#'   `converged` is `FALSE` when the Cox fit did not converge, and `method` is
#'   `"cox"` or `"logrank"` (the estimator used for that row).
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(
#'   study = rep(c("A", "B"), each = 200),
#'   arm = rep(rep(c("trt", "ctl"), each = 100), 2),
#'   time = rexp(400, rate = 0.1),
#'   status = rbinom(400, 1, 0.8)
#' )
#' ipdcontrast(d, "rmstdiff", experimental = "trt", tau = commontau(d))
#' @export
ipdcontrast <- function(data, measure = c("hr", "rmstdiff", "survdiff"),
                        experimental, tau = NULL, t = NULL,
                        time = "time", status = "status", arm = "arm",
                        study = "study", nonconverged = c("keep", "logrank")) {
  measure <- match.arg(measure)
  nonconverged <- match.arg(nonconverged)
  if (missing(experimental) || length(experimental) != 1L) {
    stop("`experimental` must name the experimental arm.", call. = FALSE)
  }
  needed <- c(time, status, arm, study)
  miss <- setdiff(needed, names(data))
  if (length(miss)) {
    stop("Missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  data[[status]] <- msurv_status(data[[time]], data[[status]])
  is_trt <- msurv_trt(data[[arm]], data[[study]], experimental)
  studies <- unique(as.character(data[[study]]))
  k <- length(studies)
  if (measure == "rmstdiff") {
    if (is.null(tau)) {
      stop("`tau` is required for RMST; see `commontau()`.", call. = FALSE)
    }
    if (!is.null(names(tau)) && all(studies %in% names(tau))) {
      tau <- unname(tau[studies])
    } else if (length(tau) %in% c(1L, k)) {
      tau <- rep_len(unname(tau), k)
    } else {
      stop("`tau` must have length 1, one value per study, or names matching the studies.",
        call. = FALSE)
    }
  }
  if (measure == "survdiff") {
    if (is.null(t) || length(t) != 1L) {
      stop("A single `t` is required for survival differences.",
        call. = FALSE)
    }
  }

  rows <- lapply(seq_len(k), function(j) {
    sj <- as.character(data[[study]]) == studies[j]
    dj <- data[sj, , drop = FALSE]
    trt <- is_trt[sj]
    if (!any(trt) || all(trt)) {
      stop("Study ", studies[j], " does not contain both arms.",
        call. = FALSE)
    }
    tt <- dj[[time]]
    ss <- dj[[status]]
    if (measure == "hr") {
      # coxph only warns when the partial likelihood has no finite maximum; turn
      # that warning into a per-study flag.
      ok <- TRUE
      fit <- withCallingHandlers(
        survival::coxph(survival::Surv(tt, ss) ~ as.integer(trt), ties = "efron"),
        warning = function(w) {ok <<- FALSE; invokeRestart("muffleWarning")})
      b <- unname(stats::coef(fit))
      se <- sqrt(unname(fit$var[1, 1]))
      ok <- ok && is.finite(b) && is.finite(se)
      how <- "cox"
      if (!ok && nonconverged == "logrank") {
        lr <- survival::survdiff(survival::Surv(tt, ss) ~ as.integer(trt))
        v <- lr$var[2, 2]
        b <- (lr$obs[2] - lr$exp[2]) / v
        se <- 1 / sqrt(v)
        how <- "logrank"
      }
      return(data.frame(study = studies[j], estimate = b, se = se, hr = exp(b),
        converged = ok, method = how))
    }
    fe <- if (measure == "rmstdiff") {
      msurv_km_rmst(tt[trt], ss[trt], tau[j])
    } else {
      msurv_km_at(tt[trt], ss[trt], t)
    }
    fc <- if (measure == "rmstdiff") {
      msurv_km_rmst(tt[!trt], ss[!trt], tau[j])
    } else {
      msurv_km_at(tt[!trt], ss[!trt], t)
    }
    se_j <- sqrt(fe$se^2 + fc$se^2)
    if (se_j == 0) {
      warning("Study ", studies[j], ": the contrast has zero estimated variance ",
        "(no events before the time point in either arm, or survival at 0); its ",
        "SE is set to NA.", call. = FALSE)
      se_j <- NA_real_
    }
    data.frame(study = studies[j], estimate = fe$est - fc$est,
      se = se_j,
      experimental_estimate = fe$est, comparator_estimate = fc$est,
      experimental_se = fe$se, comparator_se = fc$se)
  })
  out <- do.call(rbind, rows)
  if (measure == "hr" && !all(out$converged)) {
    warning("Cox fit did not converge for ", paste(out$study[!out$converged], collapse = ", "),
      " (all events in one arm or too few events); ",
      if (nonconverged == "keep") "the estimate is unreliable, see `nonconverged = \"logrank\"`."
      else "the log-rank (O - E) / V estimate is used instead.", call. = FALSE)
  }
  if (measure == "rmstdiff") out$tau <- tau
  if (measure == "survdiff") out$time <- t
  attr(out, "measure") <- measure
  out
}

#' Common RMST Truncation Time Across Studies
#'
#' Returns the largest truncation time at which RMST is estimable in every arm
#' of every study: the minimum, over studies and arms, of each arm's largest
#' observed time (the default rule of `survRM2`). This is conservative when an
#' arm's last observation is an event, since survival is then 0 and RMST could
#' be extended. Using one common `tau` keeps the pooled RMST difference
#' interpretable as a single estimand.
#'
#' @param data A data frame with one row per patient.
#' @param time,arm,study Column names in `data`.
#'
#' @return A single positive number.
#' @examples
#' set.seed(1)
#' d <- data.frame(study = rep(c("A", "B", "C"), each = 200), arm = rep(0:1, 300),
#'                 time = rexp(600, rep(c(.10, .07), 300)), status = 1)
#' commontau(d)
#' @export
commontau <- function(data, time = "time", arm = "arm", study = "study") {
  ok <- !is.na(data[[time]])
  key <- interaction(data[[study]][ok], data[[arm]][ok], drop = TRUE)
  min(tapply(data[[time]][ok], key, max))
}

# same status coding as survival::Surv(): 0/1, FALSE/TRUE, or 1/2 (2 = event)
msurv_status <- function(time, status) {
  s <- as.numeric(status)
  if (anyNA(s) || anyNA(time)) stop("`time` and `status` must not be missing.", call. = FALSE)
  if (all(s %in% 1:2) && any(s == 2)) s <- s - 1
  if (!all(s %in% 0:1)) stop("`status` must be coded 0/1, FALSE/TRUE or 1/2.", call. = FALSE)
  s
}

# experimental-arm indicator; stops rather than merge the arms of a multi-arm study into one comparator
msurv_trt <- function(arm, study, experimental) {
  arm <- as.character(arm); study <- as.character(study)
  if (anyNA(arm) || anyNA(study)) stop("`arm` and `study` must not be missing.", call. = FALSE)
  n <- tapply(arm, study, function(a) length(unique(a)))
  if (any(n > 2)) {
    stop("Each study must have two arms; keep the two arms to compare in: ",
      paste(names(n)[n > 2], collapse = ", "), call. = FALSE)
  }
  arm == as.character(experimental)
}

msurv_km_table <- function(time, status) {
  ut <- sort(unique(time[status == 1]))
  n <- vapply(ut, function(x) sum(time >= x), numeric(1))
  d <- vapply(ut, function(x) sum(time == x & status == 1), numeric(1))
  list(time = ut, n = n, d = d, surv = cumprod(1 - d / n))
}

msurv_km_at <- function(time, status, t) {
  tab <- msurv_km_table(time, status)
  if (t > max(time)) {
    stop("`t` is beyond the last follow-up time of an arm.", call. = FALSE)
  }
  use <- tab$time <= t
  s <- if (any(use)) tab$surv[max(which(use))] else 1
  g <- sum((tab$d / (tab$n * (tab$n - tab$d)))[use & tab$n > tab$d])
  list(est = s, se = s * sqrt(g))
}

msurv_km_rmst <- function(time, status, tau) {
  if (tau > max(time)) {
    stop("`tau` is beyond the last follow-up time of an arm; ",
      "see `commontau()`.", call. = FALSE)
  }
  tab <- msurv_km_table(time, status)
  use <- tab$time <= tau
  tj <- c(0, tab$time[use], tau)
  sj <- c(1, tab$surv[use])
  area <- diff(tj) * sj
  est <- sum(area)
  if (!any(use)) return(list(est = est, se = 0))
  # Area under the curve from each event time to tau.
  a_j <- rev(cumsum(rev(area)))[-1]
  nj <- tab$n[use]
  dj <- tab$d[use]
  w <- ifelse(nj > dj, dj / (nj * (nj - dj)), 0)
  list(est = est, se = sqrt(sum(a_j^2 * w)))
}
