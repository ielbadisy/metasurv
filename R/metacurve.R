#' Pooled RMST or survival difference as a function of the horizon
#'
#' Pools the study contrasts of [ipdcontrast()] at each horizon of a grid, with
#' the same model and interval settings at every horizon, so that the
#' dependence of the estimand on \eqn{\tau} (RMST) or \eqn{t} (survival) is
#' shown rather than hidden in the choice of one horizon, as Wei et al. (2015,
#' Figures 3 and 5) did for the RMST difference.
#'
#' @param data Individual participant data, reported or reconstructed with
#'   [reconstructkm()], one row per participant.
#' @param measure `"rmstdiff"` or `"survdiff"`.
#' @param experimental Value of `arm` that identifies the experimental arm.
#' @param horizons Increasing horizons. Default: 40 equally spaced values up to
#'   [commontau()], the largest horizon reached by every arm.
#' @param time,status,arm,study Column names in `data`.
#' @param ... Passed to [metarmstdiff()] or [metasurvdiff()] at every horizon
#'   (model, `methodtau`, `hakn`, `outcome`, `time_unit`, ...).
#' @return A data frame of class `metacurve`, one row per horizon: `horizon`,
#'   `k`, `estimate`, `lower`, `upper` (the confidence interval of the model
#'   used: random effects when fitted, fixed effect otherwise) and `tau2`.
#'   Horizons where a study has no finite positive SE, such as horizons before
#'   its first event, have `NA` estimates; any other error stops. The intervals are
#'   pointwise, not a simultaneous band. Attributes: `measure`, `model`,
#'   `time_unit` and `warnings` (the distinct warnings of all fits).
#' @references Wei Y, Royston P, Tierney JF, Parmar MKB. Meta-analysis of
#'   time-to-event outcomes from randomized trials using restricted mean
#'   survival time: application to individual participant data. Stat Med.
#'   2015;34:2881-2898.
#' @seealso [plot.metacurve()], [commontau()], [ipdcontrast()]
#' @examples
#' set.seed(1)
#' d <- data.frame(study = rep(c("A", "B", "C"), each = 200), arm = rep(0:1, 300),
#'                 time = rexp(600, rep(c(.10, .07), 300)), status = 1)
#' cv <- metacurve(d, "rmstdiff", experimental = 1, horizons = 1:8, time_unit = "months")
#' cv
#' plot(cv)
#' @export
metacurve <- function(data, measure = c("rmstdiff", "survdiff"), experimental, horizons = NULL,
                      time = "time", status = "status", arm = "arm", study = "study", ...) {
  measure <- match.arg(measure)
  if (is.null(horizons)) {
    horizons <- seq(0, commontau(data, time = time, arm = arm, study = study), length.out = 41)[-1]
  }
  warn <- character()
  cols <- list(time = time, status = status, arm = arm, study = study)
  one <- function(h) withCallingHandlers({
    e <- do.call(ipdcontrast, c(list(data, measure, experimental), cols,
      if (measure == "rmstdiff") list(tau = h) else list(t = h)))
    # a study with no event yet, or none left at risk, has no usable SE, so that horizon has no fit
    if (!all(is.finite(e$se) & e$se > 0)) return(list(row = c(nrow(e), NA, NA, NA, NA), fit = NULL))
    a <- list(estimate = e$estimate, se = e$se, study = e$study, ...)
    f <- if (measure == "rmstdiff") do.call(metarmstdiff, c(a, tau = h))
      else do.call(metasurvdiff, c(a, time = h))
    m <- if (is.null(f$random)) f$fixed else f$random
    list(row = c(nrow(e), m$estimate, m$ci, if (is.null(m$tau2)) 0 else m$tau2), fit = f)
  }, warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
  r <- lapply(horizons, one)
  out <- data.frame(horizon = horizons, do.call(rbind, lapply(r, `[[`, "row")))
  names(out)[-1] <- c("k", "estimate", "lower", "upper", "tau2")
  f <- Filter(Negate(is.null), lapply(r, `[[`, "fit"))
  if (!length(f)) stop("The model could not be fitted at any horizon.", call. = FALSE)
  f <- f[[1]]
  structure(out, class = c("metacurve", "data.frame"), measure = f$measure,
    model = if (is.null(f$random)) "fixed effect" else "random effects",
    time_unit = f$data$time_unit[1], warnings = unique(warn))
}

#' @export
print.metacurve <- function(x, digits = 3, ...) {
  cat(sprintf("%s by horizon (%s, pointwise confidence intervals)\n", attr(x, "measure"), attr(x, "model")))
  print(format(as.data.frame(x), digits = digits), row.names = FALSE, ...)
  invisible(x)
}

#' Plot a pooled contrast against the horizon
#'
#' Draws the pooled estimate of a [metacurve()] object as a line with its
#' pointwise confidence interval as a band, from 0 at horizon 0, and a
#' reference line at no difference.
#'
#' @param x A `metacurve` object.
#' @param xlab,ylab Axis labels; by default built from the time unit and the
#'   measure.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' d <- data.frame(study = rep(c("A", "B", "C"), each = 200), arm = rep(0:1, 300),
#'                 time = rexp(600, rep(c(.10, .07), 300)), status = 1)
#' plot(metacurve(d, "survdiff", experimental = 1, horizons = 2:8, time_unit = "months"))
#' @export
plot.metacurve <- function(x, xlab = NULL, ylab = NULL, style = NULL, ...) {
  st <- msurv_style(style)
  u <- attr(x, "time_unit")
  un <- function(s) if (is.na(u) || u == "unspecified") s else sprintf("%s (%s)", s, u)
  m <- attr(x, "measure")
  if (is.null(xlab)) xlab <- un("Horizon")
  if (is.null(ylab)) {
    ylab <- if (startsWith(m, "RMST")) un(paste("Pooled", m))
      else paste("Pooled", sub("^fixed-time ", "", tolower(m)))
  }
  # both contrasts are 0 at horizon 0
  d <- rbind(data.frame(horizon = 0, k = NA, estimate = 0, lower = 0, upper = 0, tau2 = NA),
    as.data.frame(x)[x$horizon > 0, ])
  ok <- is.finite(d$estimate)
  op <- graphics::par(family = st$family); on.exit(graphics::par(op))
  graphics::plot(d$horizon, d$estimate, type = "n", ylim = range(0, d$lower[ok], d$upper[ok]),
    xlim = range(0, d$horizon), xlab = xlab, ylab = ylab, las = 1, ...)
  graphics::polygon(c(d$horizon[ok], rev(d$horizon[ok])), c(d$lower[ok], rev(d$upper[ok])),
    col = grDevices::adjustcolor(st$band, 0.45), border = NA)
  graphics::abline(h = 0, lty = 2, col = st$refline, lwd = st$lwd)
  graphics::lines(d$horizon[ok], d$estimate[ok], col = st$diamond, lwd = 2 * st$lwd)
  invisible(x)
}
