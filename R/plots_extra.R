#' Funnel Plot for `metasurv` Objects
#'
#' Plots the study effects (analysis scale) against their standard errors,
#' with the standard error axis reversed so that the most precise studies are
#' at the top. Optional elements: pseudo confidence limits `center +/- z * se`
#' around the pooled estimate, and contour enhancement (Peters et al. 2008),
#' which shades the regions where a study would be statistically significant
#' against the null value at the given levels. Contours help to judge whether
#' missing studies would sit in regions of non-significance, which is what
#' publication bias predicts. Ratio measures are labelled on the natural
#' scale.
#'
#' Applied to the result of [trimfill()], the imputed studies are drawn as open
#' circles and the centre is the filled estimate.
#'
#' @param x A fitted `metasurv` object, or a `trimfill.metasurv` object.
#' @param model Model whose estimate is the centre line.
#' @param contours Optional confidence levels for contour enhancement, for
#'   example `c(0.90, 0.95, 0.99)`.
#' @param pseudo Draw the pseudo confidence limits around the centre.
#' @param studlab Label the points with the study names.
#' @param backtransf Label ratio measures on the natural scale.
#' @param xlab,ylab,main Axis labels and title.
#' @param legend Add a legend for the contours.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to [graphics::plot()].
#'
#' @return Invisibly, a list with the plotted data and settings.
#' @export
funnel.metasurv <- function(x, model = NULL, contours = NULL, pseudo = TRUE,
                            studlab = FALSE, backtransf = TRUE, xlab = NULL,
                            ylab = "Standard error", main = NULL, legend = TRUE,
                            style = NULL, ...) {
  msurv_funnel(x, model = model, contours = contours, pseudo = pseudo,
    studlab = studlab, backtransf = backtransf, xlab = xlab, ylab = ylab,
    main = main, legend = legend, style = style, ...)
}

msurv_funnel <- function(x, model = NULL, filled = NULL, contours = NULL, pseudo = TRUE,
                         studlab = FALSE, backtransf = TRUE, xlab = NULL,
                         ylab = "Standard error", main = NULL, legend = TRUE,
                         style = NULL, ...) {
  st <- msurv_style(style)
  lwd <- st$lwd
  op <- graphics::par(family = st$family)
  on.exit(graphics::par(op), add = TRUE)
  which_model <- msurv_preferred_model(x, model)
  center <- x[[which_model]]$estimate
  if (is.null(filled)) filled <- rep(FALSE, x$k)
  se_max <- max(x$sei) * 1.05
  log_axis <- isTRUE(backtransf) && identical(x$transform, "exp")
  zc <- stats::qnorm((1 + x$level) / 2)
  if (!is.null(contours)) {
    contours <- sort(contours, decreasing = TRUE)
    lapply(contours, msurv_assert_probability, arg = "contours")
  }
  zmax <- max(c(zc, if (!is.null(contours)) stats::qnorm((1 + contours) / 2)))
  xr <- range(c(x$yi, center + c(-1, 1) * zc * se_max, if (!is.null(contours)) c(-1, 1) * zmax * se_max))

  graphics::plot(x$yi, x$sei, type = "n", xlim = xr, ylim = c(se_max, 0),
    xaxt = if (log_axis) "n" else "s",
    xlab = if (is.null(xlab)) (if (log_axis) x$natural_scale else x$analysis_scale) else xlab,
    ylab = ylab, main = if (is.null(main)) sprintf("Funnel plot: %s", x$measure) else main, ...)
  if (log_axis) {
    tk <- msurv_axis_ticks(xr, TRUE)
    graphics::axis(1, at = tk$at, labels = format(tk$labels, trim = TRUE, drop0trailing = TRUE))
  }
  shades <- NULL
  if (!is.null(contours)) {
    usr <- graphics::par("usr")
    shades <- msurv_contour_cols(st, length(contours))
    graphics::rect(usr[1], usr[3], usr[2], usr[4], col = shades[1], border = NA)
    fills <- c(shades[-1], "white")
    for (j in seq_along(contours)) {
      z <- stats::qnorm((1 + contours[j]) / 2)
      graphics::polygon(c(-z * se_max * 1.2, 0, z * se_max * 1.2), c(se_max * 1.2, 0, se_max * 1.2),
        col = fills[j], border = NA)
    }
    graphics::box()
  }
  if (pseudo) {
    graphics::segments(center, 0, center - zc * se_max, se_max, lty = 3, lwd = lwd)
    graphics::segments(center, 0, center + zc * se_max, se_max, lty = 3, lwd = lwd)
  }
  graphics::abline(v = center, lty = 2, col = st$center, lwd = lwd)
  if (!is.null(contours)) graphics::abline(v = 0, col = st$refline, lwd = lwd)
  graphics::points(x$yi[!filled], x$sei[!filled], pch = 19, col = st$point)
  if (any(filled)) graphics::points(x$yi[filled], x$sei[filled], pch = 21, col = st$point, bg = "white")
  if (studlab) graphics::text(x$yi, x$sei, labels = x$study, pos = 4, cex = 0.7)
  if (!is.null(contours) && legend) {
    a <- 1 - contours
    labs <- c(sprintf("p < %s", format(a[1])),
      if (length(a) > 1) sprintf("%s < p < %s", format(a[-length(a)]), format(a[-1])),
      sprintf("p > %s", format(a[length(a)])))
    graphics::legend("topright", legend = labs, fill = c(shades, "white"), bty = "o",
      bg = "white", cex = 0.75)
  }
  invisible(list(type = "funnel", model = which_model, center = center, yi = x$yi,
    sei = x$sei, filled = filled, contours = contours))
}

# Axis ticks for a forest region on the analysis scale. For ratio measures,
# round natural-scale values, thinned so that labels do not overlap.
msurv_axis_ticks <- function(xa, log_axis, min_gap = diff(xa) / 9) {
  if (!log_axis) {
    # Fewer, wider-spaced ticks when the panel is narrow, so that labels never run together.
    for (n in 5:1) {
      at <- pretty(xa, n = n)
      at <- at[at >= xa[1] - 1e-9 * diff(xa) & at <= xa[2] + 1e-9 * diff(xa)]
      if (length(at) < 3L || min(diff(at)) >= min_gap) break
    }
    return(list(at = at, labels = at))
  }
  # Candidates from coarse to fine: the greedy thinning below keeps the coarser ones first.
  cand <- c(1, 0.1, 10, 0.01, 100, 0.5, 2, 0.2, 5, 0.05, 20, 0.02, 50, 0.25, 4, 0.8, 1.25,
    0.75, 1.5, 0.6, 1.2, 0.9, 1.1, 0.7, 0.4, 3, 0.3)
  ticks <- cand[log(cand) >= xa[1] & log(cand) <= xa[2]]
  if (length(ticks) < 3L) {
    ticks <- signif(exp(pretty(xa, n = 4)), 2)
    ticks <- ticks[log(ticks) >= xa[1] & log(ticks) <= xa[2]]
  }
  keep <- 1 %in% ticks
  out <- if (keep) 1 else ticks[1]
  for (t in setdiff(ticks, out)) {
    if (all(abs(log(t) - log(out)) >= min_gap)) out <- c(out, t)
  }
  out <- sort(out)
  list(at = log(out), labels = out)
}

# Smallest tick spacing (axis units) that keeps labels apart on a forest panel
# of width `width` in a [0, 1] plot window.
msurv_tick_gap <- function(xa, width, cex) {
  lab <- 1.4 * graphics::strwidth("-0.75", cex = cex)
  max(diff(xa) / 9, lab * diff(xa) / width)
}

# Text size that leaves the forest panel at least `minwidth` of the plot width, given the
# total width `tot` of the text columns at size `cex`; never below 60% of `cex`.
msurv_fit_cex <- function(tot, cex, minwidth) {
  cex * min(1, max(0.6, (1 - minwidth) / tot))
}

# Shrink text so that one line fits in one row (one y unit) on a short device.
msurv_fit_rows <- function(cex) {
  h <- graphics::strheight("Mg", cex = cex)
  if (h > 0.7) cex * 0.7 / h else cex
}

# Split a footer at `sep` into lines no wider than the plot (x in [0, 1]).
msurv_wrap <- function(txt, cex, sep = "; ") {
  if (is.null(txt)) return(character())
  parts <- strsplit(txt, sep, fixed = TRUE)[[1]]
  out <- parts[1]
  for (p in parts[-1]) {
    cand <- paste(out[length(out)], p, sep = sep)
    if (graphics::strwidth(cand, cex = cex) <= 1) out[length(out)] <- cand else out <- c(out, p)
  }
  out
}

# Generic row-based forest drawer used by the leave-one-out, cumulative, and
# subgroup forest plots. `rows` has columns label, estimate, lower, upper,
# kind ("study", "pooled", "header"), size, and right-hand text columns.
msurv_rowforest <- function(rows, right, right_labs, left_lab, log_axis, xlab,
                            title, footer = character(), refline = NULL,
                            col.square = NULL, col.diamond = NULL, cex = NULL,
                            style = NULL, minwidth = 0.3) {
  st <- msurv_style(style)
  if (is.null(col.square)) col.square <- st$square
  if (is.null(col.diamond)) col.diamond <- st$diamond
  if (is.null(cex)) cex <- st$cex
  lwd <- st$lwd
  n <- nrow(rows)
  y <- rev(seq_len(n))
  y_head <- n + 1
  op <- graphics::par(mar = c(1, 1, 1, 1), xpd = NA, family = st$family)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
  widths <- function(cex) {
    gap <- graphics::strwidth("MM", cex = cex)
    c(max(graphics::strwidth(c(rows$label, left_lab), cex = cex)) + gap,
      vapply(seq_along(right), function(j) {
        max(graphics::strwidth(c(right[[j]], right_labs[j]), cex = cex)) + gap
      }, numeric(1)))
  }
  cex <- msurv_fit_cex(sum(widths(cex)), cex, minwidth)
  footer <- unlist(lapply(footer, msurv_wrap, cex = cex * 0.85))
  graphics::plot.window(xlim = c(0, 1), ylim = c(-2.5 - length(footer) * 0.8, y_head + 0.6))
  cex <- msurv_fit_rows(cex)
  gap <- graphics::strwidth("MM", cex = cex)
  w <- widths(cex)
  lw <- w[1]
  rw <- w[-1]
  f0 <- lw + gap / 2
  f1 <- 1 - sum(rw) - gap / 2
  right_x <- 1 - c(rev(cumsum(rev(rw))), 0)

  ok <- is.finite(rows$estimate)
  rng <- range(c(rows$lower[ok], rows$upper[ok], 0), finite = TRUE)
  xa <- rng + c(-1, 1) * 0.04 * diff(rng)
  map <- function(v) f0 + (v - xa[1]) / diff(xa) * (f1 - f0)

  graphics::text(0, y_head, left_lab, adj = c(0, 0.5), font = 2, cex = cex)
  graphics::text((f0 + f1) / 2, y_head, title, font = 2, cex = cex)
  for (j in seq_along(right)) {
    graphics::text(right_x[j + 1] - gap / 2, y_head, right_labs[j], adj = c(1, 0.5), font = 2, cex = cex)
  }
  graphics::segments(0, y_head - 0.5, 1, y_head - 0.5, col = st$header, lwd = lwd)
  bold <- ifelse(rows$kind %in% c("pooled", "header"), st$font.pooled, 1)
  graphics::text(ifelse(rows$kind == "study", gap / 2, 0), y, rows$label, adj = c(0, 0.5),
    cex = cex, font = bold)
  for (j in seq_along(right)) {
    graphics::text(right_x[j + 1] - gap / 2, y, right[[j]], adj = c(1, 0.5), cex = cex, font = bold)
  }
  graphics::segments(map(0), 0.4, map(0), y_head - 0.5, col = st$refline, lwd = lwd)
  if (!is.null(refline)) {
    graphics::segments(map(refline), 0.4, map(refline), y_head - 0.5, lty = 2, col = st$poolline, lwd = lwd)
  }
  for (i in which(ok)) {
    if (rows$kind[i] == "pooled") {
      graphics::polygon(map(c(rows$lower[i], rows$estimate[i], rows$upper[i], rows$estimate[i])),
        y[i] + c(0, 0.35, 0, -0.35), col = col.diamond, border = st$border, lwd = lwd)
    } else {
      graphics::segments(map(rows$lower[i]), y[i], map(rows$upper[i]), y[i], col = st$ci, lwd = lwd)
      graphics::points(map(rows$estimate[i]), y[i], pch = 22, bg = col.square, col = col.square,
        cex = cex * rows$size[i])
    }
  }
  tk <- msurv_axis_ticks(xa, log_axis, msurv_tick_gap(xa, f1 - f0, cex * 0.9))
  at <- tk$at
  ticks <- tk$labels
  graphics::segments(f0, 0.2, f1, 0.2, lwd = lwd)
  graphics::segments(map(at), 0.2, map(at), 0, lwd = lwd)
  graphics::text(map(at), -0.45, format(ticks, trim = TRUE, drop0trailing = TRUE), cex = cex * 0.9)
  graphics::text((f0 + f1) / 2, -1.25, xlab, cex = cex)
  for (j in seq_along(footer)) {
    graphics::text(0, -2.05 - (j - 1) * 0.8, footer[j], adj = c(0, 0.5), cex = cex * 0.85)
  }
  invisible(list(rows = rows, xlim = if (log_axis) exp(xa) else xa, log_axis = log_axis,
    ticks = ticks, cex = cex, footer = footer))
}

msurv_fmt_ci <- function(est, lo, hi, log_axis, digits, format = "[%s; %s]") {
  d <- function(v) msurv_pretty_num(if (log_axis) exp(v) else v, digits)
  ifelse(is.finite(est), paste(d(est), sprintf(format, d(lo), d(hi))), "")
}

msurv_seq_forest <- function(tab, fit, labels, left_lab, title, footer, backtransf,
                             digits, full = NULL, xlab = NULL, style = NULL, ...) {
  style <- msurv_style(style)
  log_axis <- isTRUE(backtransf) && identical(fit$transform, "exp")
  rows <- data.frame(label = labels, estimate = tab$estimate, lower = tab$lower,
    upper = tab$upper, kind = "study", size = 1.2, stringsAsFactors = FALSE)
  i2 <- ifelse(is.finite(tab$I2), sprintf("%.0f%%", tab$I2), "")
  if (!is.null(full)) {
    rows <- rbind(rows, data.frame(label = "All studies", estimate = full$estimate,
      lower = full$lower, upper = full$upper, kind = "pooled", size = 1))
    i2 <- c(i2, if (is.finite(full$I2)) sprintf("%.0f%%", full$I2) else "")
  }
  right <- list(msurv_fmt_ci(rows$estimate, rows$lower, rows$upper, log_axis, digits,
    style$ci.format), i2)
  msurv_rowforest(rows, right,
    c(sprintf("Estimate [%d%% CI]", round(100 * fit$level)), "I2"), left_lab, log_axis,
    if (is.null(xlab)) (if (log_axis) fit$natural_scale else fit$analysis_scale) else xlab,
    title, footer = footer, refline = if (!is.null(full)) full$estimate else NULL,
    style = style, ...)
}

#' Forest Plots for Leave-One-Out, Cumulative, and Subgroup Analyses
#'
#' Forest plots for the results of [leaveoneout()], [cumulative()], and
#' [subgroup()]. Each row shows a pooled estimate with its confidence interval
#' and `I2`; ratio measures are drawn on the log scale and labelled on the
#' natural scale. The leave-one-out plot ends with the estimate from all
#' studies, drawn as a diamond with a dashed reference line. The subgroup plot
#' shows the studies within each subgroup, a diamond per subgroup, the overall
#' estimate, and the test for subgroup differences.
#'
#' @param x A `leaveoneout.metasurv`, `cumulative.metasurv`, or
#'   `subgroup.metasurv` object.
#' @param backtransf Label ratio measures on the natural scale.
#' @param digits Digits for estimates and intervals.
#' @param xlab Optional axis label.
#' @param overall For subgroups: also draw the overall estimate.
#' @param studies For subgroups: draw the study rows. `FALSE` keeps only the
#'   subgroup and overall diamonds (one row per subgroup), which keeps the plot
#'   short with many studies.
#' @param sortvar For subgroups: optional vector with one value per study of
#'   the original fit, used to order the studies within each subgroup.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to the drawing engine: `col.square`, `col.diamond` and
#'   `cex` override the matching elements of `style`; `minwidth` (default 0.3)
#'   is the smallest forest-panel width as a fraction of the plot, text being
#'   shrunk (down to 60%) to keep it.
#' @return Invisibly, the plotted rows and axis settings.
#' @name forest.sequence
NULL

#' @rdname forest.sequence
#' @export
forest.leaveoneout.metasurv <- function(x, backtransf = TRUE, digits = 2, xlab = NULL, ...) {
  fit <- attr(x, "fit")
  msurv_seq_forest(x, fit, paste("Omitting", x$omitted), "Study omitted",
    sprintf("Leave-one-out: %s", fit$measure),
    footer = sprintf("Model: %s; %s", attr(x, "model"),
      if (attr(x, "model") == "random") sprintf("tau2: %s", fit$methodtau) else "inverse variance"),
    backtransf = backtransf, digits = digits, full = attr(x, "full"), xlab = xlab, ...)
}

#' @rdname forest.sequence
#' @export
forest.cumulative.metasurv <- function(x, backtransf = TRUE, digits = 2, xlab = NULL, ...) {
  fit <- attr(x, "fit")
  msurv_seq_forest(x, fit, paste("+", x$added), "Study added",
    sprintf("Cumulative meta-analysis: %s", fit$measure),
    footer = sprintf("Model: %s; each row pools the studies up to and including that row",
      attr(x, "model")),
    backtransf = backtransf, digits = digits, full = NULL, xlab = xlab, ...)
}

#' @rdname forest.sequence
#' @export
forest.subgroup.metasurv <- function(x, backtransf = TRUE, digits = 2, xlab = NULL,
                                     overall = TRUE, style = NULL, studies = TRUE,
                                     sortvar = NULL, ...) {
  style <- msurv_style(style)
  fit <- x$fit
  log_axis <- isTRUE(backtransf) && identical(fit$transform, "exp")
  zc <- stats::qnorm((1 + fit$level) / 2)
  if (!is.null(sortvar) && length(sortvar) != fit$k) {
    stop("`sortvar` must have one value per study.", call. = FALSE)
  }
  blocks <- lapply(seq_len(nrow(x$groups)), function(g) {
    f <- x$fits[[g]]
    s <- x$groups[g, ]
    w <- f[[x$model]]$weights
    if (is.null(w)) w <- 1 / f$vi
    o <- if (is.null(sortvar)) seq_len(f$k) else order(sortvar[x$group == s$group])
    st <- data.frame(label = f$study, estimate = f$yi, lower = f$yi - zc * f$sei,
      upper = f$yi + zc * f$sei, kind = "study", size = 0.6 + 2.4 * sqrt(w / max(w)),
      i2 = "", stringsAsFactors = FALSE)[o, ]
    if (!studies) {
      return(data.frame(label = sprintf("%s (k = %d)", s$group, f$k), estimate = s$estimate,
        lower = s$lower, upper = s$upper, kind = "pooled", size = 1,
        i2 = if (is.finite(s$I2)) sprintf("%.0f%%", s$I2) else "", stringsAsFactors = FALSE))
    }
    rbind(
      data.frame(label = s$group, estimate = NA_real_, lower = NA_real_, upper = NA_real_,
        kind = "header", size = 1, i2 = "", stringsAsFactors = FALSE),
      st,
      data.frame(label = sprintf("Subtotal (k = %d)", f$k), estimate = s$estimate,
        lower = s$lower, upper = s$upper, kind = "pooled", size = 1,
        i2 = if (is.finite(s$I2)) sprintf("%.0f%%", s$I2) else "", stringsAsFactors = FALSE)
    )
  })
  rows <- do.call(rbind, blocks)
  if (overall) {
    o <- msurv_row_summary(fit, x$model)
    rows <- rbind(rows, data.frame(label = sprintf("Overall (k = %d)", fit$k),
      estimate = o$estimate, lower = o$lower, upper = o$upper, kind = "pooled", size = 1,
      i2 = if (is.finite(o$I2)) sprintf("%.0f%%", o$I2) else "", stringsAsFactors = FALSE))
  }
  right <- list(msurv_fmt_ci(rows$estimate, rows$lower, rows$upper, log_axis, digits,
    style$ci.format), rows$i2)
  footer <- sprintf("Test for subgroup differences: Q = %.2f (df = %d), p = %s",
    x$test$Q, x$test$df, format.pval(x$test$p, digits = 3))
  msurv_rowforest(rows, right, c(sprintf("Estimate [%d%% CI]", round(100 * fit$level)), "I2"),
    "Study", log_axis,
    if (is.null(xlab)) (if (log_axis) fit$natural_scale else fit$analysis_scale) else xlab,
    sprintf("Subgroups: %s", fit$measure), footer = footer, style = style, ...)
}
