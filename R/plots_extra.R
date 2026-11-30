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
#' @param xlab,ylab Axis labels.
#' @param main Title; `NULL` (default) draws none.
#' @param legend Add a legend for the contours.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to [graphics::plot()].
#'
#' @return Invisibly, a list with the plotted data and settings.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' funnel(fit)
#' funnel(fit, contours = c(0.90, 0.95, 0.99))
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
    xlab = if (is.null(xlab)) sub("^(.)", "\\U\\1", if (log_axis) x$natural_scale else x$analysis_scale,
      perl = TRUE) else xlab,
    ylab = ylab, main = main, ...)
  if (log_axis) {
    tk <- msurv_axis_ticks(xr, TRUE)
    # per-tick format: a shared format() turns 0.01..100 into scientific notation
    graphics::axis(1, at = tk$at,
      labels = vapply(tk$labels, format, "", scientific = FALSE, drop0trailing = TRUE))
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
msurv_fmt_ci <- function(est, lo, hi, log_axis, digits, format = "[%s; %s]") {
  d <- function(v) msurv_pretty_num(if (log_axis) exp(v) else v, digits)
  ifelse(is.finite(est), paste(d(est), sprintf(format, d(lo), d(hi))), "")
}

# Layout rows for the row-based forests (leave-one-out, cumulative, subgroup).
msurv_layrows <- function(kind, est = NA_real_, lo = NA_real_, hi = NA_real_, size = 0.5, font = 1,
                          indent = 0, fill = NA_character_, h = 1) {
  data.frame(kind = kind, est = est, lo = lo, hi = hi, size = size, font = font, indent = indent,
    fill = fill, h = h, stringsAsFactors = FALSE)
}

# Estimate [CI] column for layout rows; blank where there is no estimate.
msurv_cicol <- function(lay, log_axis, digits, lab) {
  f <- function(v) ifelse(is.finite(v), msurv_pretty_num(if (log_axis) exp(v) else v, digits), "")
  list(type = "ci", side = "right", align = "right", lab = lab,
    est = ifelse(lay$kind == "predict", "", f(lay$est)), lo = f(lay$lo), hi = f(lay$hi))
}

msurv_txtcol <- function(txt, lab, side = "left", align = if (side == "left") "left" else "right") {
  list(type = "text", side = side, align = align, lab = lab, txt = txt)
}

msurv_i2 <- function(v) ifelse(is.finite(v), sprintf("%.0f%%", v), "")

msurv_seq_forest <- function(tab, fit, labels, left_lab, notes, backtransf, digits, full = NULL,
                             xlab = NULL, style = NULL, ...) {
  st <- msurv_style(style)
  log_axis <- isTRUE(backtransf) && identical(fit$transform, "exp")
  n <- nrow(tab)
  lay <- msurv_layrows("study", tab$estimate, tab$lower, tab$upper, size = 0.5)
  lab <- labels; i2 <- msurv_i2(tab$I2)
  if (!is.null(full)) {
    lay <- rbind(lay, msurv_layrows("gap", h = 0.5),
      msurv_layrows("pooled", full$estimate, full$lower, full$upper, font = st$font.pooled))
    lab <- c(lab, "", "All studies"); i2 <- c(i2, "", msurv_i2(full$I2))
  }
  cols <- list(msurv_txtcol(lab, left_lab),
    msurv_cicol(lay, log_axis, digits, paste(msurv_abbr(fit$measure), msurv_cilab(fit$level, st$ci.format))),
    msurv_txtcol(i2, "I2", "right"))
  out <- msurv_forestdraw(lay, cols, notes, log_axis,
    xlab = if (is.null(xlab)) msurv_xlab(fit, log_axis) else xlab,
    refline = if (!is.null(full)) full$estimate else NULL, style = st, ...)
  rows <- data.frame(label = lab, estimate = lay$est, lower = lay$lo, upper = lay$hi, kind = lay$kind,
    stringsAsFactors = FALSE)[lay$kind != "gap", ]
  invisible(c(list(rows = rows, log_axis = log_axis), out[c("xlim", "ticks", "cex", "footer", "texty", "layout")]))
}

msurv_modelnote <- function(fit, model, extra = NULL) {
  p <- if (model == "random") list(msurv_piece("Random effects"),
    msurv_piece(paste0("tau2: ", fit$methodtau), bquote(tau^2 * ": " * .(fit$methodtau))))
  else list(msurv_piece("Fixed effect, inverse variance"))
  if (!is.null(extra)) p <- c(p, list(msurv_piece(extra)))
  msurv_note(p, "; ")
}

#' Forest Plots for Leave-One-Out, Cumulative, and Subgroup Analyses
#'
#' Forest plots for the results of [leaveoneout()], [cumulative()], and
#' [subgroup()], drawn by the same engine and with the same look as
#' [forest.metasurv()]. Each row shows a pooled estimate with its confidence
#' interval and `I2`; ratio measures are drawn on the log scale and labelled on
#' the natural scale. The leave-one-out plot ends with the estimate from all
#' studies, drawn as a diamond with a dashed reference line. The subgroup plot
#' shows a header per subgroup, the studies within it (squares with area
#' proportional to their weight), a diamond per subgroup, the overall diamond,
#' and the test for subgroup differences under it.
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
#'   `cex` override the matching elements of `style`; `xlim` and `at` set the
#'   axis (displayed scale); `label.left` and `label.right` add "Favours"
#'   labels; `minwidth` (default 0.3) is the smallest forest-panel width as a
#'   fraction of the plot, text being shrunk (down to 60%) to keep it.
#' @return Invisibly, the plotted rows (`rows`, with `label` and `kind`), the
#'   axis limits and tick labels, the text size, the note lines (`footer`) and
#'   `layout`, one row per drawn row with its height `y`.
#' @name forest.sequence
NULL

#' @rdname forest.sequence
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' forest(leaveoneout(fit))
#' forest(cumulative(fit))
#' @export
forest.leaveoneout.metasurv <- function(x, backtransf = TRUE, digits = 2, xlab = NULL, ...) {
  fit <- attr(x, "fit")
  msurv_seq_forest(x, fit, x$omitted, "Study omitted",
    list(msurv_modelnote(fit, attr(x, "model"), "each row omits one study")),
    backtransf = backtransf, digits = digits, full = attr(x, "full"), xlab = xlab, ...)
}

#' @rdname forest.sequence
#' @export
forest.cumulative.metasurv <- function(x, backtransf = TRUE, digits = 2, xlab = NULL, ...) {
  fit <- attr(x, "fit")
  msurv_seq_forest(x, fit, x$added, "Study added",
    list(msurv_modelnote(fit, attr(x, "model"), "each row pools the studies up to and including that row")),
    backtransf = backtransf, digits = digits, full = NULL, xlab = xlab, ...)
}

#' @rdname forest.sequence
#' @export
forest.subgroup.metasurv <- function(x, backtransf = TRUE, digits = 2, xlab = NULL,
                                     overall = TRUE, style = NULL, studies = TRUE,
                                     sortvar = NULL, ...) {
  st <- msurv_style(style)
  fit <- x$fit
  log_axis <- isTRUE(backtransf) && identical(fit$transform, "exp")
  zc <- stats::qnorm((1 + fit$level) / 2)
  if (!is.null(sortvar) && length(sortvar) != fit$k) {
    stop("`sortvar` must have one value per study.", call. = FALSE)
  }
  wt <- function(f) { w <- f[[x$model]]$weights; if (is.null(w)) 1 / f$vi else w }
  wmax <- max(unlist(lapply(x$fits, wt)))
  bf <- st$font.pooled
  blocks <- lapply(seq_len(nrow(x$groups)), function(g) {
    f <- x$fits[[g]]; s <- x$groups[g, ]
    if (!studies) {
      return(list(lay = msurv_layrows("pooled", s$estimate, s$lower, s$upper, fill = st$subtotal),
        lab = s$group, k = as.character(f$k), i2 = msurv_i2(s$I2)))
    }
    o <- if (is.null(sortvar)) seq_len(f$k) else order(sortvar[x$group == s$group])
    list(
      lay = rbind(msurv_layrows("header", font = bf),
        msurv_layrows("study", f$yi[o], (f$yi - zc * f$sei)[o], (f$yi + zc * f$sei)[o],
          size = sqrt(wt(f)[o] / wmax), indent = 1),
        msurv_layrows("pooled", s$estimate, s$lower, s$upper, font = bf, fill = st$subtotal),
        msurv_layrows("gap", h = 0.5)),
      lab = c(s$group, f$study[o], sprintf("Subtotal (k = %d)", f$k), ""),
      k = rep("", f$k + 3), i2 = c("", rep("", f$k), msurv_i2(s$I2), ""))
  })
  lay <- do.call(rbind, lapply(blocks, `[[`, "lay"))
  lab <- unlist(lapply(blocks, `[[`, "lab")); kk <- unlist(lapply(blocks, `[[`, "k"))
  i2 <- unlist(lapply(blocks, `[[`, "i2"))
  o <- msurv_row_summary(fit, x$model)
  if (overall) {
    lay <- rbind(lay, if (!studies) msurv_layrows("gap", h = 0.5),
      msurv_layrows("pooled", o$estimate, o$lower, o$upper, font = bf))
    lab <- c(lab, if (!studies) "", if (studies) sprintf("Overall (k = %d)", fit$k) else "Overall")
    kk <- c(kk, if (!studies) "", as.character(fit$k)); i2 <- c(i2, if (!studies) "", msurv_i2(o$I2))
  }
  if (studies && !overall) { keep <- seq_len(nrow(lay) - 1); lay <- lay[keep, ]; lab <- lab[keep]; kk <- kk[keep]; i2 <- i2[keep] }
  cols <- c(list(msurv_txtcol(lab, if (studies) "Study" else "Subgroup")),
    if (!studies) list(msurv_txtcol(kk, "Studies", align = "right")),
    list(msurv_cicol(lay, log_axis, digits, paste(msurv_abbr(fit$measure), msurv_cilab(fit$level, st$ci.format))),
      msurv_txtcol(i2, "I2", "right")))
  test <- msurv_note(list(msurv_piece(sprintf("Q = %.2f (df = %d), %s", x$test$Q, x$test$df,
    msurv_fmtp(x$test$p)))), prefix = "Test for subgroup differences: ")
  notes <- c(if (overall && is.finite(o$Q)) list(msurv_hetnote(o$tau2, o$I2, o$Q, fit$k - 1, o$Q_p,
    prefix = "Overall heterogeneity: ")), list(test))
  out <- msurv_forestdraw(lay, cols, notes, log_axis,
    xlab = if (is.null(xlab)) msurv_xlab(fit, log_axis) else xlab,
    refline = if (overall) o$estimate else NULL, style = st, ...)
  keep <- lay$kind != "gap"
  rows <- data.frame(label = lab, estimate = lay$est, lower = lay$lo, upper = lay$hi,
    kind = lay$kind, stringsAsFactors = FALSE)[keep, ]
  rownames(rows) <- NULL
  invisible(c(list(rows = rows, log_axis = log_axis, test = x$test),
    out[c("xlim", "ticks", "cex", "footer", "texty", "layout")]))
}
