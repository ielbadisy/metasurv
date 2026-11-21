msurv_pretty_num <- function(x, digits = 2) {
  out <- rep("", length(x))
  ok <- is.finite(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
  out
}

#' Forest Plot for `metasurv` Objects
#'
#' Draws a forest plot with base graphics: one row per study (point estimate,
#' confidence interval, and a square whose area is proportional to the study
#' weight), pooled diamonds for the fitted models, an optional prediction
#' interval bar, text columns on both sides, and heterogeneity statistics.
#' Ratio measures are plotted on the log scale and labelled on the natural
#' scale. All numbers shown come from the fitted object; nothing is refitted.
#'
#' Study intervals are Wald intervals `yi +/- z * sei` at the fit's `level`.
#' Pooled intervals and the prediction interval are those stored in the fit.
#'
#' @param x A fitted `metasurv` object.
#' @param sortvar Optional numeric or character vector of length `k` used to
#'   order the study rows.
#' @param common Logical; draw the fixed-effect pooled row if available.
#' @param random Logical; draw the random-effects pooled row if available.
#' @param overall Logical; if `FALSE`, suppress all pooled rows.
#' @param prediction Logical; draw the prediction interval row.
#' @param leftcols,rightcols Columns printed left and right of the forest
#'   region. Built-in columns are `"studlab"`, `"effect"`, `"ci"`,
#'   `"effect.ci"`, `"w.fixed"`, and `"w.random"`; any other name is looked up
#'   in the stored study data (for example `"tau"` or `"time"`). Use `FALSE`
#'   for no columns.
#' @param leftlabs,rightlabs Optional column headers.
#' @param weight.study Which model's weights the default right column shows:
#'   `"same"` (random if fitted, else fixed), `"common"`, or `"random"`.
#' @param backtransf Logical; show ratio measures on the natural scale.
#' @param xlim Optional limits of the forest axis, on the displayed scale.
#' @param xlab Optional axis label.
#' @param smlab Optional label above the forest region.
#' @param label.left,label.right Optional labels under the two sides of the
#'   axis (for example "Favours experimental").
#' @param text.common,text.random,text.predict Labels for the pooled rows.
#' @param hetstat Logical; print heterogeneity statistics.
#' @param details Logical; print the estimation methods.
#' @param header.line Logical; draw a line under the column headers.
#' @param digits Digits for effects and intervals.
#' @param digits.weight Digits for weights.
#' @param col.square,col.diamond,col.predict Fill colours; override the
#'   matching elements of `style`.
#' @param cex Text size; overrides `style$cex`.
#' @param minwidth Smallest width of the forest panel, as a fraction of the
#'   plot width (default 0.3). When the text columns leave less, all text is
#'   shrunk (down to 60% of `cex`) to make room; the axis ticks are thinned
#'   and the footer lines are wrapped to the plot width. Text is also shrunk
#'   when the device is too short for one line per row. A narrow device still
#'   gives a cramped plot: widen it or drop columns.
#' @param style A [msurvstyle()] object or a theme name (`"classic"`,
#'   `"colour"`, `"mono"`). Defaults to `getOption("metasurv.style")`, then to
#'   `msurvstyle()`.
#' @param ... Unused; kept for compatibility.
#'
#' @return Invisibly, a list with the plotted study rows, pooled rows,
#'   columns, labels, axis settings and ticks, the footer lines as drawn, the
#'   text size used, and `texty`, the heights (in plot units) of the tick
#'   labels, axis label, side labels and first footer line.
#' @export
forest.metasurv <- function(x,
                            sortvar = NULL,
                            common = !is.null(x$fixed),
                            random = !is.null(x$random),
                            overall = TRUE,
                            prediction = FALSE,
                            leftcols = NULL,
                            leftlabs = NULL,
                            rightcols = NULL,
                            rightlabs = NULL,
                            weight.study = c("same", "common", "random"),
                            backtransf = TRUE,
                            xlim = NULL,
                            xlab = NULL,
                            smlab = NULL,
                            label.left = NULL,
                            label.right = NULL,
                            text.common = "Fixed-effect model",
                            text.random = "Random-effects model",
                            text.predict = "Prediction interval",
                            hetstat = TRUE,
                            details = TRUE,
                            header.line = TRUE,
                            digits = 2,
                            digits.weight = 1,
                            col.square = NULL,
                            col.diamond = NULL,
                            col.predict = NULL,
                            cex = NULL,
                            style = NULL,
                            minwidth = 0.3,
                            ...) {
  weight.study <- match.arg(weight.study)
  st <- msurv_style(style)
  if (is.null(col.square)) col.square <- st$square
  if (is.null(col.diamond)) col.diamond <- st$diamond
  if (is.null(col.predict)) col.predict <- st$predict
  if (is.null(cex)) cex <- st$cex
  lwd <- st$lwd
  ci_fmt <- function(lo, hi) sprintf(st$ci.format, lo, hi)
  if (isTRUE(prediction) && (is.null(x$random) || is.null(x$random$prediction))) {
    stop(
      "No prediction interval is stored. Refit with at least five studies or set `prediction = \"always\"` explicitly.",
      call. = FALSE
    )
  }
  common <- isTRUE(overall) && isTRUE(common) && !is.null(x$fixed)
  random <- isTRUE(overall) && isTRUE(random) && !is.null(x$random)
  prediction <- isTRUE(overall) && isTRUE(prediction)
  log_axis <- isTRUE(backtransf) && identical(x$transform, "exp")
  disp <- function(v) if (log_axis) exp(v) else v

  k <- x$k
  ord <- if (is.null(sortvar)) seq_len(k) else {
    if (length(sortvar) != k) stop("`sortvar` must have one value per study.", call. = FALSE)
    order(sortvar)
  }
  zcrit <- stats::qnorm((1 + x$level) / 2)
  rows <- data.frame(
    study = x$study, estimate = x$yi,
    lower = x$yi - zcrit * x$sei, upper = x$yi + zcrit * x$sei,
    w.fixed = if (!is.null(x$fixed)) x$fixed$weight_percent else NA_real_,
    w.random = if (!is.null(x$random)) x$random$weight_percent else NA_real_,
    stringsAsFactors = FALSE
  )[ord, , drop = FALSE]
  study_data <- if (!is.null(x$data)) x$data[ord, , drop = FALSE] else NULL

  pooled <- list()
  if (common) pooled$fixed <- c(x$fixed$estimate, x$fixed$ci)
  if (random) pooled$random <- c(x$random$estimate, x$random$ci)
  if (prediction) pooled$prediction <- c(x$random$estimate, x$random$prediction$interval)

  default_w <- switch(weight.study,
    same = if (!is.null(x$random)) "w.random" else "w.fixed",
    common = "w.fixed",
    random = "w.random"
  )
  if (is.null(leftcols)) leftcols <- "studlab"
  if (is.null(rightcols)) rightcols <- c("effect.ci", default_w)
  if (isFALSE(leftcols)) leftcols <- character()
  if (isFALSE(rightcols)) rightcols <- character()
  leftcols <- as.character(leftcols)
  rightcols <- as.character(rightcols)

  fmt <- function(v) msurv_pretty_num(disp(v), digits)
  col_text <- function(col) {
    study_vals <- switch(col,
      studlab = rows$study,
      effect = fmt(rows$estimate),
      ci = ci_fmt(fmt(rows$lower), fmt(rows$upper)),
      effect.ci = paste(fmt(rows$estimate), ci_fmt(fmt(rows$lower), fmt(rows$upper))),
      w.fixed = paste0(msurv_pretty_num(rows$w.fixed, digits.weight), "%"),
      w.random = paste0(msurv_pretty_num(rows$w.random, digits.weight), "%"),
      {
        if (is.null(study_data) || !col %in% names(study_data)) {
          stop(sprintf("Column `%s` is not available for the forest plot.", col), call. = FALSE)
        }
        format(study_data[[col]])
      }
    )
    pooled_vals <- vapply(names(pooled), function(nm) {
      v <- pooled[[nm]]
      switch(col,
        studlab = c(fixed = text.common, random = text.random, prediction = text.predict)[[nm]],
        effect = if (nm == "prediction") "" else fmt(v[1]),
        ci = ci_fmt(fmt(v[2]), fmt(v[3])),
        effect.ci = if (nm == "prediction") ci_fmt(fmt(v[2]), fmt(v[3])) else
          paste(fmt(v[1]), ci_fmt(fmt(v[2]), fmt(v[3]))),
        w.fixed = if (nm == "fixed") "100%" else if (nm == "random") "--" else "",
        w.random = if (nm == "random") "100%" else if (nm == "fixed") "--" else "",
        ""
      )
    }, character(1))
    c(study_vals, pooled_vals)
  }
  default_lab <- c(
    studlab = "Study", effect = "Effect",
    ci = sprintf("%d%% CI", round(100 * x$level)),
    effect.ci = sprintf("Effect [%d%% CI]", round(100 * x$level)),
    w.fixed = "Weight (fixed)", w.random = "Weight (random)", tau = "Tau", time = "Time"
  )
  make_labs <- function(cols, labs) {
    out <- ifelse(cols %in% names(default_lab), default_lab[cols], cols)
    if (!is.null(labs)) {
      if (length(labs) > length(cols)) {
        stop("Too many labels supplied for the selected forest columns.", call. = FALSE)
      }
      out[seq_along(labs)] <- as.character(labs)
    }
    unname(out)
  }
  leftlabs <- make_labs(leftcols, leftlabs)
  rightlabs <- make_labs(rightcols, rightlabs)
  left_txt <- lapply(leftcols, col_text)
  right_txt <- lapply(rightcols, col_text)

  het <- x$heterogeneity
  het_text <- NULL
  if (isTRUE(hetstat) && !is.null(het$Q) && is.finite(het$Q)) {
    p_txt <- if (het$Q_p < 0.001) "< 0.001" else formatC(het$Q_p, format = "f", digits = 3)
    het_text <- sprintf("Heterogeneity: I2 = %s%%, tau2 = %s, Q = %s (df = %d), p %s",
      formatC(het$I2, format = "f", digits = 0), formatC(het$tau2, format = "g", digits = 3),
      formatC(het$Q, format = "f", digits = 2), as.integer(het$Q_df),
      if (het$Q_p < 0.001) p_txt else paste("=", p_txt)
    )
  }
  details_text <- NULL
  if (isTRUE(details)) {
    details_text <- paste0(
      "Inverse-variance weights",
      if (!is.null(x$random)) sprintf("; tau2: %s; random-effects CI: %s", x$methodtau, x$random$ci_method) else "",
      if (prediction) sprintf("; prediction: %s", x$random$prediction$method) else ""
    )
  }

  op <- graphics::par(mar = c(1, 1, 1, 1), xpd = NA, family = st$family)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))

  col_width <- function(txt, lab, cex) {
    max(graphics::strwidth(c(txt, lab), cex = cex, font = 1), na.rm = TRUE) +
      graphics::strwidth("MM", cex = cex)
  }
  widths <- function(cex) list(l = mapply(col_width, left_txt, leftlabs, cex),
    r = mapply(col_width, right_txt, rightlabs, cex))
  w <- widths(cex)
  cex <- msurv_fit_cex(sum(unlist(w)), cex, minwidth)
  w <- widths(cex)
  lw <- w$l
  rw <- w$r
  gap <- graphics::strwidth("MM", cex = cex)
  foot <- c(msurv_wrap(het_text, cex * 0.85, ", "), msurv_wrap(details_text, cex * 0.85))

  # Vertical layout (rows counted downward from the header).
  n_pool <- length(pooled)
  y_head <- k + n_pool + (n_pool > 0) + 1
  y_study <- y_head - seq_len(k)
  y_pool <- if (n_pool) min(y_study) - 1 - seq_len(n_pool) else numeric()
  y_all <- c(y_study, y_pool)
  y_bottom <- if (n_pool) min(y_pool) else min(y_study)
  graphics::plot.window(xlim = c(0, 1), ylim = c(y_bottom - 3.7 - 0.8 * length(foot), y_head + 1))
  cex <- msurv_fit_rows(cex)
  w <- widths(cex)
  lw <- w$l
  rw <- w$r
  gap <- graphics::strwidth("MM", cex = cex)

  left_x <- c(0, cumsum(lw))
  right_x <- 1 - c(rev(cumsum(rev(rw))), 0)
  f0 <- if (length(lw)) sum(lw) else 0
  f1 <- if (length(rw)) 1 - sum(rw) else 1
  if (f1 - f0 < 0.2) {
    warning("Little room is left for the forest region; widen the device or drop columns.",
      call. = FALSE
    )
  }
  f0 <- f0 + gap / 2
  f1 <- f1 - gap / 2

  # Horizontal axis on the analysis scale.
  null_value <- 0
  if (is.null(xlim)) {
    rng <- range(c(rows$lower, rows$upper, unlist(lapply(pooled, `[`, 2:3)), null_value),
      finite = TRUE
    )
    xlim_a <- rng + c(-1, 1) * 0.04 * diff(rng)
  } else {
    xlim_a <- if (log_axis) log(xlim) else xlim
  }
  map <- function(v) f0 + (v - xlim_a[1]) / diff(xlim_a) * (f1 - f0)
  clip <- function(v) pmin(pmax(v, xlim_a[1]), xlim_a[2])

  # Header.
  y_lab <- y_head
  for (j in seq_along(leftcols)) {
    graphics::text(left_x[j], y_lab, leftlabs[j], adj = c(0, 0.5), font = 2, cex = cex)
  }
  for (j in seq_along(rightcols)) {
    graphics::text(right_x[j + 1] - gap / 2, y_lab, rightlabs[j], adj = c(1, 0.5), font = 2, cex = cex)
  }
  graphics::text((f0 + f1) / 2, y_lab, if (is.null(smlab)) x$measure else smlab,
    font = 2, cex = cex
  )
  if (isTRUE(header.line)) {
    graphics::segments(0, y_head - 0.5, 1, y_head - 0.5, col = st$header, lwd = lwd)
  }

  # Text columns.
  is_pool <- c(rep(FALSE, k), rep(TRUE, n_pool))
  for (j in seq_along(leftcols)) {
    graphics::text(left_x[j], y_all, left_txt[[j]], adj = c(0, 0.5), cex = cex,
      font = ifelse(is_pool, st$font.pooled, 1)
    )
  }
  for (j in seq_along(rightcols)) {
    graphics::text(right_x[j + 1] - gap / 2, y_all, right_txt[[j]], adj = c(1, 0.5), cex = cex,
      font = ifelse(is_pool, st$font.pooled, 1)
    )
  }

  # Reference line, study rows, pooled rows.
  graphics::segments(map(null_value), y_bottom - 0.6, map(null_value), y_head - 0.5,
    col = st$refline, lwd = lwd
  )
  if (random) {
    graphics::segments(map(clip(pooled$random[1])), y_bottom - 0.6, map(clip(pooled$random[1])),
      y_head - 0.5, lty = 2, col = st$poolline, lwd = lwd
    )
  }
  for (i in seq_len(k)) {
    lo <- rows$lower[i]
    hi <- rows$upper[i]
    graphics::segments(map(clip(lo)), y_study[i], map(clip(hi)), y_study[i], col = st$ci, lwd = lwd)
    if (lo < xlim_a[1]) {
      graphics::arrows(map(xlim_a[1]) + 0.01, y_study[i], map(xlim_a[1]), y_study[i],
        length = 0.05, col = st$ci, lwd = lwd)
    }
    if (hi > xlim_a[2]) {
      graphics::arrows(map(xlim_a[2]) - 0.01, y_study[i], map(xlim_a[2]), y_study[i],
        length = 0.05, col = st$ci, lwd = lwd)
    }
  }
  w_show <- rows[[default_w]]
  if (all(!is.finite(w_show))) w_show <- rep(1, k)
  size <- cex * (0.6 + 2.4 * sqrt(w_show / max(w_show, na.rm = TRUE)))
  inside <- rows$estimate >= xlim_a[1] & rows$estimate <= xlim_a[2]
  graphics::points(map(rows$estimate[inside]), y_study[inside], pch = 22,
    bg = col.square, col = col.square, cex = size[inside]
  )
  for (j in seq_len(n_pool)) {
    nm <- names(pooled)[j]
    v <- clip(pooled[[nm]])
    if (nm == "prediction") {
      graphics::rect(map(v[2]), y_pool[j] - 0.15, map(v[3]), y_pool[j] + 0.15,
        col = col.predict, border = st$border, lwd = lwd
      )
    } else {
      graphics::polygon(map(c(v[2], v[1], v[3], v[1])), y_pool[j] + c(0, 0.35, 0, -0.35),
        col = col.diamond, border = st$border, lwd = lwd
      )
    }
  }

  # Axis. Tick labels, axis label, side labels and footer sit 0.9 to 0.7 rows apart, so they stay
  # clear of each other when the text is scaled to the row height on a short device.
  y_axis <- y_bottom - 0.9
  tk <- msurv_axis_ticks(xlim_a, log_axis, msurv_tick_gap(xlim_a, f1 - f0, cex * 0.9))
  at <- tk$at
  ticks <- tk$labels
  graphics::segments(f0, y_axis, f1, y_axis, lwd = lwd)
  graphics::segments(map(at), y_axis, map(at), y_axis - 0.2, lwd = lwd)
  graphics::text(map(at), y_axis - 0.6, format(ticks, trim = TRUE, drop0trailing = TRUE), cex = cex * 0.9)
  graphics::text((f0 + f1) / 2, y_axis - 1.5,
    if (is.null(xlab)) (if (log_axis) x$natural_scale else x$analysis_scale) else xlab,
    cex = cex
  )
  if (!is.null(label.left)) {
    graphics::text(map(null_value) - gap / 2, y_axis - 2.3, label.left, adj = c(1, 0.5), cex = cex * 0.9)
  }
  if (!is.null(label.right)) {
    graphics::text(map(null_value) + gap / 2, y_axis - 2.3, label.right, adj = c(0, 0.5), cex = cex * 0.9)
  }

  # Heterogeneity and methods, wrapped to the plot width.
  for (j in seq_along(foot)) {
    graphics::text(0, y_axis - 3.1 - 0.8 * (j - 1), foot[j], adj = c(0, 0.5), cex = cex * 0.85)
  }

  invisible(list(
    source = "metasurv",
    rows = rows,
    pooled = pooled,
    leftcols = leftcols,
    rightcols = rightcols,
    leftlabs = leftlabs,
    rightlabs = rightlabs,
    xlim = if (log_axis) exp(xlim_a) else xlim_a,
    log_axis = log_axis,
    hetstat = het_text,
    details = details_text,
    footer = foot,
    ticks = ticks,
    texty = c(ticks = y_axis - 0.6, xlab = y_axis - 1.5, sides = y_axis - 2.3, footer = y_axis - 3.1),
    cex = cex
  ))
}

#' @export
plot.metasurv <- function(x, ...) {
  forest(x, ...)
}
