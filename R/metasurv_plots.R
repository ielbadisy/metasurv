msurv_pretty_num <- function(x, digits = 2) {
  out <- rep("", length(x))
  ok <- is.finite(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
  out
}

#' Forest Plot Generic
#'
#' Dispatches to class-specific forest plot methods.
#'
#' @param x Object to plot.
#' @param ... Passed to methods.
#'
#' @return Invisibly returns a list describing the plotted data.
#' @export
forest <- function(x, ...) {
  UseMethod("forest")
}

#' Funnel Plot Generic
#'
#' Dispatches to class-specific funnel plot methods.
#'
#' @param x Object to plot.
#' @param ... Passed to methods.
#'
#' @return Invisibly returns a list describing the plotted data.
#' @export
funnel <- function(x, ...) {
  UseMethod("funnel")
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
#' @param col.square,col.diamond,col.predict Fill colours.
#' @param cex Text size.
#' @param ... Unused; kept for compatibility.
#'
#' @return Invisibly, a list with the plotted study rows, pooled rows,
#'   columns, labels, and axis settings.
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
                            col.square = "gray30",
                            col.diamond = "gray70",
                            col.predict = "gray85",
                            cex = 0.9,
                            ...) {
  weight.study <- match.arg(weight.study)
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
      ci = sprintf("[%s; %s]", fmt(rows$lower), fmt(rows$upper)),
      effect.ci = sprintf("%s [%s; %s]", fmt(rows$estimate), fmt(rows$lower), fmt(rows$upper)),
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
        ci = sprintf("[%s; %s]", fmt(v[2]), fmt(v[3])),
        effect.ci = if (nm == "prediction") sprintf("[%s; %s]", fmt(v[2]), fmt(v[3])) else
          sprintf("%s [%s; %s]", fmt(v[1]), fmt(v[2]), fmt(v[3])),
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

  # Vertical layout (rows counted downward from the header).
  n_pool <- length(pooled)
  y_head <- k + n_pool + (n_pool > 0) + 1
  y_study <- y_head - seq_len(k)
  y_pool <- if (n_pool) min(y_study) - 1 - seq_len(n_pool) else numeric()
  y_all <- c(y_study, y_pool)
  y_bottom <- if (n_pool) min(y_pool) else min(y_study)
  n_het <- (isTRUE(hetstat) && !is.null(x$heterogeneity$Q) && is.finite(x$heterogeneity$Q)) +
    isTRUE(details)
  ylim <- c(y_bottom - 3.2 - n_het, y_head + 1)

  op <- graphics::par(mar = c(1, 1, 1, 1), xpd = NA)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = ylim)

  gap <- graphics::strwidth("MM", cex = cex)
  col_width <- function(txt, lab) {
    max(graphics::strwidth(c(txt, lab), cex = cex, font = 1), na.rm = TRUE) + gap
  }
  lw <- mapply(col_width, left_txt, leftlabs)
  rw <- mapply(col_width, right_txt, rightlabs)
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
  if (isTRUE(header.line)) graphics::segments(0, y_head - 0.5, 1, y_head - 0.5, col = "gray50")

  # Text columns.
  is_pool <- c(rep(FALSE, k), rep(TRUE, n_pool))
  for (j in seq_along(leftcols)) {
    graphics::text(left_x[j], y_all, left_txt[[j]], adj = c(0, 0.5), cex = cex,
      font = ifelse(is_pool, 2, 1)
    )
  }
  for (j in seq_along(rightcols)) {
    graphics::text(right_x[j + 1] - gap / 2, y_all, right_txt[[j]], adj = c(1, 0.5), cex = cex,
      font = ifelse(is_pool, 2, 1)
    )
  }

  # Reference line, study rows, pooled rows.
  graphics::segments(map(null_value), y_bottom - 0.6, map(null_value), y_head - 0.5, col = "gray40")
  if (random) {
    graphics::segments(map(clip(pooled$random[1])), y_bottom - 0.6, map(clip(pooled$random[1])),
      y_head - 0.5, lty = 2, col = "gray60"
    )
  }
  for (i in seq_len(k)) {
    lo <- rows$lower[i]
    hi <- rows$upper[i]
    graphics::segments(map(clip(lo)), y_study[i], map(clip(hi)), y_study[i])
    if (lo < xlim_a[1]) graphics::arrows(map(xlim_a[1]) + 0.01, y_study[i], map(xlim_a[1]), y_study[i], length = 0.05)
    if (hi > xlim_a[2]) graphics::arrows(map(xlim_a[2]) - 0.01, y_study[i], map(xlim_a[2]), y_study[i], length = 0.05)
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
        col = col.predict, border = "black"
      )
    } else {
      graphics::polygon(map(c(v[2], v[1], v[3], v[1])), y_pool[j] + c(0, 0.35, 0, -0.35),
        col = col.diamond, border = "black"
      )
    }
  }

  # Axis.
  y_axis <- y_bottom - 0.9
  if (log_axis) {
    cand <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 4, 5, 10, 20, 50, 100)
    ticks <- cand[log(cand) >= xlim_a[1] & log(cand) <= xlim_a[2]]
    if (length(ticks) < 3L) ticks <- signif(exp(pretty(xlim_a, n = 4)), 2)
    ticks <- ticks[log(ticks) >= xlim_a[1] & log(ticks) <= xlim_a[2]]
    at <- log(ticks)
  } else {
    at <- pretty(xlim_a, n = 5)
    at <- at[at >= xlim_a[1] & at <= xlim_a[2]]
    ticks <- at
  }
  graphics::segments(f0, y_axis, f1, y_axis)
  graphics::segments(map(at), y_axis, map(at), y_axis - 0.2)
  graphics::text(map(at), y_axis - 0.5, format(ticks, trim = TRUE, drop0trailing = TRUE), cex = cex * 0.9)
  graphics::text((f0 + f1) / 2, y_axis - 1.2,
    if (is.null(xlab)) (if (log_axis) x$natural_scale else x$analysis_scale) else xlab,
    cex = cex
  )
  if (!is.null(label.left)) {
    graphics::text(map(null_value) - gap / 2, y_axis - 1.9, label.left, adj = c(1, 0.5), cex = cex * 0.9)
  }
  if (!is.null(label.right)) {
    graphics::text(map(null_value) + gap / 2, y_axis - 1.9, label.right, adj = c(0, 0.5), cex = cex * 0.9)
  }

  # Heterogeneity and methods.
  het <- x$heterogeneity
  y_txt <- y_axis - 2.6
  het_text <- NULL
  if (isTRUE(hetstat) && !is.null(het$Q) && is.finite(het$Q)) {
    p_txt <- if (het$Q_p < 0.001) "< 0.001" else formatC(het$Q_p, format = "f", digits = 3)
    het_text <- sprintf("Heterogeneity: I2 = %s%%, tau2 = %s, Q = %s (df = %d), p %s",
      formatC(het$I2, format = "f", digits = 0), formatC(het$tau2, format = "g", digits = 3),
      formatC(het$Q, format = "f", digits = 2), as.integer(het$Q_df),
      if (het$Q_p < 0.001) p_txt else paste("=", p_txt)
    )
    graphics::text(0, y_txt, het_text, adj = c(0, 0.5), cex = cex * 0.85)
    y_txt <- y_txt - 0.8
  }
  details_text <- NULL
  if (isTRUE(details)) {
    details_text <- paste0(
      "Inverse-variance weights",
      if (!is.null(x$random)) sprintf("; tau2: %s; random-effects CI: %s", x$method_tau, x$random$ci_method) else "",
      if (prediction) sprintf("; prediction: %s", x$random$prediction$method) else ""
    )
    graphics::text(0, y_txt, details_text, adj = c(0, 0.5), cex = cex * 0.85)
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
    details = details_text
  ))
}

#' Funnel Plot for `metasurv` Objects
#'
#' Draws a base-R funnel plot using the analysis-scale effect estimates and
#' their standard errors.
#'
#' @param x A fitted `metasurv` object.
#' @param model Model to use for the vertical reference line.
#' @param xlab Optional x-axis label.
#' @param ylab Optional y-axis label.
#' @param ... Currently unused.
#'
#' @return Invisibly returns a list with the plotted data and settings.
#' @export
funnel.metasurv <- function(x,
                            model = NULL,
                            xlab = NULL,
                            ylab = "Standard error",
                            ...) {
  which_model <- msurv_preferred_model(x, model)
  center <- x[[which_model]]$estimate
  se_max <- max(x$sei)

  graphics::plot(
    x$yi,
    x$sei,
    xlab = if (is.null(xlab)) x$analysis_scale else xlab,
    ylab = ylab,
    ylim = c(se_max, 0),
    pch = 19,
    main = sprintf("Funnel plot: %s", x$measure)
  )
  graphics::abline(v = center, lty = 2, col = "gray50")
  graphics::text(x$yi, x$sei, labels = x$study, pos = 4, cex = 0.7)

  invisible(list(
    type = "funnel",
    model = which_model,
    center = center,
    yi = x$yi,
    sei = x$sei
  ))
}

#' @export
plot.metasurv <- function(x, ...) {
  forest(x, ...)
}
