msurv_pretty_num <- function(x, digits = 2) {
  out <- rep("", length(x))
  ok <- is.finite(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
  out
}

#' Forest Plot for `metasurv` Objects
#'
#' Draws a publication-style forest plot with base graphics: one row per study
#' (point estimate, confidence interval, and a square whose area is proportional
#' to the study weight), pooled diamonds for the fitted models, an optional
#' prediction interval bar, aligned text columns on both sides, and a
#' heterogeneity line in small type under the pooled rows. Ratio measures are
#' plotted on the log scale with round ticks (for example 0.25, 0.5, 1, 2, 4)
#' and labelled on the natural scale. All numbers shown come from the fitted
#' object; nothing is refitted.
#'
#' Study intervals are Wald intervals `yi +/- z * sei` at the fit's `level`.
#' Pooled intervals and the prediction interval are those stored in the fit.
#' Study intervals that run far beyond the pooled results are clipped with an
#' arrow; set `xlim` or `at` to change the axis.
#'
#' The layout adapts to the device: rows take a fixed share of the height
#' (text shrinks when the device is too short, extra height becomes margin),
#' and text shrinks when the columns leave the forest panel less than
#' `minwidth` of the width. A height of about `1.5 + 0.25 * rows` inches at
#' 7 inches wide, where `rows` counts studies and pooled rows, gives the
#' intended look.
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
#'   in `data`, then in the stored study data (for example `"tau"` or
#'   `"time"`). Use `FALSE` for no columns.
#' @param leftlabs,rightlabs Optional column headers.
#' @param weight.study Which model's weights the default right column shows
#'   and the squares are scaled by: `"same"` (random if fitted, else fixed),
#'   `"common"`, or `"random"`.
#' @param backtransf Logical; show ratio measures on the natural scale.
#' @param xlim Optional limits of the forest axis, on the displayed scale.
#' @param at Optional tick positions, on the displayed scale.
#' @param xlab Optional axis label. The default names the measure and, for
#'   ratio measures, notes the log scale.
#' @param smlab Optional label above the forest region.
#' @param label.left,label.right Optional labels under the two sides of the
#'   axis (for example "Favours experimental").
#' @param text.common,text.random,text.predict Labels for the pooled rows.
#' @param hetstat Logical; print heterogeneity statistics.
#' @param details Logical; print the estimation methods (between-study
#'   variance estimator, interval method, prediction interval).
#' @param header.line Logical; kept for compatibility (the header rule is
#'   always drawn).
#' @param digits Digits for effects and intervals.
#' @param digits.weight Digits for weights.
#' @param col.square,col.diamond,col.predict Fill colours; override the
#'   matching elements of `style`.
#' @param cex Text size; overrides `style$cex`.
#' @param minwidth Smallest width of the forest panel, as a fraction of the
#'   plot width (default 0.3). When the text columns leave less, all text is
#'   shrunk (down to 60% of `cex`) to make room.
#' @param data Optional data frame with one row per study (in the order of the
#'   fit) holding extra columns to print, for example events and patients per
#'   arm; name them in `leftcols` or `rightcols`.
#' @param style A [msurvstyle()] object or a theme name (`"classic"`,
#'   `"colour"`, `"mono"`). Defaults to `getOption("metasurv.style")`, then to
#'   `msurvstyle()`.
#' @param ... Unused; kept for compatibility.
#'
#' @return Invisibly, a list with the plotted study rows, pooled rows,
#'   columns, labels, axis limits and tick labels, the heterogeneity and
#'   method lines and the note lines as drawn (`footer`), the text size used,
#'   `texty` (heights, in row units, of the tick labels, axis label, side
#'   labels and first footer line), and `layout`, one row per drawn row with
#'   its kind, values and height `y`.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 0.80, 1.05),
#'   lower = c(0.55, 0.78, 0.44, 0.60, 0.80), upper = c(0.94, 1.06, 0.93, 1.07, 1.38),
#'   study = paste("Trial", 1:5))
#' forest(fit, prediction = TRUE, label.left = "Favours treatment",
#'   label.right = "Favours control")
#' ev <- data.frame(n = c(210, 480, 150, 320, 260))
#' forest(fit, leftcols = c("studlab", "n"), leftlabs = c("Study", "Patients"), data = ev)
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
                            at = NULL,
                            data = NULL,
                            ...) {
  weight.study <- match.arg(weight.study)
  st <- msurv_style(style)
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
  extra <- function(col) {
    for (d in list(data, x$data)) if (!is.null(d) && col %in% names(d)) return(format(d[[col]][ord], trim = TRUE))
    stop(sprintf("Column `%s` is not available for the forest plot.", col), call. = FALSE)
  }

  pooled <- list()
  if (common) pooled$fixed <- c(x$fixed$estimate, x$fixed$ci)
  if (random) pooled$random <- c(x$random$estimate, x$random$ci)
  if (prediction) pooled$prediction <- c(x$random$estimate, x$random$prediction$interval)
  np <- length(pooled)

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

  # Layout rows: studies, a half-row gap, pooled rows.
  pk <- c(fixed = "pooled", random = "pooled", prediction = "predict")[names(pooled)]
  pv <- if (np) do.call(rbind, pooled) else matrix(numeric(), 0, 3)
  lay <- data.frame(
    kind = c(rep("study", k), if (np) c("gap", pk)),
    est = c(rows$estimate, if (np) c(NA, ifelse(pk == "predict", NA, pv[, 1]))),
    lo = c(rows$lower, if (np) c(NA, pv[, 2])), hi = c(rows$upper, if (np) c(NA, pv[, 3])),
    size = NA_real_, font = 1, indent = 0, fill = NA_character_,
    h = c(rep(1, k), if (np) c(0.5, rep(1, np))), stringsAsFactors = FALSE)
  w_show <- rows[[default_w]]
  if (all(!is.finite(w_show))) w_show <- rep(1, k)
  lay$size[seq_len(k)] <- sqrt(w_show / max(w_show, na.rm = TRUE))
  lay$font[lay$kind == "pooled"] <- st$font.pooled
  ix <- function(study, pool, gap = "") c(study, if (np) c(gap, pool))

  fmt <- function(v) msurv_pretty_num(if (log_axis) exp(v) else v, digits)
  pw <- function(nm, col) if (paste0("w.", nm) == col) "100%" else ""
  ci_lab <- msurv_cilab(x$level, st$ci.format)
  col_spec <- function(col, side) {
    numeric_col <- TRUE
    spec <- switch(col,
      studlab = {
        numeric_col <- FALSE
        ix(rows$study, c(fixed = text.common, random = text.random, prediction = text.predict)[names(pooled)])
      },
      effect = ix(fmt(rows$estimate), ifelse(pk == "predict", "", fmt(pv[, 1]))),
      ci = , effect.ci = list(type = "ci",
        est = if (col == "ci") rep("", nrow(lay)) else ix(fmt(rows$estimate), ifelse(pk == "predict", "", fmt(pv[, 1]))),
        lo = ix(fmt(rows$lower), fmt(pv[, 2])), hi = ix(fmt(rows$upper), fmt(pv[, 3]))),
      w.fixed = , w.random = ix(paste0(msurv_pretty_num(rows[[col]], digits.weight), "%"),
        vapply(names(pooled), pw, "", col = col)),
      {
        v <- extra(col)
        numeric_col <- !anyNA(suppressWarnings(as.numeric(gsub("[ /%,()]", "", v[nzchar(v)]))))
        ix(v, rep("", np))
      }
    )
    if (is.list(spec)) return(c(spec, side = side, align = "right"))
    list(type = "text", txt = spec, side = side,
      align = if (numeric_col && !(side == "left" && col == leftcols[1])) "right" else "left")
  }
  default_lab <- c(
    studlab = "Study", effect = msurv_abbr(x$measure),
    ci = sprintf("%d%% CI", round(100 * x$level)),
    effect.ci = paste(msurv_abbr(x$measure), ci_lab),
    w.fixed = "Weight", w.random = "Weight", tau = "Tau", time = "Time"
  )
  if (common && random) default_lab[c("w.fixed", "w.random")] <- c("Weight (common)", "Weight (random)")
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
  cols <- c(Map(function(c, l) c(col_spec(c, "left"), lab = l), leftcols, leftlabs),
    Map(function(c, l) c(col_spec(c, "right"), lab = l), rightcols, rightlabs))
  names(cols) <- NULL

  het <- x$heterogeneity
  notes <- list()
  het_text <- details_text <- NULL
  if (isTRUE(hetstat) && !is.null(het$Q) && is.finite(het$Q)) {
    n <- msurv_hetnote(het$tau2, het$I2, het$Q, het$Q_df, het$Q_p)
    notes <- c(notes, list(n))
    het_text <- msurv_join(n$pieces, n$sep)$txt
  }
  if (isTRUE(details)) {
    n <- msurv_methodnote(x, prediction)
    notes <- c(notes, n)
    details_text <- paste(vapply(n, function(m) msurv_join(m$pieces, m$sep)$txt, ""), collapse = ". ")
  }

  out <- msurv_forestdraw(lay, cols, notes, log_axis,
    xlab = if (is.null(xlab)) msurv_xlab(x, log_axis) else xlab,
    refline = if (random) x$random$estimate else if (common) x$fixed$estimate else NULL,
    label.left = label.left, label.right = label.right, smlab = smlab, xlim = xlim, at = at,
    col.square = col.square, col.diamond = col.diamond, col.predict = col.predict, cex = cex,
    minwidth = minwidth, style = st)

  invisible(list(
    source = "metasurv",
    rows = rows,
    pooled = pooled,
    leftcols = leftcols,
    rightcols = rightcols,
    leftlabs = leftlabs,
    rightlabs = rightlabs,
    xlim = out$xlim,
    log_axis = log_axis,
    hetstat = het_text,
    details = details_text,
    footer = out$footer,
    ticks = out$ticks,
    texty = out$texty,
    cex = out$cex,
    layout = out$layout
  ))
}

# Short effect name for column headers.
msurv_abbr <- function(measure) {
  switch(measure, "Hazard ratio" = "HR", "RMST difference" = "Difference", "RMST ratio" = "Ratio",
    "Fixed-time survival difference" = "Difference", "Fixed-time survival ratio" = "Ratio", "Effect")
}

msurv_cilab <- function(level, fmt) {
  b <- msurv_cifmt(fmt)
  paste0(substr(b["pre"], 1, 1), round(100 * level), "% CI", substr(b["post"], 1, 1))
}

# Default axis label: the measure, its time unit, and the log scale for ratios.
msurv_xlab <- function(x, log_axis) {
  lab <- if (log_axis) x$natural_scale else x$analysis_scale
  lab <- paste0(toupper(substr(lab, 1, 1)), substring(lab, 2))
  u <- unique(x$data$time_unit)
  if (grepl("RMST difference", x$measure) && length(u) == 1L && !is.na(u) && u != "unspecified") {
    lab <- sprintf("%s (%s)", lab, u)
  }
  if (log_axis) paste(lab, "(log scale)") else lab
}

msurv_fmtp <- function(p) if (p < 0.001) "p < 0.001" else paste("p =", formatC(p, digits = 2, format = "fg"))

msurv_hetnote <- function(tau2, I2, Q, df, p, prefix = "Heterogeneity: ") {
  t2 <- trimws(formatC(tau2, format = "g", digits = 2))
  i2 <- formatC(I2, format = "f", digits = 0)
  pieces <- list(
    msurv_piece(paste0("tau2 = ", t2), bquote(tau^2 * " = " * .(t2))),
    msurv_piece(paste0("I2 = ", i2, "%"), bquote(I^2 * " = " * .(i2) * "%")),
    msurv_piece(sprintf("Q = %.2f (df = %d), %s", Q, as.integer(df), msurv_fmtp(p)))
  )
  if (!is.finite(tau2)) pieces <- pieces[-1]
  msurv_note(pieces, ", ", prefix)
}

msurv_methodnote <- function(x, prediction) {
  pieces <- list(msurv_piece("Inverse-variance weights"))
  if (!is.null(x$random)) {
    pieces <- c(pieces, list(
      msurv_piece(paste0("tau2: ", x$methodtau), bquote(tau^2 * ": " * .(x$methodtau))),
      msurv_piece(paste0("random-effects CI: ", x$random$ci_method))))
  }
  out <- list(msurv_note(pieces, "; "))
  if (prediction) out <- c(out, list(msurv_note(list(msurv_piece(
    paste0("Prediction interval: ", x$random$prediction$method))))))
  out
}

#' @export
plot.metasurv <- function(x, ...) {
  forest(x, ...)
}
