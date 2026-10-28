msurv_pretty_num <- function(x, digits = 2) {
  out <- rep("", length(x))
  ok <- is.finite(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
  out
}

msurv_measure_to_meta_sm <- function(x) {
  cls <- class(x)

  if ("metasurv_hr" %in% cls) {
    return("HR")
  }

  if ("metasurv_rmst_ratio" %in% cls || "metasurv_survratio" %in% cls) {
    return("ROM")
  }

  if ("metasurv_survdiff" %in% cls) {
    return("RD")
  }

  "MD"
}

msurv_method_random_ci <- function(x) {
  if (is.null(x$random)) {
    return("classic")
  }

  if (grepl("Hartung-Knapp", x$random$ci_method, fixed = TRUE)) {
    return("HK")
  }

  "classic"
}

msurv_build_meta_data <- function(x) {
  base <- if (is.null(x$data)) {
    data.frame(studlab = x$study, stringsAsFactors = FALSE)
  } else {
    x$data
  }

  if ("study" %in% names(base) && !"studlab" %in% names(base)) {
    names(base)[names(base) == "study"] <- "studlab"
  }

  if (!"studlab" %in% names(base)) {
    base$studlab <- x$study
  }

  base$.studlab <- x$study
  base$.TE <- x$yi
  base$.seTE <- x$sei
  base
}

msurv_normalize_meta_cols <- function(cols) {
  cols <- gsub("^col\\.", "", cols)
  cols[cols == "w.common"] <- "w.fixed"
  cols <- cols[nzchar(cols)]
  unname(cols)
}

msurv_weight_col_default <- function(x, weight.study) {
  weight.study <- match.arg(weight.study, c("same", "common", "random"))

  if (weight.study == "same") {
    return(if (!is.null(x$random)) "w.random" else "w.fixed")
  }

  if (weight.study == "common") {
    return("w.fixed")
  }

  "w.random"
}

msurv_to_meta_cols <- function(cols, x, side, weight.study) {
  if (is.null(cols)) {
    if (side == "left") {
      cols <- "studlab"
    } else {
      cols <- c("effect.ci", msurv_weight_col_default(x, weight.study))
    }
  }

  if (isFALSE(cols)) {
    return(FALSE)
  }

  cols <- as.character(cols)
  cols[cols == "w.fixed"] <- "w.common"
  cols
}

msurv_default_labs <- function(cols, x) {
  defaults <- c(
    studlab = "Study",
    effect = "Effect",
    ci = sprintf("%d%% CI", round(100 * x$level)),
    effect.ci = sprintf("Effect [%d%% CI]", round(100 * x$level)),
    w.fixed = "Weight (fixed)",
    w.random = "Weight (random)",
    tau = "Tau",
    time = "Time"
  )

  out <- defaults[cols]
  missing <- is.na(out)
  out[missing] <- cols[missing]
  unname(out)
}

msurv_complete_labs <- function(cols, labs, x) {
  if (isFALSE(cols)) {
    return(FALSE)
  }

  defaults <- msurv_default_labs(cols, x)

  if (is.null(labs)) {
    return(defaults)
  }

  labs <- as.character(labs)

  if (length(labs) > length(cols)) {
    stop("Too many labels supplied for the selected forest columns.", call. = FALSE)
  }

  out <- defaults
  out[seq_along(labs)] <- labs
  out
}

msurv_as_meta_object <- function(x) {
  if (!requireNamespace("meta", quietly = TRUE)) {
    stop(
      "Install the `meta` package to use `forest.metasurv()`. ",
      "This method now delegates to `meta::forest()` for publication-style output.",
      call. = FALSE
    )
  }

  data_meta <- msurv_build_meta_data(x)
  method_predict <- if (!is.null(x$random$prediction)) "V" else "V"

  m <- meta::metagen(
    TE = x$yi,
    seTE = x$sei,
    studlab = x$study,
    data = data_meta,
    sm = msurv_measure_to_meta_sm(x),
    common = !is.null(x$fixed),
    random = !is.null(x$random),
    prediction = !is.null(x$random$prediction),
    method.tau = x$method_tau,
    method.random.ci = msurv_method_random_ci(x),
    method.predict = method_predict,
    backtransf = FALSE,
    keepdata = TRUE,
    warn = FALSE
  )

  zcrit <- stats::qnorm((1 + x$level) / 2)
  m$studlab <- x$study
  m$data <- data_meta
  m$TE <- x$yi
  m$seTE <- x$sei
  m$lower <- x$yi - zcrit * x$sei
  m$upper <- x$yi + zcrit * x$sei
  m$level <- 100 * x$level
  m$level.ma <- 100 * x$level
  m$level.predict <- 100 * x$level
  m$common <- !is.null(x$fixed)
  m$fixed <- !is.null(x$fixed)
  m$random <- !is.null(x$random)
  m$prediction <- !is.null(x$random$prediction)
  m$overall <- TRUE
  m$overall.hetstat <- TRUE
  m$method.tau <- x$method_tau
  m$method.random.ci <- msurv_method_random_ci(x)
  m$method.predict <- if (!is.null(x$random$prediction)) x$random$prediction$method else m$method.predict
  m$Q <- x$heterogeneity$Q
  m$df.Q <- x$heterogeneity$Q_df
  m$pval.Q <- x$heterogeneity$Q_p
  m$tau2 <- x$heterogeneity$tau2
  m$tau <- sqrt(x$heterogeneity$tau2)
  m$H <- if (is.finite(x$heterogeneity$H2)) sqrt(x$heterogeneity$H2) else NA_real_
  m$I2 <- x$heterogeneity$I2
  m$text.common <- "Fixed-effect model"
  m$text.fixed <- "Fixed-effect model"
  m$text.random <- "Random-effects model"
  m$text.predict <- "Prediction interval"
  m$label.left <- if (!is.null(x$label.left)) x$label.left else m$label.left
  m$label.right <- if (!is.null(x$label.right)) x$label.right else m$label.right

  if (!is.null(x$fixed)) {
    m$w.common <- x$fixed$weights
    m$w.fixed <- x$fixed$weights
    m$TE.common <- x$fixed$estimate
    m$TE.fixed <- x$fixed$estimate
    m$seTE.common <- x$fixed$se
    m$seTE.fixed <- x$fixed$se
    m$lower.common <- x$fixed$ci[1]
    m$upper.common <- x$fixed$ci[2]
    m$lower.fixed <- x$fixed$ci[1]
    m$upper.fixed <- x$fixed$ci[2]
  }

  if (!is.null(x$random)) {
    m$w.random <- x$random$weights
    m$TE.random <- x$random$estimate
    m$seTE.random <- x$random$se
    m$lower.random <- x$random$ci[1]
    m$upper.random <- x$random$ci[2]
    m$df.random <- if (grepl("Hartung-Knapp", x$random$ci_method, fixed = TRUE)) x$k - 1 else NA_real_
    if (!is.null(x$random$prediction)) {
      m$lower.predict <- x$random$prediction$interval[1]
      m$upper.predict <- x$random$prediction$interval[2]
      m$df.predict <- x$random$prediction$df
    }
  }

  m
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
#' Delegates rendering to `meta::forest()` after adapting the fitted
#' `metasurv` object to a `meta::metagen` object. This uses the actual plotting
#' code path from the `meta` package instead of a local approximation.
#'
#' @param x A fitted `metasurv` object.
#' @param sortvar Optional ordering variable for study rows.
#' @param common Logical; print the fixed-effect pooled row if available.
#' @param random Logical; print the random-effects pooled row if available.
#' @param overall Logical; if `FALSE`, suppress pooled rows.
#' @param leftcols Columns shown on the left.
#' @param leftlabs Optional labels for left columns.
#' @param rightcols Columns shown on the right.
#' @param rightlabs Optional labels for right columns.
#' @param weight.study Which model's study weights to print by default on the
#'   right side. One of `"same"`, `"common"`, or `"random"`.
#' @param backtransf Logical; if `TRUE`, display ratio measures on the natural
#'   scale.
#' @param xlim Optional x-axis limits. For ratio measures with
#'   `backtransf = TRUE`, limits must be on the natural scale.
#' @param xlab Optional x-axis label.
#' @param smlab Optional summary-measure label shown above the forest region.
#' @param label.left Optional label shown below the left side of the forest axis.
#' @param label.right Optional label shown below the right side of the forest
#'   axis.
#' @param text.common Label for the fixed-effect pooled row.
#' @param text.random Label for the random-effects pooled row.
#' @param prediction Logical; print the random-effects prediction interval row
#'   if available.
#' @param text.predict Label for the prediction interval row.
#' @param hetstat Logical; print heterogeneity statistics beneath the plot.
#' @param details Logical; print details on model fitting methods.
#' @param header.line Logical; draw a separating line beneath the headers.
#' @param digits Number of digits for effects and intervals.
#' @param digits.weight Number of digits for weights.
#' @param just.studlab Justification for the study label column.
#' @param just.addcols Justification for additional columns.
#' @param col.study Line and point colour for study rows.
#' @param col.square Fill colour for study squares.
#' @param col.square.lines Border colour for study squares.
#' @param col.diamond Fill colour for pooled diamonds.
#' @param col.diamond.lines Border colour for pooled diamonds.
#' @param col.label Text colour.
#' @param col.header.line Colour of the header separator line.
#' @param cex Overall text scaling factor.
#' @param ... Passed on to `meta::forest()`.
#'
#' @return Invisibly returns the list produced by `meta::forest()`.
#' @export
forest.metasurv <- function(x,
                            sortvar = NULL,
                            common = !is.null(x$fixed),
                            random = !is.null(x$random),
                            overall = TRUE,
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
                            prediction = FALSE,
                            text.predict = "Prediction interval",
                            hetstat = TRUE,
                            details = TRUE,
                            header.line = TRUE,
                            digits = 2,
                            digits.weight = 1,
                            just.studlab = c("left", "center", "right"),
                            just.addcols = c("right", "center", "left"),
                            col.study = "black",
                            col.square = "black",
                            col.square.lines = "black",
                            col.diamond = "gray70",
                            col.diamond.lines = "black",
                            col.label = "black",
                            col.header.line = "gray50",
                            cex = 0.9,
                            ...) {
  if (isTRUE(prediction) && (is.null(x$random) || is.null(x$random$prediction))) {
    stop(
      "No prediction interval is stored. Refit with at least five studies or set `prediction = \"always\"` explicitly.",
      call. = FALSE
    )
  }
  meta_obj <- msurv_as_meta_object(x)
  meta_obj$text.common <- text.common
  meta_obj$text.fixed <- text.common
  meta_obj$text.random <- text.random
  meta_obj$text.predict <- text.predict
  meta_obj$label.left <- if (!is.null(label.left)) label.left else meta_obj$label.left
  meta_obj$label.right <- if (!is.null(label.right)) label.right else meta_obj$label.right
  meta_obj$backtransf <- backtransf

  meta_leftcols <- msurv_to_meta_cols(leftcols, x, "left", weight.study)
  meta_rightcols <- msurv_to_meta_cols(rightcols, x, "right", weight.study)
  meta_leftlabs <- msurv_complete_labs(msurv_normalize_meta_cols(meta_leftcols), leftlabs, x)
  meta_rightlabs <- msurv_complete_labs(msurv_normalize_meta_cols(meta_rightcols), rightlabs, x)

  out <- meta::forest(
    meta_obj,
    sortvar = sortvar,
    common = common,
    random = random,
    overall = overall,
    prediction = prediction,
    leftcols = meta_leftcols,
    rightcols = meta_rightcols,
    leftlabs = meta_leftlabs,
    rightlabs = meta_rightlabs,
    weight.study = match.arg(weight.study),
    backtransf = backtransf,
    xlim = xlim,
    xlab = if (is.null(xlab)) "" else xlab,
    smlab = if (is.null(smlab)) x$measure else smlab,
    label.left = label.left,
    label.right = label.right,
    text.common = text.common,
    text.random = text.random,
    text.predict = text.predict,
    hetstat = hetstat,
    details = details,
    header.line = header.line,
    digits = digits,
    digits.weight = digits.weight,
    just.studlab = match.arg(just.studlab),
    just.addcols = match.arg(just.addcols),
    col.study = col.study,
    col.square = col.square,
    col.square.lines = col.square.lines,
    col.diamond = col.diamond,
    col.diamond.lines = col.diamond.lines,
    col.label = col.label,
    col.header.line = col.header.line,
    fontsize = 10 * cex,
    ...
  )

  out$leftcols <- msurv_normalize_meta_cols(out$leftcols)
  out$rightcols <- msurv_normalize_meta_cols(out$rightcols)
  out$leftlabs <- meta_leftlabs
  out$rightlabs <- meta_rightlabs
  out$source <- "meta::forest"
  out$meta_object <- meta_obj
  invisible(out)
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
