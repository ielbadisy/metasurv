# Refit a metasurv object on a subset of studies (or on new data) with the
# same settings, returning the preferred-model result and heterogeneity.
msurv_refit <- function(x, keep = seq_len(x$k), yi = x$yi[keep], vi = x$vi[keep],
                        study = x$study[keep], model = msurv_preferred_model(x)) {
  suppressWarnings(metasurv(
    yi = yi, vi = vi, study = study, measure = x$measure, model = model,
    methodtau = x$methodtau, hakn = x$hakn, adhochakn = x$adhochakn,
    prediction = "never", level = x$level, analysis_scale = x$analysis_scale,
    natural_scale = x$natural_scale, transform = x$transform
  ))
}

msurv_row_summary <- function(fit, model) {
  r <- fit[[model]]
  h <- fit$heterogeneity
  data.frame(
    k = fit$k, estimate = r$estimate, se = r$se, lower = r$ci[1], upper = r$ci[2],
    tau2 = if (model == "random") r$tau2 else 0,
    I2 = if (fit$k > 1L) h$I2 else NA_real_,
    Q = if (fit$k > 1L) h$Q else NA_real_,
    Q_p = if (fit$k > 1L) h$Q_p else NA_real_
  )
}

#' Leave-One-Out Meta-Analysis
#'
#' Refits the meta-analysis `k` times, each time omitting one study, with the
#' same model, heterogeneity estimator, and interval method as the original
#' fit. Use [forest()] on the result to plot it.
#'
#' @param x A fitted `metasurv` object with at least three studies.
#' @param model Model to refit; defaults to random effects when available.
#' @return A data frame of class `leaveoneout.metasurv`: the omitted study,
#'   the pooled estimate, its SE and confidence interval (analysis scale),
#'   `tau2`, `I2`, and Cochran's Q of each refit.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' leaveoneout(fit)
#' @export
leaveoneout <- function(x, model = NULL) {
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  if (x$k < 3L) stop("Leave-one-out analysis requires at least three studies.", call. = FALSE)
  model <- msurv_preferred_model(x, model)
  rows <- lapply(seq_len(x$k), function(i) {
    cbind(omitted = x$study[i], msurv_row_summary(msurv_refit(x, -i, model = model), model))
  })
  out <- do.call(rbind, rows)
  structure(out, class = c("leaveoneout.metasurv", "data.frame"),
    fit = x, model = model, full = msurv_row_summary(x, model))
}

#' Cumulative Meta-Analysis
#'
#' Adds the studies one at a time, in the order given (for example by
#' publication year), and refits the meta-analysis after each addition with
#' the settings of the original fit. Use [forest()] on the result to plot it.
#' The first rows rest on very few studies; with one study, the random-effects
#' estimate equals that study and Wald intervals are used.
#'
#' @param x A fitted `metasurv` object.
#' @param order Optional numeric or character vector of length `k` giving the
#'   order in which studies are added. Default: the order of the fit.
#' @param model Model to refit; defaults to random effects when available.
#' @return A data frame of class `cumulative.metasurv` with the added study and
#'   the pooled estimate, SE, interval, `tau2`, `I2`, and Q after each step.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' cumulative(fit, order = c(3, 1, 5, 2, 6, 4))
#' @export
cumulative <- function(x, order = NULL, model = NULL) {
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  model <- msurv_preferred_model(x, model)
  ord <- if (is.null(order)) seq_len(x$k) else {
    if (length(order) != x$k) stop("`order` must have one value per study.", call. = FALSE)
    base::order(order)
  }
  rows <- lapply(seq_len(x$k), function(j) {
    cbind(added = x$study[ord[j]],
      msurv_row_summary(msurv_refit(x, ord[seq_len(j)], model = model), model))
  })
  out <- do.call(rbind, rows)
  structure(out, class = c("cumulative.metasurv", "data.frame"), fit = x, model = model)
}

#' Subgroup Meta-Analysis
#'
#' Pools the studies separately within each level of a study-level grouping
#' variable, with the settings of the original fit (a separate `tau2` within
#' each subgroup), and tests for differences between subgroups. The test is
#' `Q_between = sum((mu_g - mu_bar)^2 / se_g^2)` on `G - 1` degrees of freedom,
#' where `mu_g` are the subgroup estimates, `se_g` their conventional (not
#' Knapp-Hartung) standard errors, and `mu_bar` their inverse-variance mean.
#' A meta-regression on the grouping factor, `metareg(x, ~ group)`, gives the
#' alternative test that assumes a common `tau2`.
#'
#' Subgroup contrasts are between-study comparisons: they are observational
#' even when every study is randomized.
#'
#' @param x A fitted `metasurv` object.
#' @param group A vector of length `k` defining the subgroups.
#' @param model Model used within subgroups; defaults to random effects when
#'   available.
#' @return An object of class `subgroup.metasurv` with the per-subgroup
#'   summaries (`groups`), the per-subgroup fits (`fits`), and the test for
#'   subgroup differences (`test`). Use [forest()] to plot it.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' sg <- subgroup(fit, rep(c("early", "late"), each = 3))
#' sg
#' forest(sg)
#' @export
subgroup <- function(x, group, model = NULL) {
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  if (length(group) != x$k || anyNA(group)) {
    stop("`group` must have one non-missing value per study.", call. = FALSE)
  }
  model <- msurv_preferred_model(x, model)
  group <- as.factor(group)
  lev <- levels(droplevels(group))
  if (length(lev) < 2L) stop("`group` must define at least two subgroups.", call. = FALSE)
  fits <- lapply(lev, function(g) msurv_refit(x, which(group == g), model = model))
  names(fits) <- lev
  summ <- do.call(rbind, lapply(fits, msurv_row_summary, model = model))
  summ <- cbind(group = lev, summ)
  rownames(summ) <- NULL
  conv_se <- vapply(fits, function(f) {
    r <- f[[model]]
    sqrt(1 / sum(if (model == "random") 1 / (f$vi + r$tau2) else 1 / f$vi))
  }, numeric(1))
  w <- 1 / conv_se^2
  mu_bar <- sum(w * summ$estimate) / sum(w)
  qb <- sum(w * (summ$estimate - mu_bar)^2)
  test <- list(Q = qb, df = length(lev) - 1L,
    p = stats::pchisq(qb, length(lev) - 1L, lower.tail = FALSE))
  structure(list(groups = summ, fits = fits, test = test, group = group, fit = x,
    model = model), class = "subgroup.metasurv")
}

#' @export
print.subgroup.metasurv <- function(x, digits = 3, ...) {
  g <- x$groups
  if (identical(x$fit$transform, "exp")) {
    g$estimate <- exp(g$estimate)
    g$lower <- exp(g$lower)
    g$upper <- exp(g$upper)
  }
  cat(sprintf("Subgroup analysis (%s, %s model)\n", x$fit$measure, x$model))
  print(format(g[, c("group", "k", "estimate", "lower", "upper", "tau2", "I2")],
    digits = digits), row.names = FALSE)
  cat(sprintf("Test for subgroup differences: Q = %.3f (df = %d), p = %s\n",
    x$test$Q, x$test$df, format.pval(x$test$p, digits = 3)))
  invisible(x)
}

#' Baujat Plot
#'
#' Plots each study's contribution to heterogeneity against its influence on
#' the pooled result (Baujat et al. 2002). The horizontal axis is the squared
#' Pearson residual `(yi - mu)^2 / (vi + tau2)` (with `tau2 = 0` for a
#' fixed-effect fit this is the study's contribution to Cochran's Q); the
#' vertical axis is `(mu_(-i) - mu)^2 / se_(-i)^2`, where `mu_(-i)` and
#' `se_(-i)` come from the fit without study `i`.
#'
#' @param x A fitted `metasurv` object with at least three studies.
#' @param model Model to use; defaults to random effects when available.
#' @param studlab Which points to label: `TRUE` (all), `FALSE` (none), a
#'   logical vector with one value per study, a character vector of study
#'   names, or a single integer `n` for the `n` studies farthest from the
#'   origin (largest scaled contribution plus influence).
#' @param overlap If `FALSE` (default), a label that would overlap one already
#'   drawn is skipped; labels are drawn from the most to the least extreme
#'   study. `TRUE` draws every requested label.
#' @param cex.studlab Size of the study labels.
#' @param xlab,ylab Axis labels.
#' @param main Title; `NULL` (default) draws none.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly, a data frame with the two coordinates per study and
#'   `labelled`, whether the study label was drawn.
#' @references Baujat B, Mahe C, Pignon JP, Hill C (2002). A graphical method
#'   for exploring heterogeneity in meta-analyses: application to a
#'   meta-analysis of 65 trials. Statistics in Medicine 21, 2641-2652.
#' @rdname baujat
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' baujat(fit)
#' @export
baujat.metasurv <- function(x, model = NULL, studlab = TRUE, xlab = NULL, ylab = NULL,
                   main = NULL, style = NULL, overlap = FALSE, cex.studlab = 0.7, ...) {
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  if (x$k < 3L) stop("A Baujat plot requires at least three studies.", call. = FALSE)
  model <- msurv_preferred_model(x, model)
  mu <- x[[model]]$estimate
  tau2 <- if (model == "random") x$random$tau2 else 0
  contribution <- (x$yi - mu)^2 / (x$vi + tau2)
  influence <- vapply(seq_len(x$k), function(i) {
    r <- msurv_refit(x, -i, model = model)[[model]]
    (r$estimate - mu)^2 / r$se^2
  }, numeric(1))
  st <- msurv_style(style)
  op <- graphics::par(family = st$family, las = 1)
  on.exit(graphics::par(op), add = TRUE)
  lab <- msurv_studlab(studlab, x$study, contribution / max(contribution) + influence / max(influence))
  # Labels sit above the points: leave headroom so the top one is not cut by the box.
  ext <- function(v, f) range(v) + c(0, if (any(lab)) f else 0) * diff(range(v))
  args <- list(x = contribution, y = influence, pch = 19, col = st$point,
    xlab = if (is.null(xlab)) (if (model == "fixed") "Contribution to overall heterogeneity" else
      "Squared Pearson residual") else xlab,
    ylab = if (is.null(ylab)) "Influence on overall result" else ylab, main = main,
    xlim = ext(contribution, 0.04), ylim = ext(influence, 0.12))
  dots <- list(...); args[names(dots)] <- dots
  do.call(graphics::plot, args)
  lab <- msurv_labels(contribution, influence, x$study, lab, 3, cex.studlab, overlap)
  invisible(data.frame(study = x$study, contribution = contribution, influence = influence,
    labelled = lab))
}

# Resolve `studlab` to a logical vector; `score` ranks studies for `studlab = n`.
msurv_studlab <- function(studlab, study, score) {
  k <- length(study)
  if (is.character(studlab)) return(study %in% studlab)
  if (is.logical(studlab)) return(rep_len(studlab, k) %in% TRUE)
  if (length(studlab) != 1L) stop("A numeric `studlab` must be a single count.", call. = FALSE)
  seq_len(k) %in% order(score, decreasing = TRUE)[seq_len(min(studlab, k))]
}

# Draw the selected labels, most extreme first (by distance from the plot's lower left corner in
# relative units), skipping those whose box overlaps an earlier one unless `overlap`. Returns the
# drawn mask.
msurv_labels <- function(x, y, labs, keep, pos, cex, overlap) {
  drawn <- rep(FALSE, length(x))
  if (!any(keep)) return(drawn)
  u <- graphics::par("usr")
  w <- graphics::strwidth(labs, cex = cex); h <- graphics::strheight("Mg", cex = cex) * 1.2
  off <- graphics::strheight("M", cex = cex) * 0.6
  cx <- if (pos == 4) x + off + w / 2 else x
  cy <- if (pos == 3) y + off + h / 2 else y
  boxes <- NULL
  for (i in order(-((x - u[1]) / diff(u[1:2]))^2 - ((y - u[3]) / diff(u[3:4]))^2)) {
    if (!keep[i]) next
    b <- c(cx[i] - w[i] / 2, cx[i] + w[i] / 2, cy[i] - h / 2, cy[i] + h / 2)
    hit <- !is.null(boxes) && any(boxes[, 1] < b[2] & boxes[, 2] > b[1] &
      boxes[, 3] < b[4] & boxes[, 4] > b[3])
    if (hit && !overlap) next
    boxes <- rbind(boxes, b); drawn[i] <- TRUE
  }
  graphics::text(x[drawn], y[drawn], labs[drawn], pos = pos, cex = cex, xpd = NA)
  drawn
}

#' Radial (Galbraith) Plot
#'
#' Plots the standardized effects `yi / sqrt(vi + tau2)` against the
#' precisions `1 / sqrt(vi + tau2)` (Galbraith 1988), with `tau2 = 0` for a
#' fixed-effect fit. The line through the origin has slope equal to the pooled
#' estimate; studies outside the dashed band `+/- z` around it deviate from the
#' pooled estimate by more than expected at the fit's confidence level.
#'
#' @param x A fitted `metasurv` object.
#' @param model Model to use; defaults to random effects when available.
#' @param studlab Which points to label, as in [baujat()]: `TRUE`, `FALSE`, a
#'   logical vector, study names, or a single integer `n` for the `n` studies
#'   farthest from the pooled line.
#' @param overlap,cex.studlab Label overlap control and size, as in [baujat()].
#' @param xlab,ylab Axis labels.
#' @param main Title; `NULL` (default) draws none.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly, a data frame with the plotted coordinates.
#' @references Galbraith RF (1988). A note on graphical presentation of
#'   estimated odds ratios from several clinical trials. Statistics in
#'   Medicine 7, 889-894.
#' @rdname radial
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' radial(fit)
#' @export
radial.metasurv <- function(x, model = NULL, studlab = FALSE, xlab = NULL, ylab = NULL,
                   main = NULL, style = NULL, overlap = FALSE, cex.studlab = 0.7, ...) {
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  model <- msurv_preferred_model(x, model)
  tau2 <- if (model == "random") x$random$tau2 else 0
  mu <- x[[model]]$estimate
  prec <- 1 / sqrt(x$vi + tau2)
  z <- x$yi * prec
  zc <- stats::qnorm((1 + x$level) / 2)
  xmax <- max(prec) * 1.05
  st <- msurv_style(style)
  op <- graphics::par(family = st$family, las = 1)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(prec, z, pch = 19, col = st$point, xlim = c(0, xmax),
    ylim = range(c(z, 0, mu * xmax + c(-zc, zc), -zc, zc)),
    xlab = if (is.null(xlab)) "Precision, 1 / SE" else xlab,
    ylab = if (is.null(ylab)) "Standardized effect, estimate / SE" else ylab,
    main = main, ...)
  graphics::abline(0, mu, lwd = 1.5 * st$lwd, col = st$fit)
  graphics::abline(zc, mu, lty = 2, col = st$refline, lwd = st$lwd)
  graphics::abline(-zc, mu, lty = 2, col = st$refline, lwd = st$lwd)
  graphics::abline(h = 0, col = "gray80", lwd = st$lwd)
  lab <- msurv_studlab(studlab, x$study, abs(z - mu * prec))
  msurv_labels(prec, z, x$study, lab, 4, cex.studlab, overlap)
  invisible(data.frame(study = x$study, precision = prec, z = z, slope = mu))
}

#' Egger Regression Test for Funnel Plot Asymmetry
#'
#' Tests whether the study effects are associated with their standard errors,
#' a sign of small-study effects (of which publication bias is one possible
#' cause, alongside genuine heterogeneity and chance).
#'
#' With `model = "lm"` (the classical test of Egger et al. 1997), the effects
#' are regressed on their standard errors by weighted least squares with
#' weights `1 / vi` and a multiplicative dispersion parameter; the slope is
#' tested with a t test on `k - 2` degrees of freedom. This is the same test as
#' Egger's regression of `yi / sei` on `1 / sei`, where the intercept is
#' tested. With `model = "rma"`, the standard error enters a meta-regression
#' ([metareg()]) fitted with the settings of `x`, and its coefficient is tested.
#'
#' The intercept (`limit`) is the estimated effect in a hypothetical study with
#' infinite precision. The test has low power with fewer than about ten
#' studies, and for hazard ratios the standard error is correlated with the
#' log hazard ratio itself, which can inflate the false-positive rate.
#'
#' @param x A fitted `metasurv` object with at least three studies.
#' @param model `"lm"` or `"rma"`.
#' @return An object of class `eggertest` with the test statistic, degrees of
#'   freedom, p-value, slope, and limit estimate.
#' @references Egger M, Davey Smith G, Schneider M, Minder C (1997). Bias in
#'   meta-analysis detected by a simple, graphical test. BMJ 315, 629-634.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' eggertest(fit)
#' @export
eggertest <- function(x, model = c("lm", "rma")) {
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  model <- match.arg(model)
  if (x$k < 3L) stop("The Egger test requires at least three studies.", call. = FALSE)
  if (length(unique(x$sei)) == 1L) {
    stop("The Egger test needs studies with different standard errors.", call. = FALSE)
  }
  if (model == "lm") {
    X <- cbind("(Intercept)" = 1, sei = x$sei)
    fit <- msurv_wls(x$yi, X, 1 / x$vi)
    df <- x$k - 2L
    s2 <- fit$rss / df
    se <- sqrt(diag(fit$vb) * s2)
    stat <- fit$b[2] / se[2]
    out <- list(statistic = unname(stat), df = df,
      p = unname(2 * stats::pt(abs(stat), df, lower.tail = FALSE)),
      distribution = "t", slope = unname(fit$b[2]), limit = unname(fit$b[1]),
      limit_se = unname(se[1]))
  } else {
    mr <- metareg(x, mods = cbind(sei = x$sei))
    cf <- mr$coefficients
    out <- list(statistic = cf$statistic[2], df = if (mr$hakn) mr$df else NA_real_,
      p = cf$p[2], distribution = if (mr$hakn) "t" else "z", slope = cf$estimate[2],
      limit = cf$estimate[1], limit_se = cf$se[1])
  }
  structure(c(out, list(model = model, k = x$k, measure = x$measure,
    transform = x$transform)), class = "eggertest")
}

#' @export
print.eggertest <- function(x, digits = 4, ...) {
  cat(sprintf("Egger regression test for funnel plot asymmetry (%s)\n",
    if (x$model == "lm") "weighted regression with multiplicative dispersion" else
      "meta-regression on the standard error"))
  cat(sprintf("k = %d; %s = %s%s, p = %s\n", x$k, x$distribution,
    formatC(x$statistic, format = "f", digits = digits),
    if (is.na(x$df)) "" else sprintf(" (df = %d)", as.integer(x$df)),
    format.pval(x$p, digits = 3)))
  cat(sprintf("Limit estimate (SE -> 0): %s\n",
    formatC(msurv_transform_value(x$limit, x$transform), format = "f", digits = digits)))
  invisible(x)
}

#' Trim-and-Fill
#'
#' Duval and Tweedie's nonparametric trim-and-fill method. The number of
#' studies missing on one side of the funnel plot is estimated with the `L0`
#' (default) or `R0` estimator by iterating: trim the `k0` most extreme
#' studies on the asymmetric side, re-estimate the centre with the settings of
#' `x`, and recount. The trimmed studies are then mirrored about the final
#' centre and the meta-analysis is refitted to the filled data. When `side` is
#' not given, it is chosen from the sign of the slope of a meta-regression of
#' the effects on their standard errors (`"left"` when all standard errors are
#' equal).
#'
#' Trim-and-fill is a sensitivity analysis. Its adjusted estimate assumes that
#' asymmetry is caused by suppression of the most extreme small studies, which
#' is one explanation among several, and it does not estimate the true effect.
#'
#' @param x A fitted `metasurv` object with at least three studies.
#' @param side `"left"` or `"right"`: the side on which studies are assumed
#'   missing.
#' @param estimator `"L0"` or `"R0"`.
#' @param maxiter Maximum number of iterations.
#' @param ... Not used.
#' @return An object of class `trimfill.metasurv`: `k0` (estimated number of
#'   missing studies), its standard error `se_k0`, `side`, the refitted
#'   `metasurv` object on the filled data (`fit`), and a logical `filled`
#'   marking the imputed studies. Use [funnel()] to plot it.
#' @references Duval S, Tweedie R (2000). Trim and fill: a simple
#'   funnel-plot-based method of testing and adjusting for publication bias in
#'   meta-analysis. Biometrics 56, 455-463.
#' @rdname trimfill
#' @method trimfill metasurv
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' tf <- trimfill(fit)
#' tf
#' funnel(tf)
#' @export
trimfill.metasurv <- function(x, side = NULL, estimator = c("L0", "R0"),
                              maxiter = 100, ...) {
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  estimator <- match.arg(estimator)
  if (x$k < 3L) stop("Trim-and-fill requires at least three studies.", call. = FALSE)
  model <- msurv_preferred_model(x)
  method <- if (model == "fixed") "FE" else x$methodtau
  if (is.null(side) && length(unique(x$sei)) == 1L) {
    side <- "left"
  }
  if (is.null(side)) {
    X <- cbind("(Intercept)" = 1, sei = sqrt(x$vi))
    slope <- msurv_rma(x$yi, x$vi, X, method, FALSE, FALSE, x$level)$b[2]
    side <- if (slope < 0) "right" else "left"
  } else {
    side <- match.arg(side, c("left", "right"))
  }
  center <- function(y, v) {
    msurv_rma(y, v, matrix(1, length(y), 1, dimnames = list(NULL, "(Intercept)")),
      method, FALSE, FALSE, x$level)$b[1]
  }
  yi <- if (side == "right") -x$yi else x$yi
  ix <- order(yi)
  yi <- yi[ix]
  vi <- x$vi[ix]
  k <- length(yi)
  tol <- 1e-8 * max(abs(yi))
  k0 <- 0
  k0_old <- -1
  iter <- 0
  se_k0 <- NA_real_
  while (k0 != k0_old) {
    k0_old <- k0
    iter <- iter + 1
    if (iter > maxiter) stop("Trim-and-fill did not converge.", call. = FALSE)
    keep <- seq_len(k - k0)
    beta <- unname(center(yi[keep], vi[keep]))
    rs <- msurv_tfrank(yi - beta, tol)
    if (estimator == "R0") {
      # R0 = length of the rightmost run of positive ranks - 1 (Duval & Tweedie 2000); counting
      # ranks above the largest negative one keeps that meaning under average (tied) ranks
      k0 <- sum(abs(rs) > max(0, -rs[rs < 0])) - 1
      se_k0 <- sqrt(2 * max(0, k0) + 2)
    } else {
      sr <- sum(rs[rs > 0])
      k0 <- (4 * sr - k * (k + 1)) / (2 * k - 1)
      var_sr <- (k * (k + 1) * (2 * k + 1) + 10 * k0^3 + 27 * k0^2 + 17 * k0 -
        18 * k * k0^2 - 18 * k * k0 + 6 * k^2 * k0) / 24
      se_k0 <- 4 * sqrt(var_sr) / (2 * k - 1)
    }
    k0 <- max(0, round(k0))
    se_k0 <- max(0, se_k0)
  }
  if (k0 > 0) {
    idx <- (k - k0 + 1):k
    mirrored <- 2 * beta - yi[idx]
    if (side == "right") mirrored <- -mirrored
    fill_y <- c(x$yi, mirrored)
    fill_v <- c(x$vi, vi[idx])
    fill_s <- c(x$study, paste("Filled", seq_len(k0)))
    fit <- msurv_refit(x, yi = fill_y, vi = fill_v, study = fill_s, model = model)
  } else {
    fit <- msurv_refit(x, model = model)
  }
  structure(list(k0 = k0, se_k0 = se_k0, side = side, estimator = estimator,
    fit = fit, filled = c(rep(FALSE, x$k), rep(TRUE, k0)), original = x,
    model = model), class = "trimfill.metasurv")
}

# Signed ranks of centred effects. Floating-point noise in the centre (~1e-16, platform dependent)
# otherwise flips the sign of a study at the centre and breaks mirror-image ties, so a symmetric
# funnel could yield k0 > 0: deviations below `tol` count as zero and gaps below `tol` as ties
# (average ranks), which leaves untied data ranked exactly as metafor::trimfill does.
msurv_tfrank <- function(yc, tol) {
  yc[abs(yc) < tol] <- 0
  a <- abs(yc); o <- order(a); g <- integer(length(a))
  g[o] <- cumsum(c(TRUE, diff(a[o]) > tol))
  sign(yc) * rank(g)
}

#' @export
print.trimfill.metasurv <- function(x, digits = 3, ...) {
  r0 <- x$original[[x$model]]
  r1 <- x$fit[[x$model]]
  tr <- function(v) formatC(msurv_transform_value(v, x$fit$transform), format = "f", digits = digits)
  cat(sprintf("Trim-and-fill (%s estimator): %d %s imputed on the %s side (SE = %.2f)\n",
    x$estimator, as.integer(x$k0), if (x$k0 == 1) "study" else "studies", x$side, x$se_k0))
  cat(sprintf("Original %s estimate: %s [%s; %s]\n", x$model, tr(r0$estimate), tr(r0$ci[1]), tr(r0$ci[2])))
  cat(sprintf("Filled   %s estimate: %s [%s; %s] (k = %d)\n", x$model, tr(r1$estimate),
    tr(r1$ci[1]), tr(r1$ci[2]), x$fit$k))
  cat("Trim-and-fill is a sensitivity analysis, not a bias-corrected estimate.\n")
  invisible(x)
}

#' @export
funnel.trimfill.metasurv <- function(x, ...) {
  msurv_funnel(x$fit, filled = x$filled, ...)
}
