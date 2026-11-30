# Weighted least-squares pieces for a design matrix X and weights w.
msurv_wls <- function(yi, X, w) {
  XtW <- t(X * w)
  vb <- solve(XtW %*% X)
  b <- drop(vb %*% XtW %*% yi)
  e <- drop(yi - X %*% b)
  list(b = b, vb = vb, e = e, rss = sum(w * e^2))
}

# Trace of P = W - W X (X'WX)^-1 X'W.
msurv_trace_p <- function(X, w) {
  XtW <- t(X * w)
  vb <- solve(XtW %*% X)
  sum(w) - sum(diag(vb %*% (XtW %*% (X * w))))
}

msurv_tau2_dl_x <- function(yi, vi, X) {
  k <- length(yi)
  p <- ncol(X)
  if (k <= p) return(0)
  w <- 1 / vi
  qe <- msurv_wls(yi, X, w)$rss
  max((qe - (k - p)) / msurv_trace_p(X, w), 0)
}

msurv_tau2_pm_x <- function(yi, vi, X) {
  k <- length(yi)
  p <- ncol(X)
  if (k <= p) return(0)
  f <- function(tau2) msurv_wls(yi, X, 1 / (vi + tau2))$rss - (k - p)
  if (f(0) <= 0) return(0)
  upper <- max(1, msurv_tau2_dl_x(yi, vi, X), stats::var(yi))
  while (f(upper) > 0 && upper < 1e7) upper <- upper * 2
  stats::uniroot(f, c(0, upper), tol = 1e-10)$root
}

msurv_tau2_reml_x <- function(yi, vi, X) {
  k <- length(yi)
  p <- ncol(X)
  if (k <= p) return(0)
  objective <- function(tau2) {
    w <- 1 / (vi + tau2)
    fit <- msurv_wls(yi, X, w)
    0.5 * (sum(log(vi + tau2)) +
      as.numeric(determinant(t(X * w) %*% X, logarithm = TRUE)$modulus) +
      fit$rss)
  }
  upper <- max(1, msurv_tau2_dl_x(yi, vi, X), stats::var(yi))
  repeat {
    fit <- stats::optimize(objective, interval = c(0, upper), tol = 1e-10)
    if (fit$minimum < 0.99 * upper || upper >= 1e7) {
      if (objective(0) <= fit$objective) return(0)
      return(msurv_reml_polish(yi, vi, X, max(fit$minimum, 0)))
    }
    upper <- upper * 2
  }
}

# optimize() locates the REML maximum only to about the square root of machine
# precision because the likelihood is flat there. Refine by solving the REML
# score equation sum(w^2 e^2) = tr(P) in a bracket around the optimize() value.
msurv_reml_polish <- function(yi, vi, X, start) {
  score <- function(tau2) {
    w <- 1 / (vi + tau2)
    sum(w^2 * msurv_wls(yi, X, w)$e^2) - msurv_trace_p(X, w)
  }
  lo <- start / 2
  hi <- start * 2
  if (start <= 0 || !(score(lo) > 0 && score(hi) < 0)) return(start)
  stats::uniroot(score, c(lo, hi), tol = 1e-14 * max(1, start), maxiter = 200)$root
}

# Same scale-invariance device as msurv_tau2(): solve on data rescaled by the
# mean within-study variance, then scale tau^2 back.
msurv_tau2_x <- function(yi, vi, X, methodtau) {
  s <- mean(vi)
  ys <- yi / sqrt(s)
  vs <- vi / s
  s * switch(methodtau,
    "FE" = 0,
    "DL" = msurv_tau2_dl_x(ys, vs, X),
    "PM" = msurv_tau2_pm_x(ys, vs, X),
    "REML" = msurv_tau2_reml_x(ys, vs, X)
  )
}

# Mixed-effects (or fixed-effect, methodtau = "FE") meta-regression engine.
msurv_rma <- function(yi, vi, X, methodtau, hakn, adhochakn, level, btt = NULL) {
  k <- length(yi)
  p <- ncol(X)
  tau2 <- msurv_tau2_x(yi, vi, X, methodtau)
  w <- 1 / (vi + tau2)
  fit <- msurv_wls(yi, X, w)
  vb <- fit$vb
  df <- NA_real_
  s2 <- NA_real_
  if (hakn) {
    s2 <- fit$rss / (k - p)
    if (adhochakn) s2 <- max(1, s2)
    vb <- s2 * vb
    df <- k - p
  }
  se <- sqrt(diag(vb))
  stat <- fit$b / se
  crit <- if (hakn) stats::qt((1 + level) / 2, df) else stats::qnorm((1 + level) / 2)
  pval <- if (hakn) 2 * stats::pt(abs(stat), df, lower.tail = FALSE) else
    2 * stats::pnorm(abs(stat), lower.tail = FALSE)
  names(fit$b) <- colnames(X)
  dimnames(vb) <- list(colnames(X), colnames(X))
  coefs <- data.frame(
    estimate = fit$b, se = se, statistic = stat, p = pval,
    lower = fit$b - crit * se, upper = fit$b + crit * se,
    row.names = colnames(X)
  )

  # Omnibus test of the moderators.
  if (is.null(btt)) btt <- if (colnames(X)[1] == "(Intercept)") seq_len(p)[-1] else seq_len(p)
  qm <- NULL
  if (length(btt)) {
    bm <- fit$b[btt]
    QM <- drop(t(bm) %*% solve(vb[btt, btt, drop = FALSE]) %*% bm)
    m <- length(btt)
    qm <- if (hakn) {
      list(statistic = QM / m, df1 = m, df2 = k - p, distribution = "F",
        p = stats::pf(QM / m, m, k - p, lower.tail = FALSE))
    } else {
      list(statistic = QM, df1 = m, df2 = NA_real_, distribution = "chisq",
        p = stats::pchisq(QM, m, lower.tail = FALSE))
    }
    qm$coefficients <- btt
  }

  # Residual heterogeneity, using the within-study weights only.
  w0 <- 1 / vi
  QE <- msurv_wls(yi, X, w0)$rss
  typical <- (k - p) / msurv_trace_p(X, w0)
  list(
    coefficients = coefs, b = fit$b, vb = vb, tau2 = tau2,
    weights = w, residuals = fit$e, fitted = drop(X %*% fit$b),
    s2 = s2, df = df, crit = crit,
    QE = QE, QE_df = k - p, QE_p = stats::pchisq(QE, k - p, lower.tail = FALSE),
    I2 = if (methodtau == "FE") max(0, 100 * (QE - (k - p)) / QE) else 100 * tau2 / (tau2 + typical),
    QM = qm
  )
}

msurv_build_mods <- function(mods, data, k) {
  if (inherits(mods, "formula")) {
    if (length(mods) != 2L) stop("`mods` must be a one-sided formula such as `~ year`.", call. = FALSE)
    if (is.null(data)) stop("Supply `data` with one row per study to evaluate `mods`.", call. = FALSE)
    mf <- stats::model.frame(mods, data = data, na.action = stats::na.fail)
    X <- stats::model.matrix(mods, mf)
    attr(X, "assign") <- NULL
    attr(X, "contrasts") <- NULL
  } else {
    X <- as.matrix(mods)
    if (!is.numeric(X)) stop("`mods` must be numeric when it is not a formula.", call. = FALSE)
    if (is.null(colnames(X))) {
      colnames(X) <- if (ncol(X) == 1L) "mods" else paste0("mods", seq_len(ncol(X)))
    }
    X <- cbind("(Intercept)" = 1, X)
  }
  if (nrow(X) != k) stop("`mods` must give one value per study.", call. = FALSE)
  if (any(!is.finite(X))) stop("Moderators must be finite and non-missing.", call. = FALSE)
  if (qr(X)$rank < ncol(X)) stop("The moderator design matrix is not of full rank.", call. = FALSE)
  X
}

#' Meta-Regression
#'
#' Fits a mixed-effects meta-regression of the study effects of a fitted
#' `metasurv` object on one or more study-level moderators. The model is
#' `yi = x_i' beta + u_i + e_i`, with `u_i ~ N(0, tau2)` (residual
#' heterogeneity) and `e_i ~ N(0, vi)`. With `model = "fixed"`, `tau2 = 0`.
#'
#' The residual heterogeneity `tau2` is estimated by the method-of-moments
#' estimator of DerSimonian and Laird generalized to moderators (Raudenbush
#' 2009), the Paule-Mandel estimator (generalized Q equal to `k - p`), or
#' restricted maximum likelihood. Coefficients are weighted least-squares
#' estimates with weights `1 / (vi + tau2)`. With `hakn = TRUE` the covariance
#' matrix is multiplied by `s2 = sum(w e^2) / (k - p)` (Knapp and Hartung
#' 2003), truncated below at 1 when `adhochakn = TRUE`, and tests use the t
#' and F distributions on `k - p` degrees of freedom. A fixed-effect meta-regression
#' (`model = "fixed"`) always uses Wald z and chi-squared tests.
#'
#' Reported alongside the coefficients: the omnibus test of the moderators
#' (`QM`), the test for residual heterogeneity (`QE`), residual `I2`, and the
#' pseudo-`R2`, the proportional reduction in `tau2` relative to the
#' intercept-only model fitted with the same estimator (0 when that `tau2` is 0, as in
#' `metafor`). For a fixed-effect model `I2` is `max(0, (QE - df) / QE)`.
#'
#' Meta-regression is observational at the study level: an association between
#' a moderator and the effect does not show that the moderator modifies the
#' effect within studies, and with few studies it has low power and a high
#' false-positive rate when many moderators are explored.
#'
#' @param x A fitted `metasurv` object.
#' @param mods A one-sided formula (evaluated in `data`), or a numeric vector
#'   or matrix with one row per study. An intercept is always included.
#' @param data A data frame with one row per study, in the order of the fit,
#'   holding the variables used in `mods`.
#' @param model `"random"` (mixed effects) or `"fixed"`. Defaults to the
#'   random-effects model when the fit contains one.
#' @param methodtau Estimator of the residual heterogeneity.
#' @param hakn,adhochakn Knapp-Hartung adjustment and its truncation.
#' @param method_tau,adhoc_hakn Deprecated spellings of `methodtau` and
#'   `adhochakn`; still accepted with a deprecation warning.
#' @param level Confidence level.
#' @param btt Indices of the coefficients tested by the omnibus test. Default:
#'   all except the intercept.
#'
#' @return An object of class `metareg`.
#' @references
#' Knapp G, Hartung J (2003). Improved tests for a random effects
#' meta-regression with a single covariate. Statistics in Medicine 22,
#' 2693-2710.
#'
#' Raudenbush SW (2009). Analyzing effect sizes: random-effects models. In
#' The Handbook of Research Synthesis and Meta-Analysis, 2nd ed.
#' @examples
#' fit <- metahr(hr = c(0.62, 0.81, 0.70, 0.95, 0.55, 0.88),
#'   lower = c(0.45, 0.66, 0.52, 0.78, 0.38, 0.70),
#'   upper = c(0.85, 0.99, 0.94, 1.16, 0.80, 1.11),
#'   study = paste("Trial", 1:6))
#' mr <- metareg(fit, ~ year, data = data.frame(year = c(2004, 2008, 2010,
#'   2015, 2003, 2019)))
#' mr
#' @export
metareg <- function(x, mods, data = NULL, model = NULL,
                    methodtau = x$methodtau, hakn = x$hakn,
                    adhochakn = x$adhochakn, level = x$level, btt = NULL,
                    method_tau = NULL, adhoc_hakn = NULL) {
  methodtau <- msurv_deprecated_arg(methodtau, method_tau, "methodtau", "method_tau")
  adhochakn <- msurv_deprecated_arg(adhochakn, adhoc_hakn, "adhochakn", "adhoc_hakn")
  if (!inherits(x, "metasurv")) stop("`x` must be a fitted `metasurv` object.", call. = FALSE)
  model <- if (is.null(model)) (if (!is.null(x$random)) "random" else "fixed") else
    match.arg(model, c("random", "fixed"))
  methodtau <- match.arg(methodtau, c("REML", "PM", "DL"))
  msurv_assert_probability(level, "level")
  X <- msurv_build_mods(mods, data, x$k)
  p <- ncol(X)
  if (x$k - p < 1L) stop("Meta-regression needs more studies than coefficients.", call. = FALSE)
  if (!is.null(btt)) {
    btt <- as.integer(btt)
    if (any(btt < 1L | btt > p)) stop("`btt` must index model coefficients.", call. = FALSE)
  }
  method_used <- if (model == "fixed") "FE" else methodtau
  # Knapp-Hartung rescales a random-effects variance; a fixed-effect model keeps Wald z tests
  if (model == "fixed") hakn <- adhochakn <- FALSE
  res <- msurv_rma(x$yi, x$vi, X, method_used, hakn, adhochakn, level, btt)

  R2 <- NA_real_
  if (model == "random") {
    tau2_0 <- msurv_tau2_x(x$yi, x$vi, matrix(1, x$k, 1, dimnames = list(NULL, "(Intercept)")),
      methodtau)
    R2 <- if (tau2_0 > 0) max(0, 100 * (tau2_0 - res$tau2) / tau2_0) else 0
  }

  structure(c(res, list(
    call = match.call(), X = X, yi = x$yi, vi = x$vi, study = x$study, k = x$k,
    p = p, model = model, methodtau = method_used, hakn = hakn,
    adhochakn = adhochakn, level = level, R2 = R2, measure = x$measure,
    analysis_scale = x$analysis_scale, natural_scale = x$natural_scale,
    transform = x$transform, mods = mods
  )), class = "metareg")
}

#' @export
print.metareg <- function(x, digits = 4, ...) {
  cat(sprintf("Meta-regression (%s): %s model, k = %d\n", x$measure,
    if (x$model == "fixed") "fixed-effect" else "mixed-effects", x$k))
  if (x$model == "random") {
    cat(sprintf("tau2 (residual, %s) = %s; I2 (residual) = %.1f%%; R2 = %s\n",
      x$methodtau, formatC(x$tau2, format = "g", digits = digits), x$I2,
      if (is.na(x$R2)) "NA" else sprintf("%.1f%%", x$R2)))
  }
  cat(sprintf("Residual heterogeneity: QE = %.3f (df = %d), p = %s\n",
    x$QE, as.integer(x$QE_df), format.pval(x$QE_p, digits = 3)))
  if (!is.null(x$QM)) {
    if (x$QM$distribution == "F") {
      cat(sprintf("Moderators: F(%d, %d) = %.3f, p = %s\n", x$QM$df1, as.integer(x$QM$df2),
        x$QM$statistic, format.pval(x$QM$p, digits = 3)))
    } else {
      cat(sprintf("Moderators: QM = %.3f (df = %d), p = %s\n", x$QM$statistic,
        x$QM$df1, format.pval(x$QM$p, digits = 3)))
    }
  }
  cat(sprintf("\nCoefficients (%s scale; %s):\n", x$analysis_scale,
    if (x$hakn) "Knapp-Hartung t tests" else "Wald z tests"))
  print(round(x$coefficients, digits))
  invisible(x)
}

#' @export
coef.metareg <- function(object, ...) object$b

#' @export
vcov.metareg <- function(object, ...) object$vb

#' @export
fitted.metareg <- function(object, ...) stats::setNames(object$fitted, object$study)

#' @export
residuals.metareg <- function(object, ...) stats::setNames(object$residuals, object$study)

#' Predictions from a Meta-Regression
#'
#' Predicted mean effects with confidence intervals, and prediction intervals
#' for the effect in a new study, `pred +/- crit * sqrt(se^2 + tau2)`, where
#' `crit` is the critical value used for the coefficients (normal, or t on
#' `k - p` degrees of freedom with the Knapp-Hartung adjustment).
#'
#' @param object A `metareg` object.
#' @param newmods Numeric matrix (or vector for one moderator) of moderator
#'   values, without the intercept column, in the order of the model
#'   coefficients. Defaults to the fitted studies.
#' @param transf Back-transform ratio measures to the natural scale.
#' @param ... Unused.
#' @return A data frame with `pred`, `se`, `lower`, `upper`, `pi_lower`, and
#'   `pi_upper`.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' mr <- metareg(fit, ~ year, data = data.frame(year = c(2004, 2008, 2010, 2015, 2003, 2019)))
#' predict(mr, newmods = c(2005, 2015), transf = TRUE)
#' @export
predict.metareg <- function(object, newmods = NULL, transf = FALSE, ...) {
  if (is.null(newmods)) {
    X <- object$X
  } else {
    X <- as.matrix(newmods)
    if (ncol(X) != object$p - 1L && nrow(X) == object$p - 1L) X <- t(X)
    if (ncol(X) != object$p - 1L) {
      stop(sprintf("`newmods` must have %d column(s).", object$p - 1L), call. = FALSE)
    }
    X <- cbind(1, X)
  }
  pred <- drop(X %*% object$b)
  se <- sqrt(rowSums((X %*% object$vb) * X))
  crit <- object$crit
  out <- data.frame(
    pred = pred, se = se, lower = pred - crit * se, upper = pred + crit * se,
    pi_lower = pred - crit * sqrt(se^2 + object$tau2),
    pi_upper = pred + crit * sqrt(se^2 + object$tau2)
  )
  if (transf) {
    for (nm in c("pred", "lower", "upper", "pi_lower", "pi_upper")) {
      out[[nm]] <- msurv_transform_value(out[[nm]], object$transform)
    }
  }
  out
}

#' Bubble Plot Generic
#'
#' @param x Object to plot.
#' @param ... Passed to methods.
#' @return Invisibly, the plotted data.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' mr <- metareg(fit, ~ year, data = data.frame(year = c(2004, 2008, 2010, 2015, 2003, 2019)))
#' bubble(mr)
#' @export
bubble <- function(x, ...) UseMethod("bubble")

#' Bubble Plot for a Meta-Regression
#'
#' Plots the study effects against one moderator, with point sizes
#' `cex = 0.8 + 3.2 * sqrt(w / max(w))` in the meta-regression weights `w`
#' (`metafor::regplot()` scales its points differently, so the same fit looks
#' different there), the fitted regression line, and
#' its confidence band. Other moderators are held at their mean (for dummy
#' variables, the proportion of studies in that category). Ratio measures are
#' drawn on the log scale and labelled on the natural scale.
#'
#' @param x A `metareg` object.
#' @param mod Name or index (excluding the intercept) of the moderator on the
#'   horizontal axis. Default: the first moderator.
#' @param ci Draw the confidence band.
#' @param pi Draw the prediction band.
#' @param studlab Label the points with the study names.
#' @param backtransf Label ratio measures on the natural scale.
#' @param xlab,ylab Axis labels. The default `ylab` is the natural scale for
#'   ratio measures, otherwise the analysis scale, or the `measure` of the fit
#'   when the analysis scale is the generic `"raw"` of [metasurv()].
#' @param main Title; `NULL` (default) draws none.
#' @param col.points Fill colour of the bubbles; overrides `style$bubble`.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly, a list with the plotted points and fitted line.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' mr <- metareg(fit, ~ year, data = data.frame(year = c(2004, 2008, 2010, 2015, 2003, 2019)))
#' bubble(mr, pi = TRUE, studlab = TRUE)
#' @export
bubble.metareg <- function(x, mod = 1L, ci = TRUE, pi = FALSE, studlab = FALSE,
                           backtransf = TRUE, xlab = NULL, ylab = NULL, main = NULL,
                           col.points = NULL, style = NULL, ...) {
  st <- msurv_style(style)
  if (is.null(col.points)) col.points <- st$bubble
  lwd <- st$lwd
  op <- graphics::par(family = st$family, las = 1)
  on.exit(graphics::par(op), add = TRUE)
  if (x$p < 2L) stop("The model has no moderator to plot.", call. = FALSE)
  mod_names <- colnames(x$X)[-1]
  j <- if (is.character(mod)) match(mod, mod_names) else as.integer(mod)
  if (is.na(j) || j < 1L || j > length(mod_names)) {
    stop(sprintf("`mod` must be one of: %s.", paste(mod_names, collapse = ", ")), call. = FALSE)
  }
  xv <- x$X[, j + 1L]
  grid <- seq(min(xv), max(xv), length.out = 100)
  base <- colMeans(x$X[, -1, drop = FALSE])
  newmods <- matrix(base, nrow = length(grid), ncol = length(base), byrow = TRUE)
  newmods[, j] <- grid
  pr <- predict.metareg(x, newmods = newmods)
  log_axis <- isTRUE(backtransf) && identical(x$transform, "exp")

  size <- sqrt(x$weights / max(x$weights))
  yr <- range(c(x$yi, if (ci) c(pr$lower, pr$upper), if (pi) c(pr$pi_lower, pr$pi_upper)))
  graphics::plot(xv, x$yi, type = "n", ylim = yr, yaxt = if (log_axis) "n" else "s",
    xlab = if (is.null(xlab)) mod_names[j] else xlab,
    ylab = if (!is.null(ylab)) ylab else if (log_axis) x$natural_scale else
      if (identical(x$analysis_scale, "raw")) x$measure else x$analysis_scale, main = main, ...)
  if (log_axis) {
    tk <- msurv_axis_ticks(yr, TRUE)
    graphics::axis(2, at = tk$at, labels = format(tk$labels, trim = TRUE, drop0trailing = TRUE), las = 1)
  }
  graphics::abline(h = 0, col = "gray80", lwd = lwd)
  if (pi) {
    graphics::lines(grid, pr$pi_lower, lty = 3, col = st$fit, lwd = lwd)
    graphics::lines(grid, pr$pi_upper, lty = 3, col = st$fit, lwd = lwd)
  }
  if (ci) {
    graphics::polygon(c(grid, rev(grid)), c(pr$lower, rev(pr$upper)),
      col = grDevices::adjustcolor(st$band, 0.3), border = NA)
  }
  graphics::lines(grid, pr$pred, lwd = 2 * lwd, col = st$fit)
  cex <- 0.8 + 3.2 * size
  graphics::points(xv, x$yi, pch = 21, bg = col.points, cex = cex)
  # a pch 21 circle has radius 0.375 * cex character heights, so labels start above it; xpd keeps edge labels whole
  if (studlab) graphics::text(xv, x$yi + (0.375 * cex + 0.45) * graphics::par("cxy")[2], x$study, cex = 0.7, xpd = NA)
  invisible(list(type = "bubble", mod = mod_names[j], x = xv, yi = x$yi,
    weights = x$weights, line = data.frame(mod = grid, pr)))
}

#' @export
plot.metareg <- function(x, ...) bubble(x, ...)
