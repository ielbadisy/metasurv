#' Pooled survival curve of each arm
#'
#' Pools the survival curves of the trials in each arm separately with the
#' distribution-free method of Combescure et al. (2014), checked against
#' `RISCA::survival.summary()` (version 1.0.7). In each
#' interval between `times`, the conditional survival of each trial is
#' arcsine transformed (with the 0.25 correction) and given the variance
#' \eqn{1 / \{4(n + 0.5)\}}. All intervals are pooled jointly, by default with
#' the multivariate DerSimonian-Laird random-effects model (Jackson et al.,
#' 2010). The pooled curve is
#' the product of the pooled conditional survival probabilities, so it never
#' increases.
#'
#' Conditional survival comes from the Kaplan-Meier curve of the trial arm;
#' \eqn{n} is the number at risk at the start of the interval minus half of
#' those censored within it (Parmar et al., 1998). Unlike the original method,
#' which also uses trials with shorter follow-up, all times must be at most
#' [commontau()], so that every trial contributes to both arms at every time.
#'
#' The curves describe absolute survival and are not a treatment-effect
#' analysis. The method is for single-arm data: its authors suggest the curve of
#' each arm as a complement to the treatment effect, but warn of bias when
#' curves from the same study are modelled together. Here each arm is pooled on
#' its own, so the trial weights can differ between arms and the gap between the
#' curves is not a randomised comparison; neither the gap nor a test of it is
#' given. Use [metacurve()] or an HR or RMST analysis for the effect.
#'
#' Choose a few well-spaced, clinically relevant times, with enough participants
#' at risk in every interval. Do not use the method for rare events in small
#' trials, where it underestimates survival (Combescure et al., 2014). The
#' result depends on the chosen times: the 0.25 correction acts in every
#' interval, so many short intervals bias the curve downwards in small trials. The limits are
#' normal, pointwise and computed on the log scale (Appendix A of Combescure et
#' al., cut at 1), and ignore the uncertainty of the between-trial covariance.
#' In a simulation of one arm (survival near 0.3 at the last time, 3 to 20
#' trials of 50 or 150 participants per arm), the bias was at most 0.007 with 4
#' or 8 intervals, but -0.014 to -0.032 with 24 intervals and 50 participants.
#' With between-trial heterogeneity, 95% intervals covered 84% to 96% with 3 or
#' 5 trials and 91% to 94% with 10 or 20; without it, 91% to 99%. Coverage is
#' for the mean of the model (on the arcsine scale), which is not the mean
#' survival across trials. Curves from [reconstructkm()] data are approximate,
#' and the intervals ignore the reconstruction error.
#'
#' @param data Individual participant data, reported or reconstructed with
#'   [reconstructkm()], one row per participant. At least two trials, each
#'   with both arms, and the same outcome, time origin and time unit.
#' @param experimental Value of `arm` that identifies the experimental arm.
#'   The other arm of the trial is the comparator. A trial with more than two
#'   arms stops: keep the two arms to compare. The comparator can differ
#'   between trials, so check that pooling them in one curve makes sense.
#' @param times Increasing positive times that end the intervals, at most
#'   [commontau()].
#' @param model `"random"` or `"fixed"` (no between-trial variation).
#' @param time,status,arm,study Column names in `data`.
#' @param level Confidence level.
#' @param time_unit Time unit, used for the axis label.
#' @return A data frame of class `survcurve`, one row per arm and time
#'   (including 0): `arm`, `time`, `surv`, `lower`, `upper` and `nrisk` (total
#'   at risk). Attributes: `trials` (the Kaplan-Meier estimates of the trials at
#'   the same times), `k`, `model`, `level` and `time_unit`.
#' @references Combescure C, Foucher Y, Jackson D. Meta-analysis of single-arm
#'   survival studies: a distribution-free approach for estimating summary
#'   survival curves with random effects. Stat Med. 2014;33:2521-2537.
#'
#'   Jackson D, White IR, Thompson SG. Extending DerSimonian and Laird's
#'   methodology to perform multivariate random effects meta-analyses. Stat Med.
#'   2010;29:1282-1297.
#'
#'   Parmar MKB, Torri V, Stewart L. Extracting summary statistics to perform
#'   meta-analyses of the published literature for survival endpoints. Stat
#'   Med. 1998;17:2815-2834.
#' @seealso [metacurve()] for the pooled contrast, [plot.survcurve()]
#' @examples
#' set.seed(1)
#' d <- data.frame(study = rep(c("A", "B", "C"), each = 200), arm = rep(0:1, 300),
#'                 time = rexp(600, rep(c(.10, .07), 300)), status = 1)
#' sc <- survcurve(d, experimental = 1, times = c(3, 6, 9, 12), time_unit = "months")
#' sc
#' plot(sc, labels = c("Control", "Treatment"))
#' @export
survcurve <- function(data, experimental, times, model = c("random", "fixed"), time = "time",
                      status = "status", arm = "arm", study = "study", level = 0.95, time_unit = NULL) {
  model <- match.arg(model)
  tt <- data[[time]]; ev <- msurv_status(tt, data[[status]]); id <- as.character(data[[study]])
  trt <- msurv_trt(data[[arm]], data[[study]], experimental)
  n <- table(id, factor(trt, c(FALSE, TRUE)))
  if (nrow(n) < 2) stop("At least two trials are required.", call. = FALSE)
  if (any(n == 0)) {
    stop("Both arms are required in every trial; check: ",
      paste(rownames(n)[rowSums(n == 0) > 0], collapse = ", "), call. = FALSE)
  }
  tau <- commontau(data, time, arm, study)
  if (any(diff(c(0, times)) <= 0) || max(times) > tau) {
    stop("`times` must be positive, increasing and at most commontau() = ", format(tau), ".", call. = FALSE)
  }
  one <- function(a) {
    k <- lapply(rownames(n), function(s) {
      i <- trt == a & id == s
      msurv_intervals(tt[i], ev[i], times)
    })
    get <- function(v) do.call(rbind, lapply(k, `[[`, v))
    lab <- if (a) "experimental" else "comparator"
    p <- msurv_dlcurve(get("y"), get("v"), model, level)
    list(curve = data.frame(arm = lab, time = c(0, times), rbind(1, p),
        nrisk = vapply(c(0, times), function(t) sum(tt[trt == a] >= t), 0)),
      trials = data.frame(study = rep(rownames(n), each = length(times) + 1), arm = lab,
        time = c(0, times), surv = c(t(cbind(1, get("S"))))))
  }
  r <- lapply(c(FALSE, TRUE), one)
  structure(do.call(rbind, lapply(r, `[[`, "curve")), class = c("survcurve", "data.frame"),
    trials = do.call(rbind, lapply(r, `[[`, "trials")), k = nrow(n), model = model, level = level,
    time_unit = time_unit)
}

# arcsine conditional survival (y) and its variance (v) in the intervals ending at `times`, one trial arm;
# someone censored exactly at the end of an interval was at risk throughout it
msurv_intervals <- function(time, status, times) {
  km <- msurv_km_table(time, status); a <- c(0, times[-length(times)])
  S <- c(1, km$surv)[findInterval(times, km$time) + 1]
  n <- vapply(seq_along(times), function(j) {
    sum(time > a[j]) - sum(status == 0 & time > a[j] & time < times[j]) / 2
  }, 0)
  q <- S / c(1, S[-length(S)])
  list(S = S, y = asin(sqrt((n * q + 0.25) / (n + 0.5))), v = 1 / (4 * (n + 0.5)))
}

# y, v: trials x intervals; same estimator and "Greenwood" limits as RISCA::survival.summary()
msurv_dlcurve <- function(y, v, model = "random", level = 0.95) {
  K <- nrow(y); m <- ncol(y); D <- matrix(0, m, m)
  if (model == "random") {
    for (i in seq_len(m)) for (j in seq_len(m)) {
      w <- 1 / sqrt(v[, i] * v[, j])
      Q <- sum(w * (y[, i] - sum(w * y[, i]) / sum(w)) * (y[, j] - sum(w * y[, j]) / sum(w)))
      # Jackson et al. (2010) Eqs 7-11: within-trial correlation 0 between intervals, so a = 0 unless i == j
      D[i, j] <- (Q - (i == j) * (K - 1)) / (sum(w) - sum(w^2) / sum(w))
    }
    e <- eigen(D, symmetric = TRUE) # negative eigenvalues set to 0 (Eq 13)
    D <- e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
  }
  W <- lapply(seq_len(K), function(k) solve(diag(v[k, ], m) + D))
  V <- solve(Reduce(`+`, W))
  b <- drop(V %*% Reduce(`+`, lapply(seq_len(K), function(k) W[[k]] %*% y[k, ])))
  S <- cumprod(sin(b)^2); L <- lower.tri(V, TRUE) * 1
  h <- stats::qnorm(1 - (1 - level) / 2) * sqrt(diag(L %*% (V * tcrossprod(2 / tan(b))) %*% t(L)))
  data.frame(surv = S, lower = S * exp(-h), upper = pmin(1, S * exp(h)))
}

#' @export
print.survcurve <- function(x, digits = 3, ...) {
  cat(sprintf("Pooled survival by arm, %d trials (%s effects, pointwise %s%% intervals)\n",
    attr(x, "k"), attr(x, "model"), format(100 * attr(x, "level"))))
  print(format(as.data.frame(x), digits = digits), row.names = FALSE, ...)
  cat("Each arm is pooled separately: the gap between the curves is not a treatment effect.\n")
  if (attr(x, "k") < 10) cat("With fewer than 10 trials, the intervals can be too narrow (see ?survcurve).\n")
  invisible(x)
}

#' Plot the pooled survival curve of each arm
#'
#' Draws the pooled survival of each arm at the chosen times, joined by
#' straight lines only as a guide, with its pointwise confidence band, the
#' estimates of the trials as thin lines behind them, and the total
#' numbers at risk below the axis.
#'
#' @param x A `survcurve` object.
#' @param labels Labels of the comparator and experimental arms.
#' @param trials Draw the estimates of the trials?
#' @param risktable Draw the numbers at risk?
#' @param col Colours of the comparator and experimental arms; by default grey
#'   and the `diamond` colour of the style.
#' @param ylim Range of the survival axis. Say so in the caption if it does not
#'   start at 0: differences then look larger.
#' @param xlab,ylab Axis labels.
#' @param style A [msurvstyle()] object or a theme name; defaults to
#'   `getOption("metasurv.style")`, then to `msurvstyle()`.
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' d <- data.frame(study = rep(c("A", "B", "C"), each = 200), arm = rep(0:1, 300),
#'                 time = rexp(600, rep(c(.10, .07), 300)), status = 1)
#' sc <- survcurve(d, experimental = 1, times = c(3, 6, 9, 12), time_unit = "months")
#' plot(sc, trials = FALSE)
#' @export
plot.survcurve <- function(x, labels = c("Comparator", "Experimental"), trials = TRUE, risktable = TRUE,
                           col = NULL, ylim = c(0, 1), xlab = NULL, ylab = "Survival probability",
                           style = NULL, ...) {
  st <- msurv_style(style); u <- attr(x, "time_unit"); tr <- attr(x, "trials"); d <- as.data.frame(x)
  if (is.null(xlab)) xlab <- if (is.null(u)) "Time" else sprintf("Time (%s)", u)
  if (is.null(col)) col <- c("grey35", st$diamond)
  arms <- c("comparator", "experimental"); lty <- c(2, 1); pch <- c(15, 16); tint <- grDevices::adjustcolor
  at <- unique(d$time); mar <- graphics::par("mar")
  if (risktable) mar[1:2] <- pmax(mar[1:2], c(7.5, 7))
  op <- graphics::par(family = st$family, mar = mar); on.exit(graphics::par(op))
  graphics::plot(range(at), ylim, type = "n", ylim = ylim, xlab = "", ylab = ylab, las = 1, xaxt = "n",
    bty = "l", ...)
  graphics::abline(h = graphics::axTicks(2), col = "grey92")
  graphics::axis(1, at); graphics::title(xlab = xlab, line = 2.4)
  p <- split(d, d$arm)[arms]
  for (i in 1:2) with(p[[i]], graphics::polygon(c(time, rev(time)), c(lower, rev(upper)),
    col = tint(col[i], 0.15), border = tint(col[i], 0.5)))
  if (trials) for (i in 1:2) for (s in split(tr, tr$study)) {
    with(s[s$arm == arms[i], ], graphics::lines(time, surv, col = tint(col[i], 0.35), lwd = 0.7 * st$lwd))
  }
  for (i in 1:2) with(p[[i]], graphics::lines(time, surv, type = "o", pch = pch[i], lty = lty[i],
    col = col[i], lwd = 2.5 * st$lwd))
  if (risktable) {
    left <- graphics::par("usr")[1] - graphics::strwidth("MM")
    side <- function(s, line, ...) graphics::mtext(s, 1, line, at = left, adj = 1, cex = st$cex, ...)
    side("At risk", 4.2, font = 2)
    for (i in 1:2) {
      side(labels[i], 4.2 + i, col = col[i])
      graphics::mtext(p[[i]]$nrisk, 1, 4.2 + i, at = p[[i]]$time, cex = st$cex)
    }
  }
  graphics::legend("bottomleft", labels, col = col, lty = lty, pch = pch, lwd = 2.5 * st$lwd, bty = "n",
    seg.len = 3, inset = 0.02)
  invisible(x)
}
