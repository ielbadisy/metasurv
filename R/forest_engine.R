# Shared forest-plot engine. Every forest method builds a layout (rows, text columns, notes)
# and calls msurv_forestdraw(), so all forests share typography, spacing and axis rules.
#
# rows: data.frame with kind ("study", "pooled", "predict", "header", "gap"), est, lo, hi
#   (analysis scale), size (relative square side, sqrt of weight / max weight), font, indent,
#   fill (diamond fill, NA for the style default), h (row height in row units).
# cols: list of columns, each list(side, lab, type = "text" | "ci", txt | est/lo/hi, align).
# notes: list of note lines, each a list of pieces list(txt, expr) joined by `sep`.

MSURV_SMALL <- 0.85      # note, favours and tick text relative to the body text
MSURV_ROWMIN <- 1.45     # smallest row height in text line heights before text is shrunk
MSURV_ROWMAX <- 2.9      # largest row height in text line heights; extra space becomes margin

msurv_piece <- function(txt, expr = txt) list(txt = txt, expr = expr)

msurv_note <- function(pieces, sep = ", ", prefix = NULL) {
  if (!is.null(prefix)) {
    pieces[[1]] <- msurv_piece(paste0(prefix, pieces[[1]]$txt),
      bquote(.(prefix) * .(pieces[[1]]$expr)))
  }
  list(pieces = pieces, sep = sep)
}

# Join pieces into one plotmath expression and one plain string.
msurv_join <- function(pieces, sep) {
  e <- Reduce(function(a, b) bquote(.(a) * .(sep) * .(b)), lapply(pieces, `[[`, "expr"))
  list(expr = as.expression(e), txt = paste(vapply(pieces, `[[`, "", "txt"), collapse = sep))
}

# Greedy wrap of a note into lines no wider than `w` (plot x units).
msurv_wrapnote <- function(note, cex, w) {
  ps <- note$pieces
  lines <- list(); cur <- list()
  for (p in ps) {
    cand <- c(cur, list(p))
    if (!length(cur) || graphics::strwidth(msurv_join(cand, note$sep)$expr, cex = cex) <= w) cur <- cand
    else { lines <- c(lines, list(cur)); cur <- list(p) }
  }
  lapply(c(lines, list(cur)), msurv_join, sep = note$sep)
}

msurv_cifmt <- function(fmt) {
  p <- strsplit(fmt, "%s", fixed = TRUE)[[1]]
  c(pre = p[1], mid = p[2], post = if (length(p) > 2) p[3] else "")
}

# Width of each column at `cex`; a CI column is measured part by part so that the parts align.
msurv_colwidth <- function(cl, cex, ci) {
  sw <- function(s) if (length(s)) max(graphics::strwidth(s, cex = cex), 0) else 0
  lab <- graphics::strwidth(msurv_lab(cl$lab), cex = cex, font = 2)
  if (cl$type == "text") return(c(total = max(sw(cl$txt), lab)))
  ok <- nzchar(cl$lo)
  e <- sw(cl$est); l <- sw(paste0(ci["pre"], cl$lo[ok])); m <- sw(ci["mid"]); h <- sw(cl$hi[ok])
  p <- sw(ci["post"]); sp <- if (e > 0) graphics::strwidth(" ", cex = cex) else 0
  c(total = max(e + sp + l + m + h + p, lab), e = e, sp = sp, l = l, m = m, h = h, p = p)
}

# Plotmath for the usual superscript labels, plain text otherwise.
msurv_lab <- function(s) {
  if (is.expression(s)) return(s)
  switch(s, I2 = expression(I^2), tau2 = expression(tau^2), s)
}

# Ticks and limits of the forest axis (analysis scale). `rng` is the data range to cover,
# `width` the panel width in inches; labels stay at least `space` inches apart.
msurv_forestaxis <- function(rng, log_axis, xlim = NULL, at = NULL, width, cex) {
  fmtl <- function(v) format(v, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)
  fits <- function(v) {
    if (length(v) < 2L) return(TRUE)
    pos <- (if (log_axis) log(v) else v)
    pos <- (pos - min(pos)) / diff(range(pos)) * width
    wl <- graphics::strwidth(fmtl(v), "inches", cex = cex * MSURV_SMALL)
    all(diff(pos) >= (utils::head(wl, -1) + utils::tail(wl, -1)) / 2 + 0.08)
  }
  if (!is.null(at)) {
    lim <- if (is.null(xlim)) range(at) else xlim
    tr <- if (log_axis) log else identity
    return(list(at = tr(at), labels = fmtl(at), lim = tr(lim)))
  }
  if (!is.null(xlim)) rng <- if (log_axis) log(xlim) else xlim
  if (!log_axis) {
    for (n in 6:2) {
      v <- pretty(rng, n = n)
      if (!is.null(xlim)) v <- v[v >= rng[1] - 1e-9 & v <= rng[2] + 1e-9]
      else v <- v[max(1, findInterval(rng[1] + 1e-9, v)):min(length(v), findInterval(rng[2] - 1e-9, v) + 1)]
      if (fits(v)) break
    }
    return(list(at = v, labels = fmtl(v), lim = if (is.null(xlim)) range(v) else rng))
  }
  sets <- list(2^(-8:8), c(1, 2, 5) %o% 10^(-3:3), 10^(-3:3), c(0.5, 0.6, 0.8, 1, 1.25, 1.5, 2),
    c(0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6), c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.5, 1.7, 2))
  bonus <- c(0.2, 0.1, 0.05, 0, 0, 0)
  best <- NULL; score <- -Inf
  for (j in seq_along(sets)) {
    s <- sort(as.vector(sets[[j]])); ls <- log(s)
    if (is.null(xlim)) {
      lo <- ls[ls <= rng[1] + 1e-9]; hi <- ls[ls >= rng[2] - 1e-9]
      if (!length(lo) || !length(hi)) next
      v <- s[ls >= max(lo) - 1e-9 & ls <= min(hi) + 1e-9]
      lim <- range(log(v))
    } else {
      v <- s[ls >= rng[1] - 1e-9 & ls <= rng[2] + 1e-9]; lim <- rng
    }
    if (length(v) < 2L || length(v) > 9L || !fits(v)) next
    sc <- diff(rng) / diff(lim) + bonus[j] + 0.05 * (length(v) >= 3) - 0.04 * max(0, length(v) - 5)
    if (sc > score) { score <- sc; best <- list(at = log(v), labels = fmtl(v), lim = lim) }
  }
  if (is.null(best)) {
    v <- unique(signif(exp(pretty(rng, n = 3)), 2))
    best <- list(at = log(v), labels = fmtl(v), lim = if (is.null(xlim)) range(log(v), rng) else rng)
  }
  best
}

# Data range for the axis: point estimates, pooled intervals and the null always; study
# intervals only up to 0.3 times that span (at least a factor 2 on a log axis) on each side;
# the axis then extends to round ticks and longer intervals get arrows.
msurv_axisrange <- function(rows, log_axis) {
  st <- rows$kind == "study"; pl <- rows$kind %in% c("pooled", "predict")
  core <- range(c(0, rows$est[st | pl], rows$lo[pl], rows$hi[pl]), finite = TRUE)
  s <- max(diff(core), if (log_axis) log(2) else 0.1 * max(abs(core), 1e-8))
  full <- range(c(core, rows$lo[st], rows$hi[st]), finite = TRUE)
  e <- max(0.3 * s, if (log_axis) log(2) else 0)
  c(max(full[1], core[1] - e), min(full[2], core[2] + e))
}

msurv_forestdraw <- function(rows, cols, notes = list(), log_axis, xlab, refline = NULL,
                             label.left = NULL, label.right = NULL, smlab = NULL,
                             xlim = NULL, at = NULL, col.square = NULL, col.diamond = NULL,
                             col.predict = NULL, cex = NULL, minwidth = 0.3, style = NULL) {
  st <- msurv_style(style)
  if (is.null(col.square)) col.square <- st$square
  if (is.null(col.diamond)) col.diamond <- st$diamond
  if (is.null(col.predict)) col.predict <- st$predict
  cex0 <- if (is.null(cex)) st$cex else cex
  lwd <- st$lwd
  ci <- msurv_cifmt(st$ci.format)
  op <- graphics::par(mai = rep(0.06, 4), xpd = NA, family = st$family)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
  pin <- graphics::par("pin")
  lin <- function(cex) graphics::strheight("Mg", "inches", cex = cex)
  lh <- function(cex) graphics::par("csi") * cex
  side <- vapply(cols, `[[`, "", "side")
  rng <- msurv_axisrange(rows, log_axis)
  if (!is.null(xlim)) xlim <- if (log_axis) xlim else xlim

  # Horizontal layout at text size `cex`: column positions, panel, axis, note placement.
  hz <- function(cex) {
    gap <- 1.6 * graphics::strwidth("M", cex = cex)
    w <- lapply(cols, msurv_colwidth, cex = cex, ci = ci)
    tot <- sum(vapply(w, `[[`, 0, "total")) + gap * length(cols)
    list(cex = cex, gap = gap, w = w, tot = tot)
  }
  h <- hz(cex0)
  h <- hz(cex0 * min(1, max(0.6, (1 - minwidth) / h$tot)))
  place <- function(h) {
    cex <- h$cex; gap <- h$gap; w <- h$w
    xl <- numeric(length(cols)); xr <- numeric(length(cols))
    x <- 0
    for (j in which(side == "left")) { xl[j] <- x; xr[j] <- x + w[[j]][["total"]]; x <- xr[j] + gap }
    f0 <- x
    x <- 1
    for (j in rev(which(side == "right"))) { xr[j] <- x; xl[j] <- x - w[[j]][["total"]]; x <- xl[j] - gap }
    f1 <- x
    ax <- msurv_forestaxis(rng, log_axis, xlim, at, (f1 - f0) * pin[1], cex)
    map <- function(v) f0 + (v - ax$lim[1]) / diff(ax$lim) * (f1 - f0)
    xn <- map(0)
    sm <- cex * MSURV_SMALL
    sw <- function(s, c = sm) graphics::strwidth(s, cex = c)
    left_edge <- min(map(ax$at) - sw(ax$labels) / 2,
      if (!is.null(xlab)) (f0 + f1) / 2 - sw(xlab, cex) / 2,
      if (!is.null(label.left)) xn - gap / 2 - sw(label.left), f1)
    # Notes go under the pooled rows, left of the axis, when they fit there; else below the axis.
    room <- min(f0, left_edge) - gap
    inleft <- length(notes) > 0 && room > 0 && all(vapply(notes, function(n)
      all(vapply(n$pieces, function(p) sw(as.expression(p$expr)) <= room, TRUE)), TRUE))
    nl <- unlist(lapply(notes, msurv_wrapnote, cex = sm, w = if (inleft) room else 1),
      recursive = FALSE)
    if (inleft && length(nl) > 4) {
      inleft <- FALSE
      nl <- unlist(lapply(notes, msurv_wrapnote, cex = sm, w = 1), recursive = FALSE)
    }
    c(h, list(xl = xl, xr = xr, f0 = f0, f1 = f1, ax = ax, map = map, nl = nl, inleft = inleft))
  }
  P <- place(h)
  # Vertical layout in row units: header at 0, rows below, then the axis block and notes, whose
  # spacing is in text lines (`u` row units per line) so it does not stretch with the rows.
  vt <- function(P, u) {
    hh <- rows$h
    y <- -cumsum(c(1, utils::head(hh, -1) / 2 + utils::tail(hh, -1) / 2)) - (hh[1] - 1) / 2
    ylast <- min(y) - utils::tail(hh, 1) / 2 + 0.5
    yax <- ylast - 0.75
    ty <- c(ticks = yax - 0.95 * u, xlab = yax - 2 * u)
    ty <- c(ty, sides = ty[["xlab"]] - if (is.null(label.left) && is.null(label.right)) 0 else 1.1 * u)
    ny <- if (P$inleft) ylast - 0.5 - 0.7 * u - 1.05 * u * (seq_along(P$nl) - 1)
      else ty[["sides"]] - 1.5 * u - 1.05 * u * (seq_along(P$nl) - 1)
    ty <- c(ty, footer = if (P$inleft || !length(P$nl)) ty[["sides"]] - 1.5 * u else ny[1])
    list(y = y, yax = yax, ty = ty, ny = ny, top = 0.6 * u + 0.1, bottom = min(c(ty, ny)) - 0.6 * u)
  }
  # Row height (inches) that fits everything: span = A + B * u with u = line / row.
  fitrow <- function(P) {
    v0 <- vt(P, 0); v1 <- vt(P, 1)
    A <- v0$top - v0$bottom; B <- (v1$top - v1$bottom) - A
    (pin[2] - B * lh(P$cex)) / A
  }
  rowin <- fitrow(P)
  if (rowin < MSURV_ROWMIN * lin(P$cex)) {
    # Shrink text until rows are at least MSURV_ROWMIN lines high.
    for (i in 1:20) {
      P <- place(hz(P$cex * 0.95)); rowin <- fitrow(P)
      if (rowin >= MSURV_ROWMIN * lin(P$cex) || P$cex < 0.3) break
    }
  }
  rowin <- min(rowin, MSURV_ROWMAX * lin(P$cex))
  V <- vt(P, lh(P$cex) / rowin)
  span <- V$top - V$bottom
  pad <- max(0, pin[2] / rowin - span)
  graphics::plot.window(xlim = c(0, 1), ylim = c(V$bottom - pad / 2, V$top + pad / 2), xaxs = "i", yaxs = "i")

  cex <- P$cex; sm <- cex * MSURV_SMALL; gap <- P$gap; map <- P$map; ax <- P$ax
  y <- V$y; f0 <- P$f0; f1 <- P$f1
  clip <- function(v) pmin(pmax(v, ax$lim[1]), ax$lim[2])
  font <- rows$font
  txtcol <- "black"

  # Header row and rule.
  for (j in seq_along(cols)) {
    cl <- cols[[j]]
    right <- cl$type == "ci" || cl$align == "right"
    graphics::text(if (right) P$xr[j] else P$xl[j], 0, msurv_lab(cl$lab), adj = c(as.numeric(right), 0.5),
      font = 2, cex = cex)
  }
  if (!is.null(smlab)) graphics::text((f0 + f1) / 2, 0, smlab, font = 2, cex = cex)
  graphics::segments(0, -0.55, 1, -0.55, col = st$header, lwd = 0.8 * lwd)

  # Text columns.
  ind <- rows$indent * 1.2 * graphics::strwidth("M", cex = cex)
  for (j in seq_along(cols)) {
    cl <- cols[[j]]; w <- P$w[[j]]
    if (cl$type == "text") {
      right <- cl$align == "right"
      graphics::text(if (right) P$xr[j] else P$xl[j] + if (j == 1) ind else 0, y, cl$txt,
        adj = c(as.numeric(right), 0.5), cex = cex, font = font, col = txtcol)
    } else {
      # Right-aligned estimate, lower and upper limits, so digits line up across rows.
      xp <- P$xr[j] - w[["p"]]; xl <- xp - w[["h"]] - w[["m"]]; xe <- xl - w[["l"]] - w[["sp"]]
      ok <- nzchar(cl$lo)
      graphics::text(xe, y, cl$est, adj = c(1, 0.5), cex = cex, font = font)
      graphics::text(xl, y[ok], paste0(ci["pre"], cl$lo[ok]), adj = c(1, 0.5), cex = cex, font = font[ok])
      graphics::text(xl, y[ok], ci["mid"], adj = c(0, 0.5), cex = cex, font = font[ok])
      graphics::text(xp, y[ok], cl$hi[ok], adj = c(1, 0.5), cex = cex, font = font[ok])
      if (nzchar(ci["post"])) graphics::text(xp, y[ok], ci["post"], adj = c(0, 0.5), cex = cex, font = font[ok])
    }
  }

  # Reference lines: null (solid, to the axis) and pooled estimate (dashed, over the rows).
  marks <- rows$kind %in% c("study", "pooled", "predict")
  if (0 >= ax$lim[1] && 0 <= ax$lim[2]) {
    graphics::segments(map(0), -0.55, map(0), V$yax, col = st$refline, lwd = 0.8 * lwd)
  }
  if (!is.null(refline) && refline >= ax$lim[1] && refline <= ax$lim[2]) {
    yb <- min(y[rows$kind == "pooled"], y[marks]) - 0.4
    graphics::segments(map(refline), -0.55, map(refline), yb, lty = 2, col = st$poolline, lwd = 0.8 * lwd)
  }

  # Study intervals (arrows when clipped) and squares with area proportional to the weight.
  xu <- graphics::xinch(1); yu <- graphics::yinch(1)
  smax <- min(0.62 * rowin, 0.2)
  arr <- function(x0, x1, yy) graphics::arrows(x0, yy, x1, yy, length = 0.045, angle = 25,
    col = st$ci, lwd = 0.8 * lwd)
  for (i in which(rows$kind == "study" & is.finite(rows$est))) {
    lo <- rows$lo[i]; hi <- rows$hi[i]
    a <- map(clip(lo)); b <- map(clip(hi))
    graphics::segments(a, y[i], b, y[i], col = st$ci, lwd = 0.8 * lwd)
    if (lo < ax$lim[1]) arr(a + 0.012, a, y[i])
    if (hi > ax$lim[2]) arr(b - 0.012, b, y[i])
    if (rows$est[i] >= ax$lim[1] && rows$est[i] <= ax$lim[2]) {
      s <- max(0.05, smax * rows$size[i]) / 2
      graphics::rect(map(rows$est[i]) - s * xu, y[i] - s * yu, map(rows$est[i]) + s * xu, y[i] + s * yu,
        col = col.square, border = NA)
    }
  }
  # Diamonds and the prediction bar.
  border <- function(f) if (all(grDevices::col2rgb(f) >= 235)) st$border else f
  for (i in which(rows$kind == "pooled" & is.finite(rows$est))) {
    v <- clip(c(rows$lo[i], rows$est[i], rows$hi[i]))
    f <- if (is.na(rows$fill[i])) col.diamond else rows$fill[i]
    dh <- min(0.33, 0.085 / rowin)
    graphics::polygon(map(v[c(1, 2, 3, 2)]), y[i] + c(0, dh, 0, -dh), col = f, border = border(f),
      lwd = 0.8 * lwd)
  }
  for (i in which(rows$kind == "predict")) {
    a <- map(clip(rows$lo[i])); b <- map(clip(rows$hi[i]))
    bh <- min(0.1, 0.035 / rowin)
    graphics::rect(a, y[i] - bh, b, y[i] + bh, col = col.predict, border = border(col.predict),
      lwd = 0.6 * lwd)
  }

  # Axis.
  a0 <- map(ax$lim[1]); a1 <- map(ax$lim[2])
  graphics::segments(a0, V$yax, a1, V$yax, lwd = 0.8 * lwd)
  graphics::segments(map(ax$at), V$yax, map(ax$at), V$yax - 0.45 * lin(cex) / rowin, lwd = 0.8 * lwd)
  graphics::text(map(ax$at), V$ty[["ticks"]], ax$labels, cex = sm)
  if (!is.null(xlab)) graphics::text((f0 + f1) / 2, V$ty[["xlab"]], xlab, cex = cex)
  xn <- map(clip(0))
  if (!is.null(label.left)) graphics::text(xn - gap / 2, V$ty[["sides"]], label.left, adj = c(1, 0.5), cex = sm,
    col = "gray25")
  if (!is.null(label.right)) graphics::text(xn + gap / 2, V$ty[["sides"]], label.right, adj = c(0, 0.5), cex = sm,
    col = "gray25")
  for (j in seq_along(P$nl)) {
    graphics::text(0, V$ny[j], P$nl[[j]]$expr, adj = c(0, 0.5), cex = sm, col = "gray20")
  }
  list(cex = cex, xlim = if (log_axis) exp(ax$lim) else ax$lim, at = ax$at, ticks = ax$labels,
    footer = vapply(P$nl, `[[`, "", "txt"), notes.left = P$inleft, texty = V$ty,
    layout = cbind(rows, y = y), panel = c(f0, f1))
}
