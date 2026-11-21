#' Plot Style for metasurv Graphics
#'
#' Builds a style object that controls colours, line widths, text size, font
#' family, and the confidence-interval format of every metasurv plot: the
#' forest plots ([forest.metasurv()] and the leave-one-out, cumulative, and
#' subgroup forests), [funnel()], [bubble()], [baujat()], and [radial()]. The
#' default (`theme = "classic"`) gives a grey and black look with one accent colour, so the
#' style only needs to be touched when a different appearance is wanted.
#'
#' A style is used in one of three ways, from most to least specific:
#'
#' 1. a colour argument of a plot function (for example `col.square` in
#'    [forest.metasurv()]), which overrides the style for that element;
#' 2. the `style` argument of a plot function, which takes a `msurvstyle`
#'    object or a theme name;
#' 3. the option `metasurv.style`, set once per session with
#'    `options(metasurv.style = msurvstyle(...))`, which every plot uses when
#'    `style` is not given.
#'
#' Themes: `"classic"` (grey squares and black lines with one blue accent for
#' the pooled diamond, the prediction bar and the pooled line; the default), `"colour"`
#' (blue and vermilion from the Okabe-Ito palette, readable with the common
#' forms of colour-vision deficiency), and `"mono"` (black and white, for
#' journals that print without grey fills). Any element given in `...`
#' replaces the theme's value.
#'
#' @param theme Starting theme: `"classic"`, `"colour"`, or `"mono"`.
#' @param ... Elements to change. Colours: `square` (study squares in
#'   forests), `diamond` (overall pooled diamonds), `subtotal` (subgroup
#'   diamonds), `predict` (prediction-interval bar), `border` (outline of
#'   white diamonds and prediction bars; coloured ones have none), `ci` (study
#'   interval lines), `refline` (null-effect line), `poolline` (dashed line
#'   at the pooled estimate), `header` (line under the forest header),
#'   `point` (points in funnel, Baujat, and radial plots), `bubble` (bubble
#'   fill in [bubble()]), `band` (confidence band in [bubble()]), `fit`
#'   (fitted line in [bubble()] and pooled line in [radial()]), `center`
#'   (dashed line at the pooled estimate in [funnel()]), and
#'   `contour` (funnel contour shades: a vector of colours, interpolated as
#'   needed, or a function of the number of shades). Other elements: `lwd`
#'   (multiplier for all line widths), `cex` (text size in forests, 0.75 or
#'   9 pt by default),
#'   `family` (font family, for example `"serif"`; `""` is the device
#'   default), `font.pooled` (font of pooled rows: 1 plain, 2 bold), and
#'   `ci.format` (a [sprintf()] format with two `%s` for the lower and upper
#'   limits, for example `"(%s to %s)"`).
#' @param x A `msurvstyle` object.
#'
#' @return A list of class `msurvstyle`.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64), lower = c(0.55, 0.78, 0.44),
#'   upper = c(0.94, 1.06, 0.93), study = c("A", "B", "C"))
#' forest(fit, style = "colour")
#' forest(fit, style = msurvstyle(diamond = "firebrick", ci.format = "(%s to %s)"))
#'
#' # Session-wide default
#' old <- options(metasurv.style = msurvstyle("mono", family = "serif"))
#' funnel(fit)
#' options(old)
#' @export
msurvstyle <- function(theme = c("classic", "colour", "mono"), ...) {
  theme <- match.arg(theme)
  st <- switch(theme,
    classic = list(
      square = "gray25", diamond = "#2B5C8A", subtotal = "gray62", predict = "#A9C1D9",
      border = "black", ci = "gray15", refline = "gray15", poolline = "#7FA3C6", header = "gray35",
      point = "black", bubble = "gray70", band = "gray60", fit = "black",
      center = "gray30",
      contour = function(n) grDevices::gray(seq(0.55, 0.92, length.out = n))
    ),
    colour = list(
      square = "#0072B2", diamond = "#D55E00", subtotal = "#F0B48F", predict = "#F5C27A", border = "black",
      ci = "gray20", refline = "gray15", poolline = "#E8A27A", header = "gray50",
      point = "#0072B2", bubble = "#56B4E9", band = "#56B4E9", fit = "#D55E00",
      center = "#D55E00", contour = c("#6BAED6", "#EFF6FC")
    ),
    mono = list(
      square = "black", diamond = "black", subtotal = "white", predict = "white", border = "black",
      ci = "black", refline = "black", poolline = "gray55", header = "black",
      point = "black", bubble = "white", band = "gray80", fit = "black",
      center = "black",
      contour = function(n) grDevices::gray(seq(0.65, 0.95, length.out = n))
    )
  )
  st <- c(st, list(lwd = 1, cex = 0.75, family = "", font.pooled = 2, ci.format = "[%s; %s]"))
  changes <- list(...)
  if (length(changes)) {
    if (is.null(names(changes)) || any(names(changes) == "")) {
      stop("All style elements must be named.", call. = FALSE)
    }
    bad <- setdiff(names(changes), names(st))
    if (length(bad)) {
      stop(sprintf("Unknown style element(s): %s. Available: %s.",
        paste(bad, collapse = ", "), paste(names(st), collapse = ", ")), call. = FALSE)
    }
    st[names(changes)] <- changes
  }
  msurv_check_style(st)
  st$theme <- theme
  structure(st, class = "msurvstyle")
}

msurv_check_style <- function(st) {
  cols <- c("square", "diamond", "subtotal", "predict", "border", "ci", "refline", "poolline",
    "header", "point", "bubble", "band", "fit", "center")
  for (nm in cols) {
    v <- st[[nm]]
    if (length(v) != 1L || !msurv_is_colour(v)) {
      stop(sprintf("Style element `%s` must be a single valid colour.", nm), call. = FALSE)
    }
  }
  if (!is.function(st$contour) && !(length(st$contour) >= 1L && msurv_is_colour(st$contour))) {
    stop("Style element `contour` must be a vector of colours or a function of n.", call. = FALSE)
  }
  num1 <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0
  if (!num1(st$lwd)) stop("Style element `lwd` must be a positive number.", call. = FALSE)
  if (!num1(st$cex)) stop("Style element `cex` must be a positive number.", call. = FALSE)
  if (!is.character(st$family) || length(st$family) != 1L) {
    stop("Style element `family` must be a single string.", call. = FALSE)
  }
  if (!st$font.pooled %in% 1:4) stop("Style element `font.pooled` must be 1, 2, 3, or 4.", call. = FALSE)
  f <- st$ci.format
  if (!is.character(f) || length(f) != 1L ||
      lengths(regmatches(f, gregexpr("%s", f, fixed = TRUE))) != 2L ||
      grepl("%[^s]", gsub("%s", "", f, fixed = TRUE))) {
    stop("Style element `ci.format` must be a string with exactly two `%s`, for example \"[%s; %s]\".",
      call. = FALSE)
  }
  invisible(TRUE)
}

msurv_is_colour <- function(v) {
  is.character(v) && !anyNA(v) &&
    !inherits(tryCatch(grDevices::col2rgb(v), error = function(e) e), "error")
}

# Resolve the `style` argument of a plot: object, theme name, option, default.
msurv_style <- function(style = NULL) {
  if (is.null(style)) style <- getOption("metasurv.style")
  if (is.null(style)) return(msurvstyle())
  if (is.character(style) && length(style) == 1L) return(msurvstyle(style))
  if (!inherits(style, "msurvstyle")) {
    stop("`style` must be a theme name or an object created by `msurvstyle()`.", call. = FALSE)
  }
  style
}

# Contour shades for `n` levels, darkest first.
msurv_contour_cols <- function(st, n) {
  if (is.function(st$contour)) return(st$contour(n))
  if (length(st$contour) == n) return(st$contour)
  grDevices::colorRampPalette(st$contour)(n)
}

#' @rdname msurvstyle
#' @export
print.msurvstyle <- function(x, ...) {
  cat(sprintf("metasurv plot style (theme: %s)\n", x$theme))
  show <- setdiff(names(x), "theme")
  for (nm in show) {
    v <- x[[nm]]
    txt <- if (is.function(v)) "<function of n>" else paste(format(v), collapse = ", ")
    cat(sprintf("  %-11s %s\n", nm, txt))
  }
  invisible(x)
}
