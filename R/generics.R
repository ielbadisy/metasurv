# S3 generics shared with metafor (and meta). metasurv defines its own
# generics so that it works without metafor, gives each a default method that
# forwards foreign objects (for example `rma` fits) to the loaded metafor or
# meta generic, and registers its methods on those packages' generics so that
# the load order does not matter.

#' Forest Plot Generic
#'
#' Dispatches to class-specific forest plot methods. Objects without a
#' metasurv method (for example `rma` fits) are forwarded to
#' `metafor::forest()` or `meta::forest()` when that package is loaded.
#'
#' @param x Object to plot.
#' @param ... Passed to methods.
#'
#' @return Invisibly returns a list describing the plotted data.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' forest(fit)
#' @export
forest <- function(x, ...) {
  UseMethod("forest")
}

#' @rdname forest
#' @export
forest.default <- function(x, ...) msurv_forward("forest", x, ...)

#' Funnel Plot Generic
#'
#' Dispatches to class-specific funnel plot methods. Objects without a
#' metasurv method are forwarded to `metafor::funnel()` or `meta::funnel()`
#' when that package is loaded.
#'
#' @param x Object to plot.
#' @param ... Passed to methods.
#'
#' @return Invisibly returns a list describing the plotted data.
#' @examples
#' fit <- metahr(hr = c(0.72, 0.91, 0.64, 1.05, 0.83, 0.77),
#'   lower = c(0.55, 0.78, 0.44, 0.85, 0.68, 0.60),
#'   upper = c(0.94, 1.06, 0.93, 1.30, 1.01, 0.99),
#'   study = paste("Trial", 1:6), outcome = "overall survival")
#' funnel(fit)
#' @export
funnel <- function(x, ...) {
  UseMethod("funnel")
}

#' @rdname funnel
#' @export
funnel.default <- function(x, ...) msurv_forward("funnel", x, ...)

#' @rdname trimfill
#' @export
trimfill <- function(x, ...) {
  UseMethod("trimfill")
}

#' @rdname trimfill
#' @export
trimfill.default <- function(x, ...) msurv_forward("trimfill", x, ...)

#' @rdname baujat
#' @export
baujat <- function(x, ...) {
  UseMethod("baujat")
}

#' @rdname baujat
#' @export
baujat.default <- function(x, ...) msurv_forward("baujat", x, ...)

#' @rdname radial
#' @export
radial <- function(x, ...) {
  UseMethod("radial")
}

#' @rdname radial
#' @export
radial.default <- function(x, ...) msurv_forward("radial", x, ...)

msurv_forward <- function(generic, x, ...) {
  pkgs <- if (inherits(x, "meta")) c("meta", "metafor") else c("metafor", "meta")
  for (pkg in pkgs) {
    if (isNamespaceLoaded(pkg)) {
      ns <- asNamespace(pkg)
      if (exists(generic, envir = ns, inherits = FALSE)) {
        return(get(generic, envir = ns)(x, ...))
      }
    }
  }
  stop(sprintf("No `%s()` method for an object of class `%s`.", generic,
    paste(class(x), collapse = "/")), call. = FALSE)
}

msurv_foreign_methods <- list(
  forest = c("metasurv", "cumulative.metasurv", "leaveoneout.metasurv",
    "subgroup.metasurv"),
  funnel = c("metasurv", "trimfill.metasurv"),
  trimfill = "metasurv",
  baujat = "metasurv",
  radial = "metasurv"
)

# Register metasurv methods on the generics of metafor and meta, now if they
# are loaded and otherwise when they load, so that `forest(fit)` works for a
# metasurv fit when metafor masks metasurv.
msurv_register_foreign <- function() {
  ours <- environment(msurv_register_foreign)
  for (pkg in c("metafor", "meta")) {
    register <- local({
      pkg <- pkg
      function(...) {
        ns <- asNamespace(pkg)
        for (g in names(msurv_foreign_methods)) {
          if (!exists(g, envir = ns, inherits = FALSE)) next
          for (cl in msurv_foreign_methods[[g]]) {
            registerS3method(g, cl, get(paste0(g, ".", cl), envir = ours), envir = ns)
          }
        }
      }
    })
    if (isNamespaceLoaded(pkg)) register()
    setHook(packageEvent(pkg, "onLoad"), register)
  }
}

.onLoad <- function(libname, pkgname) {
  msurv_register_foreign()
  invisible()
}
