#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats rpois rnorm rexp rgamma dnorm pnorm qnorm
#' @importFrom stats sd var quantile median acf cov cor runif
#' @importFrom rlang .data
#' @importFrom ggplot2 ggplot aes geom_line geom_step geom_point
#' @importFrom ggplot2 geom_histogram geom_density geom_ribbon geom_hline
#' @importFrom ggplot2 geom_segment after_stat
#' @importFrom ggplot2 labs theme_minimal theme facet_wrap
#' @importFrom ggplot2 scale_color_viridis_d scale_fill_viridis_d
#' @importFrom ggplot2 element_text element_blank
#' @importFrom parallel detectCores
#' @importFrom future plan multisession sequential
#' @importFrom future.apply future_lapply
## usethis namespace: end
NULL

# Suppress R CMD check NOTEs for ggplot2 computed aesthetics
utils::globalVariables("density")


# ============================================================================
# S3 class: stoch_path
# ============================================================================

#' Create a stoch_path Object
#'
#' Constructor for the core path object returned by all simulators in
#' \pkg{StochSimR}. Users rarely need to call this directly.
#'
#' @param times Numeric vector of time points (length \code{n}).
#' @param values Numeric vector or matrix of path values. If a vector, it is
#'   treated as a single path. If a matrix, each column represents one sample
#'   path and must have \code{n} rows matching \code{length(times)}.
#' @param process Character string naming the stochastic process (e.g.,
#'   \code{"Brownian Motion"}).
#' @param method Character string naming the simulation algorithm (e.g.,
#'   \code{"exact"}, \code{"euler"}).
#' @param params Named list of process parameters used in the simulation.
#'
#' @return An S3 object of class \code{"stoch_path"} with components:
#' \describe{
#'   \item{times}{Numeric vector of time points.}
#'   \item{values}{Numeric matrix of path values (rows = time, cols = paths).}
#'   \item{process}{Character string naming the process.}
#'   \item{method}{Character string naming the simulation method.}
#'   \item{params}{Named list of parameters.}
#'   \item{n_paths}{Integer, number of sample paths.}
#'   \item{n_steps}{Integer, number of time points.}
#' }
#'
#' @examples
#' sp <- new_stoch_path(
#'   times = seq(0, 1, length.out = 11),
#'   values = cumsum(rnorm(11)),
#'   process = "Custom Process",
#'   method = "manual"
#' )
#' sp
#'
#' @export
new_stoch_path <- function(times, values, process, method, params = list()) {
  if (is.null(dim(values))) {
    values <- matrix(values, ncol = 1L)
  }
  stopifnot(
    is.numeric(times),
    is.numeric(values),
    length(times) == nrow(values)
  )

  structure(
    list(
      times   = times,
      values  = values,
      process = process,
      method  = method,
      params  = params,
      n_paths = ncol(values),
      n_steps = length(times)
    ),
    class = "stoch_path"
  )
}

#' Test if an Object is a stoch_path
#'
#' @param x Any \R object.
#' @return \code{TRUE} if \code{x} inherits from class \code{"stoch_path"},
#'   \code{FALSE} otherwise.
#'
#' @examples
#' sp <- new_stoch_path(0:5, 1:6, "test", "test")
#' is_stoch_path(sp)   # TRUE
#' is_stoch_path(42)   # FALSE
#'
#' @export
is_stoch_path <- function(x) inherits(x, "stoch_path")

#' @export
print.stoch_path <- function(x, ...) {
  cat("StochSimR path object\n")
  cat(sprintf("  Process : %s\n", x$process))
  cat(sprintf("  Method  : %s\n", x$method))
  cat(sprintf("  Paths   : %d\n", x$n_paths))
  cat(sprintf("  Steps   : %d\n", x$n_steps))
  cat(sprintf("  Time    : [%.4g, %.4g]\n", min(x$times), max(x$times)))
  if (length(x$params) > 0L) {
    pvals <- vapply(x$params, function(v) {
      if (is.numeric(v) && length(v) == 1L) format(v, digits = 4) else
        paste(v, collapse = ",")
    }, character(1))
    pstr <- paste(names(x$params), "=", pvals, collapse = ", ")
    cat(sprintf("  Params  : %s\n", pstr))
  }
  invisible(x)
}

#' @export
summary.stoch_path <- function(object, ...) {
  path_summary(object)
}


# ============================================================================
# Internal validators
# ============================================================================

.validate_positive <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0) {
    stop(sprintf("'%s' must be a single positive number.", name), call. = FALSE)
  }
  invisible(NULL)
}

.validate_nonneg <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0) {
    stop(sprintf("'%s' must be a single non-negative number.", name),
         call. = FALSE)
  }
  invisible(NULL)
}

.validate_prob_matrix <- function(P) {
  if (!is.matrix(P) || !is.numeric(P)) {
    stop("Transition matrix must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(P) != ncol(P)) {
    stop("Transition matrix must be square.", call. = FALSE)
  }
  rs <- rowSums(P)
  if (any(abs(rs - 1) > 1e-10)) {
    stop("Each row of the transition matrix must sum to 1.", call. = FALSE)
  }
  if (any(P < -1e-15)) {
    stop("Transition probabilities must be non-negative.", call. = FALSE)
  }
  invisible(NULL)
}

.validate_n_paths <- function(n_paths) {
  if (!is.numeric(n_paths) || length(n_paths) != 1L || n_paths < 1L) {
    stop("'n_paths' must be a positive integer.", call. = FALSE)
  }
  invisible(NULL)
}

# Null-coalescing operator (internal only)
`%||%` <- function(a, b) if (is.null(a)) b else a
