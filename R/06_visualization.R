# ============================================================================
# Visualization & Summary Statistics
# ============================================================================

#' Plot Sample Paths
#'
#' @description
#' Creates a \pkg{ggplot2} visualisation of simulated sample paths with
#' optional sample mean overlay and pointwise confidence bands.
#'
#' @param x A \code{\link{new_stoch_path}} object.
#' @param max_paths Positive integer. Maximum paths to plot (subsampled
#'   randomly if \code{x$n_paths > max_paths}).
#' @param show_mean Logical. If \code{TRUE} (default), overlay the sample
#'   mean path in red.
#' @param show_bands Logical. If \code{TRUE} (default), show pointwise 2.5\%
#'   and 97.5\% quantile bands.
#' @param alpha_line Numeric in (0, 1]. Transparency for individual paths.
#' @param title Character or \code{NULL}. Custom plot title. If \code{NULL},
#'   a default title is generated from the process name.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' paths <- sim_brownian(T_max = 1, n_steps = 500, n_paths = 100)
#' plot_paths(paths, max_paths = 50, show_mean = TRUE, show_bands = TRUE)
#'
#' @export
plot_paths <- function(x, max_paths = 100L, show_mean = TRUE,
                       show_bands = TRUE, alpha_line = 0.3,
                       title = NULL) {
  if (!is_stoch_path(x)) {
    stop("'x' must be a stoch_path object.", call. = FALSE)
  }

  n_show <- min(x$n_paths, as.integer(max_paths))
  idx <- if (n_show < x$n_paths) {
    sort(sample.int(x$n_paths, n_show))
  } else {
    seq_len(n_show)
  }

  df <- data.frame(
    time  = rep(x$times, times = n_show),
    value = as.vector(x$values[, idx, drop = FALSE]),
    path  = rep(paste0("p", idx), each = x$n_steps)
  )

  p <- ggplot(df, aes(x = .data$time, y = .data$value,
                       group = .data$path)) +
    geom_line(alpha = alpha_line, linewidth = 0.4, color = "#3B82F6") +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 14),
      panel.grid.minor = element_blank()
    )

  if (show_bands && x$n_paths >= 5L) {
    mean_vals <- rowMeans(x$values)
    q_lo <- apply(x$values, 1, quantile, probs = 0.025)
    q_hi <- apply(x$values, 1, quantile, probs = 0.975)
    band_df <- data.frame(time = x$times, lo = q_lo, hi = q_hi)
    p <- p +
      geom_ribbon(data = band_df,
                  aes(x = .data$time, ymin = .data$lo, ymax = .data$hi,
                      group = NULL),
                  fill = "#3B82F6", alpha = 0.12, inherit.aes = FALSE)
  }

  if (show_mean && x$n_paths >= 2L) {
    mean_df <- data.frame(time = x$times, value = rowMeans(x$values))
    p <- p +
      geom_line(data = mean_df,
                aes(x = .data$time, y = .data$value, group = NULL),
                color = "#EF4444", linewidth = 1.2, inherit.aes = FALSE)
  }

  ttl <- if (!is.null(title)) title else
    paste0(x$process, " (", x$method, ")")
  p + labs(title = ttl, x = "Time", y = "Value")
}


#' Plot Terminal Value Distribution
#'
#' Histogram with kernel density overlay of the terminal values of simulated
#' paths.
#'
#' @param x A \code{\link{new_stoch_path}} object.
#' @param bins Positive integer. Number of histogram bins.
#' @param title Character or \code{NULL}. Custom title.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' paths <- sim_gbm(T_max = 1, n_steps = 252, mu = 0.05, sigma = 0.3,
#'                  x0 = 100, n_paths = 5000)
#' plot_distribution(paths)
#'
#' @export
plot_distribution <- function(x, bins = 50L, title = NULL) {
  if (!is_stoch_path(x)) {
    stop("'x' must be a stoch_path object.", call. = FALSE)
  }

  terminal <- x$values[nrow(x$values), ]
  df <- data.frame(value = terminal)

  ttl <- if (!is.null(title)) title else
    paste0("Terminal Distribution: ", x$process)

  ggplot(df, aes(x = .data$value)) +
    geom_histogram(aes(y = after_stat(density)),
                   bins = as.integer(bins), fill = "#6366F1", alpha = 0.6,
                   color = "white") +
    geom_density(linewidth = 1, color = "#EF4444") +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      panel.grid.minor = element_blank()
    ) +
    labs(title = ttl, x = "Terminal Value", y = "Density")
}


#' Plot Autocorrelation of Path Increments
#'
#' Displays the sample autocorrelation function (ACF) of path increments,
#' useful for verifying independence structure or detecting serial dependence.
#'
#' @param x A \code{\link{new_stoch_path}} object.
#' @param path_idx Positive integer. Which path to compute ACF for (default 1).
#' @param lag.max Positive integer. Maximum lag to display.
#' @param title Character or \code{NULL}. Custom title.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' paths <- sim_ou(T_max = 10, n_steps = 1000, theta = 2, mu = 0,
#'                 sigma = 1, x0 = 5, n_paths = 1)
#' plot_acf_paths(paths)
#'
#' @export
plot_acf_paths <- function(x, path_idx = 1L, lag.max = 40L, title = NULL) {
  if (!is_stoch_path(x)) {
    stop("'x' must be a stoch_path object.", call. = FALSE)
  }
  path_idx <- as.integer(path_idx)
  if (path_idx < 1L || path_idx > x$n_paths) {
    stop(sprintf("'path_idx' must be between 1 and %d.", x$n_paths),
         call. = FALSE)
  }

  vals <- x$values[, path_idx]
  increments <- diff(vals)
  acf_obj <- acf(increments, lag.max = as.integer(lag.max), plot = FALSE)

  df <- data.frame(
    lag = as.numeric(acf_obj$lag[-1L]),
    acf = as.numeric(acf_obj$acf[-1L])
  )

  ci_bound <- qnorm(0.975) / sqrt(length(increments))

  ttl <- if (!is.null(title)) title else
    paste0("Increment ACF: ", x$process)

  ggplot(df, aes(x = .data$lag, y = .data$acf)) +
    geom_hline(yintercept = 0, color = "gray40") +
    geom_hline(yintercept = c(-ci_bound, ci_bound),
               linetype = "dashed", color = "#3B82F6", alpha = 0.6) +
    geom_segment(aes(xend = .data$lag, yend = 0),
                 color = "#6366F1", linewidth = 0.8) +
    geom_point(color = "#6366F1", size = 2) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      panel.grid.minor = element_blank()
    ) +
    labs(title = ttl, x = "Lag", y = "ACF")
}


#' Path Summary Statistics
#'
#' Computes comprehensive summary statistics across all simulated paths,
#' including terminal value distribution, extremes, and increment properties.
#'
#' @param x A \code{\link{new_stoch_path}} object.
#'
#' @return A data frame with two columns: \code{statistic} (character) and
#'   \code{value} (numeric). Statistics include number of paths and steps,
#'   terminal value moments and quantiles, path extremes, and increment
#'   statistics.
#'
#' @examples
#' paths <- sim_brownian(T_max = 1, n_steps = 500, n_paths = 1000)
#' path_summary(paths)
#'
#' @export
path_summary <- function(x) {
  if (!is_stoch_path(x)) {
    stop("'x' must be a stoch_path object.", call. = FALSE)
  }

  terminal <- x$values[nrow(x$values), ]
  max_vals <- apply(x$values, 2, max)
  min_vals <- apply(x$values, 2, min)
  increments <- as.vector(apply(x$values, 2, diff))

  data.frame(
    statistic = c("n_paths", "n_steps", "T_max",
                  "terminal_mean", "terminal_sd", "terminal_median",
                  "terminal_q05", "terminal_q95",
                  "max_mean", "min_mean",
                  "increment_mean", "increment_sd",
                  "terminal_skewness", "terminal_kurtosis"),
    value = c(
      x$n_paths,
      x$n_steps - 1L,
      max(x$times),
      mean(terminal),
      sd(terminal),
      median(terminal),
      quantile(terminal, 0.05),
      quantile(terminal, 0.95),
      mean(max_vals),
      mean(min_vals),
      mean(increments),
      sd(increments),
      .skewness(terminal),
      .kurtosis(terminal)
    ),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}


#' Compare Simulation Methods
#'
#' Runs the same stochastic process under different simulation methods
#' (e.g., \code{"exact"} vs \code{"euler"}) and compares bias, variance,
#' and computation time.
#'
#' @param sim_fn A StochSimR simulation function that accepts a
#'   \code{method} argument.
#' @param methods Character vector. Method names to compare.
#' @param n_paths Positive integer. Paths per replication.
#' @param reference_fn Optional function receiving the argument list and
#'   returning the exact expected terminal value, for bias computation.
#' @param n_reps Positive integer. Independent replications per method.
#' @param ... Additional arguments to \code{sim_fn}.
#'
#' @return A data frame with one row per method and columns:
#'   \code{method}, \code{mean_terminal}, \code{sd_terminal}, \code{bias},
#'   \code{rmse}, \code{time_seconds}.
#'
#' @examples
#' # Compare exact vs Euler for OU (exact E[X_T] = mu for large T)
#' compare_methods(sim_ou, methods = c("exact", "euler"),
#'   n_paths = 200, n_reps = 10,
#'   T_max = 5, n_steps = 500, theta = 2, mu = 1, sigma = 0.5, x0 = 0)
#'
#' @export
compare_methods <- function(sim_fn, methods, n_paths = 1000L,
                            reference_fn = NULL, n_reps = 20L, ...) {
  n_paths <- as.integer(n_paths)
  n_reps <- as.integer(max(1L, n_reps))
  args <- list(...)
  args$n_paths <- n_paths

  rows <- vector("list", length(methods))

  for (m_idx in seq_along(methods)) {
    m <- methods[m_idx]
    terminal_means <- numeric(n_reps)
    args$method <- m

    t_start <- proc.time()[["elapsed"]]
    for (r in seq_len(n_reps)) {
      path <- do.call(sim_fn, args)
      terminal_means[r] <- mean(path$values[nrow(path$values), ])
    }
    t_elapsed <- proc.time()[["elapsed"]] - t_start

    grand_mean <- mean(terminal_means)

    bias <- if (!is.null(reference_fn)) grand_mean - reference_fn(args) else
      NA_real_
    rmse <- if (!is.null(reference_fn)) {
      ref <- reference_fn(args)
      sqrt(mean((terminal_means - ref)^2))
    } else NA_real_

    rows[[m_idx]] <- data.frame(
      method = m,
      mean_terminal = grand_mean,
      sd_terminal = sd(terminal_means),
      bias = bias,
      rmse = rmse,
      time_seconds = t_elapsed / n_reps,
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}


# ---------- Internal helpers ------------------------------------------------

#' @noRd
.skewness <- function(x) {
  n <- length(x)
  if (n < 3L) return(NA_real_)
  m <- mean(x)
  s <- sd(x)
  if (s < .Machine$double.eps) return(0)
  n / ((n - 1) * (n - 2)) * sum(((x - m) / s)^3)
}

#' @noRd
.kurtosis <- function(x) {
  n <- length(x)
  if (n < 4L) return(NA_real_)
  m <- mean(x)
  s <- sd(x)
  if (s < .Machine$double.eps) return(0)
  (n * (n + 1)) / ((n - 1) * (n - 2) * (n - 3)) * sum(((x - m) / s)^4) -
    3 * (n - 1)^2 / ((n - 2) * (n - 3))
}
