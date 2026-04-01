# ============================================================================
# Monte Carlo Estimation & Rare-Event Simulation
# ============================================================================

#' Monte Carlo Estimator with Diagnostics
#'
#' @description
#' General-purpose Monte Carlo estimator that simulates paths from any
#' StochSimR process, evaluates a target functional, and provides convergence
#' diagnostics via batch means.
#'
#' @param sim_fn A StochSimR simulation function.
#' @param h Functional to evaluate on paths. Receives the values matrix
#'   (rows = time, columns = paths) and returns a numeric vector of length
#'   \code{n_paths}.
#' @param n_paths Positive integer. Total Monte Carlo replications.
#' @param batch_size Positive integer. Size of each batch for batch-means
#'   standard error estimation.
#' @param alpha Numeric in (0, 1). Significance level for confidence interval
#'   (default 0.05 gives 95\% CI).
#' @param ... Additional arguments passed to \code{sim_fn}.
#'
#' @return A list with components:
#' \describe{
#'   \item{estimate}{Numeric. Monte Carlo estimate of \eqn{E[h(X)]}.}
#'   \item{se}{Numeric. Standard error.}
#'   \item{ci}{Numeric vector of length 2. Confidence interval.}
#'   \item{alpha}{Numeric. Significance level used.}
#'   \item{n_samples}{Integer. Actual number of samples.}
#'   \item{batch_means}{Numeric vector. Per-batch means.}
#'   \item{batch_vars}{Numeric vector. Per-batch variances.}
#'   \item{convergence}{Data frame with columns \code{n}, \code{running_mean},
#'     and \code{running_se} for monitoring convergence.}
#'   \item{method}{Character. \code{"monte_carlo"}.}
#' }
#'
#' @examples
#' # Estimate E[max(B_1, 0)] where B is standard Brownian motion
#' # Exact answer: 1/sqrt(2*pi) ~ 0.3989
#' h_pos <- function(vals) pmax(vals[nrow(vals), ], 0)
#' mc <- mc_estimate(sim_brownian, h = h_pos, n_paths = 10000,
#'                   T_max = 1, n_steps = 100)
#' cat("Estimate:", mc$estimate, "+/-", mc$se, "\n")
#'
#' @export
mc_estimate <- function(sim_fn, h, n_paths = 10000L, batch_size = 500L,
                        alpha = 0.05, ...) {
  .validate_n_paths(n_paths)
  n_paths <- as.integer(n_paths)
  batch_size <- as.integer(max(1L, batch_size))

  n_batches <- max(1L, ceiling(n_paths / batch_size))
  actual_per_batch <- ceiling(n_paths / n_batches)

  batch_means <- numeric(n_batches)
  batch_vars  <- numeric(n_batches)
  all_values  <- numeric(0)

  args <- list(...)

  for (b in seq_len(n_batches)) {
    args$n_paths <- actual_per_batch
    paths <- do.call(sim_fn, args)
    Y <- h(paths$values)
    batch_means[b] <- mean(Y)
    batch_vars[b]  <- var(Y)
    all_values <- c(all_values, Y)
  }

  estimate <- mean(all_values)
  n_total <- length(all_values)
  se <- sd(all_values) / sqrt(n_total)

  z <- qnorm(1 - alpha / 2)
  ci <- estimate + c(-1, 1) * z * se

  # Convergence trace (subsampled for efficiency)
  trace_idx <- unique(c(
    seq(1L, min(n_total, 100L)),
    seq(100L, n_total, by = max(1L, n_total %/% 500L)),
    n_total
  ))
  trace_idx <- sort(unique(trace_idx[trace_idx >= 1L & trace_idx <= n_total]))

  running_mean <- cumsum(all_values)[trace_idx] / trace_idx
  running_se <- vapply(trace_idx, function(i) {
    if (i < 2L) return(NA_real_)
    sd(all_values[seq_len(i)]) / sqrt(i)
  }, numeric(1))

  list(
    estimate = estimate,
    se = se,
    ci = ci,
    alpha = alpha,
    n_samples = n_total,
    batch_means = batch_means,
    batch_vars = batch_vars,
    convergence = data.frame(
      n = trace_idx,
      running_mean = running_mean,
      running_se = running_se
    ),
    method = "monte_carlo"
  )
}


#' Rare-Event Simulation
#'
#' Estimates probabilities of rare events using either the cross-entropy
#' method (adaptive importance sampling) or multilevel splitting.
#'
#' @param sim_fn A StochSimR simulation function.
#' @param indicator Indicator function for the rare event. Receives the values
#'   matrix and returns a 0/1 numeric vector of length \code{n_paths}.
#' @param score Continuous scoring function used for adaptive thresholding.
#'   Higher scores indicate proximity to the rare event. Receives the values
#'   matrix and returns a numeric vector. Required for both methods.
#' @param n_paths Positive integer. Paths per iteration.
#' @param n_iter Positive integer. Number of adaptive iterations.
#' @param quantile_level Numeric in (0, 1). Quantile for threshold selection
#'   in each iteration (default 0.9).
#' @param method Character. \code{"cross_entropy"} (default) or
#'   \code{"splitting"}.
#' @param ... Additional arguments to \code{sim_fn}.
#'
#' @return A list with components:
#' \describe{
#'   \item{probability}{Numeric. Estimated rare-event probability.}
#'   \item{se}{Numeric. Standard error (cross-entropy only).}
#'   \item{ci}{Numeric vector of length 2. 95\% confidence interval
#'     (cross-entropy only).}
#'   \item{log10_probability}{Numeric. Log-10 of the estimated probability.}
#'   \item{diagnostics}{List. Per-iteration diagnostic information.}
#'   \item{method}{Character. Method used.}
#'   \item{n_total_samples}{Integer. Total paths simulated.}
#' }
#'
#' @details
#' The cross-entropy method iteratively updates a drift parameter to
#' maximise the likelihood of the rare event among elite samples (those
#' exceeding the \code{quantile_level} quantile of the score function).
#'
#' Multilevel splitting maintains a population of particles, discarding
#' those below a threshold and resampling (branching) from survivors. The
#' probability is estimated as the product of survival fractions across
#' levels.
#'
#' @references
#' Rubinstein, R. Y. & Kroese, D. P. (2004). \emph{The Cross-Entropy
#' Method}. Springer.
#'
#' Cerou, F. & Guyader, A. (2007). Adaptive multilevel splitting for rare
#' event analysis. \emph{Stochastic Analysis and Applications}, 25(2),
#' 417--443.
#'
#' @examples
#' # Estimate P(S_T > 200) for GBM
#' indicator_fn <- function(vals) as.numeric(vals[nrow(vals), ] > 200)
#' score_fn <- function(vals) vals[nrow(vals), ]
#' result <- mc_rare_event(sim_gbm, indicator = indicator_fn,
#'   score = score_fn, n_paths = 5000, n_iter = 5,
#'   T_max = 1, n_steps = 252, mu = 0.05, sigma = 0.2, x0 = 100)
#' cat("P(S_T > 200):", result$probability, "\n")
#'
#' @export
mc_rare_event <- function(sim_fn, indicator, score,
                          n_paths = 5000L, n_iter = 5L,
                          quantile_level = 0.9,
                          method = c("cross_entropy", "splitting"),
                          ...) {
  method <- match.arg(method)
  .validate_n_paths(n_paths)
  args <- list(...)

  if (method == "cross_entropy") {
    .rare_event_ce(sim_fn, indicator, score, n_paths, n_iter,
                   quantile_level, args)
  } else {
    .rare_event_splitting(sim_fn, indicator, score, n_paths, n_iter,
                          quantile_level, args)
  }
}


# ---------- Cross-Entropy Method (internal) ----------------------------------

#' @noRd
.rare_event_ce <- function(sim_fn, indicator, score, n_paths, n_iter,
                           quantile_level, args) {
  n_paths <- as.integer(n_paths)
  original_mu <- args$mu %||% 0
  sigma <- args$sigma %||% 1
  T_max <- args$T_max %||% 1
  x0 <- args$x0 %||% 1

  drift_shift <- 0
  diagnostics <- list()

  for (iter in seq_len(n_iter)) {
    args_iter <- args
    args_iter$mu <- original_mu + drift_shift
    args_iter$n_paths <- n_paths
    paths <- do.call(sim_fn, args_iter)

    # Girsanov likelihood ratio
    terminal <- paths$values[nrow(paths$values), ]
    log_term <- log(pmax(terminal / x0, .Machine$double.xmin))
    tilted_mu <- original_mu + drift_shift
    W_T <- (log_term - (tilted_mu - 0.5 * sigma^2) * T_max) / sigma
    theta_val <- drift_shift / sigma
    lr <- exp(-theta_val * W_T - 0.5 * theta_val^2 * T_max)

    I <- indicator(paths$values)
    scores <- score(paths$values)
    gamma_q <- quantile(scores, quantile_level)

    p_hat <- mean(I * lr)

    diagnostics[[iter]] <- list(
      drift = drift_shift,
      p_hat = p_hat,
      hit_rate = mean(I),
      threshold = gamma_q
    )

    # Update drift from elite samples
    if (iter < n_iter) {
      elite <- which(scores >= gamma_q)
      if (length(elite) > 1L) {
        elite_lr <- lr[elite]
        elite_log_term <- log_term[elite]
        w <- elite_lr / sum(elite_lr)
        new_mu_est <- sum(w * elite_log_term) / T_max + 0.5 * sigma^2
        drift_shift <- new_mu_est - original_mu
        # Dampen updates to avoid instability
        drift_shift <- min(max(drift_shift, -2), 2)
      }
    }
  }

  # Final estimate from last iteration
  p_est <- diagnostics[[n_iter]]$p_hat
  I_weighted <- I * lr
  se <- sd(I_weighted) / sqrt(n_paths)

  list(
    probability = p_est,
    se = se,
    ci = pmax(0, p_est + c(-1, 1) * qnorm(0.975) * se),
    log10_probability = log10(max(p_est, .Machine$double.xmin)),
    final_drift_shift = drift_shift,
    diagnostics = diagnostics,
    method = "cross_entropy",
    n_total_samples = n_paths * n_iter
  )
}


# ---------- Multilevel Splitting (internal) ----------------------------------

#' @noRd
.rare_event_splitting <- function(sim_fn, indicator, score, n_paths, n_iter,
                                  quantile_level, args) {
  n_paths <- as.integer(n_paths)

  # Initial population
  args$n_paths <- n_paths
  paths <- do.call(sim_fn, args)
  scores <- score(paths$values)

  p_product <- 1
  level_info <- list()

  for (level in seq_len(n_iter)) {
    gamma_l <- quantile(scores, quantile_level)
    survived <- scores >= gamma_l
    n_survived <- sum(survived)

    if (n_survived == 0L) {
      level_info[[level]] <- list(
        threshold = gamma_l, n_survived = 0L, p_level = 0
      )
      break
    }

    p_level <- n_survived / n_paths
    p_product <- p_product * p_level

    level_info[[level]] <- list(
      threshold = gamma_l,
      n_survived = n_survived,
      p_level = p_level,
      p_cumulative = p_product
    )

    # Resample from survivors and mutate
    if (level < n_iter) {
      # Multinomial resampling from survivor indices
      survivor_idx <- which(survived)
      resample_idx <- sample(survivor_idx, n_paths, replace = TRUE)

      # Mutation: re-simulate entire paths (simple regeneration)
      # Each resampled particle gets a fresh simulation
      args$n_paths <- n_paths
      new_paths <- do.call(sim_fn, args)
      new_scores <- score(new_paths$values)

      # Keep new scores only if they exceed current threshold
      # (otherwise retain parent score)
      improved <- new_scores >= gamma_l
      scores <- ifelse(improved, new_scores, scores[resample_idx])
      paths$values[, improved] <- new_paths$values[, improved]
    }
  }

  # Final indicator evaluation
  I_final <- indicator(paths$values)
  p_est <- p_product * mean(I_final[scores >= gamma_l])
  p_est <- max(0, min(1, p_est))

  list(
    probability = p_est,
    log10_probability = log10(max(p_est, .Machine$double.xmin)),
    levels = level_info,
    method = "splitting",
    n_total_samples = n_paths * n_iter
  )
}
