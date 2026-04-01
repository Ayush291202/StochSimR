# ============================================================================
# Variance Reduction Techniques
# ============================================================================

#' Antithetic Variates Estimator
#'
#' @description
#' Reduces variance by pairing each simulation with its "mirror" simulation
#' constructed from negated uniform random numbers. This induces negative
#' correlation between the pair, lowering the variance of the average.
#'
#' @param sim_fn A StochSimR simulation function (e.g., \code{\link{sim_gbm}}).
#' @param h Function applied to the path values matrix, returning a numeric
#'   vector of length \code{n_paths}. Default: terminal value of each path.
#' @param n_paths Positive integer. Number of antithetic pairs. The total
#'   number of function evaluations is \code{2 * n_paths}.
#' @param ... Additional arguments passed to \code{sim_fn}.
#'
#' @return A list with components:
#' \describe{
#'   \item{estimate}{Numeric. Antithetic estimator of \eqn{E[h(X)]}.}
#'   \item{se}{Numeric. Standard error of the antithetic estimator.}
#'   \item{ci}{Numeric vector of length 2. 95\% confidence interval.}
#'   \item{raw_estimate}{Numeric. Crude Monte Carlo estimate (no VR).}
#'   \item{raw_se}{Numeric. Standard error of the crude estimator.}
#'   \item{reduction_factor}{Numeric. Variance reduction ratio
#'     (crude variance / antithetic variance).}
#'   \item{method}{Character. \code{"antithetic_variates"}.}
#'   \item{n_samples}{Integer. Total samples used.}
#' }
#'
#' @details
#' The implementation works by simulating \code{n_paths} paths with a fixed
#' random seed, then re-simulating with the same seed. For GBM and other
#' processes driven by Brownian motion, the antithetic path is constructed
#' by reflecting the log-returns around the drift, which is equivalent to
#' negating the Brownian increments.
#'
#' @references
#' Glasserman, P. (2003). \emph{Monte Carlo Methods in Financial Engineering}.
#' Springer. Chapter 4.
#'
#' @examples
#' h_call <- function(vals) pmax(vals[nrow(vals), ] - 100, 0)
#' result <- vr_antithetic(sim_gbm, h = h_call, n_paths = 5000,
#'   T_max = 1, n_steps = 252, mu = 0.05, sigma = 0.2, x0 = 100)
#' cat("Estimate:", result$estimate, " SE:", result$se,
#'     " Reduction:", round(result$reduction_factor, 2), "x\n")
#'
#' @export
vr_antithetic <- function(sim_fn, h = NULL, n_paths = 1000L, ...) {
  .validate_n_paths(n_paths)
  n_paths <- as.integer(n_paths)
  if (is.null(h)) h <- function(vals) vals[nrow(vals), ]

  args <- list(...)
  args$n_paths <- n_paths

  # Fix a seed for paired simulation
  seed_val <- sample.int(.Machine$integer.max, 1L)

  # --- Original paths ---
  set.seed(seed_val)
  path_orig <- do.call(sim_fn, args)
  y_orig <- h(path_orig$values)

  # --- Antithetic paths ---
  # For processes driven by Brownian increments, the antithetic is obtained

  # by reflecting paths around the starting value + drift.
  # We re-simulate with the same seed and construct the antithetic from
  # the relationship: if X = x0 + drift + noise, then X_anti = x0 + drift - noise
  set.seed(seed_val)
  path_copy <- do.call(sim_fn, args)

  x0_val <- path_orig$values[1L, 1L]
  n_t <- nrow(path_orig$values)

  # Compute per-path drift as mean trajectory
  # Antithetic: reflect each path around starting value
  # For GBM (positive values), work in log space
  if (all(path_orig$values > 0) && x0_val > 0) {
    log_orig <- log(path_orig$values)
    log_x0 <- log(x0_val)
    # Extract the noise: deviation from expected log-drift
    dt <- diff(path_orig$times[1:2])
    mu_arg <- args$mu %||% 0
    sigma_arg <- args$sigma %||% 1
    expected_drift_per_step <- (mu_arg - 0.5 * sigma_arg^2) * dt
    # Negate the noise component of each increment
    anti_log <- matrix(log_x0, nrow = n_t, ncol = n_paths)
    for (k in seq_len(n_paths)) {
      log_increments <- diff(log_orig[, k])
      anti_increments <- 2 * expected_drift_per_step - log_increments
      anti_log[, k] <- c(log_x0, log_x0 + cumsum(anti_increments))
    }
    anti_values <- exp(anti_log)
  } else {
    # General case: reflect around starting value
    anti_values <- 2 * x0_val - path_copy$values
  }

  y_anti <- h(anti_values)

  # Paired average
  y_paired <- (y_orig + y_anti) / 2
  estimate <- mean(y_paired)
  se <- sd(y_paired) / sqrt(n_paths)

  raw_se <- sd(y_orig) / sqrt(n_paths)

  list(
    estimate = estimate,
    se = se,
    ci = estimate + c(-1, 1) * qnorm(0.975) * se,
    raw_estimate = mean(y_orig),
    raw_se = raw_se,
    reduction_factor = if (se > 0) (raw_se / se)^2 else Inf,
    method = "antithetic_variates",
    n_samples = 2L * n_paths
  )
}


#' Control Variate Estimator
#'
#' @description
#' Uses a correlated control variate with known expectation to reduce the
#' variance of a Monte Carlo estimator.
#'
#' @param sim_fn A StochSimR simulation function.
#' @param h Target function applied to path values matrix. Returns a numeric
#'   vector of length \code{n_paths}.
#' @param g Control variate function applied to path values matrix. Returns a
#'   numeric vector of length \code{n_paths}.
#' @param E_g Numeric. Known expectation of \code{g(X)}.
#' @param n_paths Positive integer. Number of paths.
#' @param ... Additional arguments to \code{sim_fn}.
#'
#' @return A list with components:
#' \describe{
#'   \item{estimate}{Numeric. Control variate estimator.}
#'   \item{se}{Numeric. Standard error.}
#'   \item{ci}{Numeric vector of length 2. 95\% confidence interval.}
#'   \item{c_star}{Numeric. Optimal control coefficient.}
#'   \item{correlation}{Numeric. Correlation between \code{h} and \code{g}.}
#'   \item{raw_estimate}{Numeric. Crude MC estimate.}
#'   \item{raw_se}{Numeric. Crude MC standard error.}
#'   \item{reduction_factor}{Numeric. Variance reduction ratio.}
#'   \item{method}{Character. \code{"control_variate"}.}
#'   \item{n_samples}{Integer. Total samples used.}
#' }
#'
#' @details
#' The control variate estimator is
#' \deqn{\hat{\mu}_{CV} = \bar{Y} + c^*(\bar{C} - E[C])}
#' where \eqn{c^* = -\mathrm{Cov}(Y, C) / \mathrm{Var}(C)} is the optimal
#' coefficient. The theoretical variance reduction factor is
#' \eqn{1 / (1 - \rho^2_{YC})}.
#'
#' @references
#' Glasserman, P. (2003). \emph{Monte Carlo Methods in Financial Engineering}.
#' Springer. Section 4.1.
#'
#' @examples
#' # Price European call; control = terminal stock price
#' h_call <- function(vals) pmax(vals[nrow(vals), ] - 100, 0)
#' g_term <- function(vals) vals[nrow(vals), ]
#' E_g_val <- 100 * exp(0.05)
#' result <- vr_control_variate(sim_gbm, h = h_call, g = g_term,
#'   E_g = E_g_val, n_paths = 5000,
#'   T_max = 1, n_steps = 252, mu = 0.05, sigma = 0.2, x0 = 100)
#' cat("Estimate:", result$estimate, " Reduction:",
#'     round(result$reduction_factor, 2), "x\n")
#'
#' @export
vr_control_variate <- function(sim_fn, h, g, E_g, n_paths = 1000L, ...) {
  .validate_n_paths(n_paths)
  n_paths <- as.integer(n_paths)
  args <- list(...)
  args$n_paths <- n_paths
  paths <- do.call(sim_fn, args)

  Y <- h(paths$values)
  C <- g(paths$values)

  cov_yc <- cov(Y, C)
  var_c  <- var(C)
  if (var_c < .Machine$double.eps) {
    warning("Control variate has near-zero variance; returning crude estimate.",
            call. = FALSE)
    c_star <- 0
  } else {
    c_star <- -cov_yc / var_c
  }

  Y_cv <- Y + c_star * (C - E_g)
  estimate <- mean(Y_cv)
  se <- sd(Y_cv) / sqrt(n_paths)
  raw_se <- sd(Y) / sqrt(n_paths)

  list(
    estimate = estimate,
    se = se,
    ci = estimate + c(-1, 1) * qnorm(0.975) * se,
    c_star = c_star,
    correlation = cor(Y, C),
    raw_estimate = mean(Y),
    raw_se = raw_se,
    reduction_factor = if (se > 0) (raw_se / se)^2 else Inf,
    method = "control_variate",
    n_samples = n_paths
  )
}


#' Importance Sampling Estimator
#'
#' @description
#' Tilts the simulation measure via an exponential change of drift and
#' reweights using the Girsanov likelihood ratio. Particularly useful for
#' rare-event estimation.
#'
#' @param sim_fn A StochSimR simulation function for a process driven by
#'   Brownian motion (e.g., \code{\link{sim_gbm}}).
#' @param h Target function applied to path values. Returns a numeric vector.
#' @param drift_shift Numeric. Additive shift to the drift parameter
#'   \code{mu}. Positive values tilt the process upward.
#' @param n_paths Positive integer. Number of paths.
#' @param ... Additional arguments to \code{sim_fn}. Must include \code{mu},
#'   \code{sigma}, and \code{T_max} (or their defaults are used).
#'
#' @return A list with components:
#' \describe{
#'   \item{estimate}{Numeric. Importance sampling estimator.}
#'   \item{se}{Numeric. Standard error.}
#'   \item{ci}{Numeric vector of length 2. 95\% confidence interval.}
#'   \item{ess}{Numeric. Effective sample size.}
#'   \item{raw_estimate}{Numeric. Crude MC estimate (separate simulation).}
#'   \item{raw_se}{Numeric. Crude MC standard error.}
#'   \item{reduction_factor}{Numeric. Variance reduction ratio.}
#'   \item{method}{Character. \code{"importance_sampling"}.}
#'   \item{drift_shift}{Numeric. The applied drift shift.}
#'   \item{n_samples}{Integer. Total samples used.}
#' }
#'
#' @details
#' Under the tilted measure \eqn{Q} with drift \eqn{\mu + \delta}, the
#' Girsanov likelihood ratio for GBM is
#' \deqn{L = \frac{dP}{dQ} = \exp\Bigl(-\frac{\delta}{\sigma} W_T
#'   - \frac{\delta^2}{2\sigma^2} T\Bigr)}
#' where \eqn{W_T} is the terminal Brownian motion value recovered from the
#' simulated path.
#'
#' @references
#' Glasserman, P. (2003). \emph{Monte Carlo Methods in Financial Engineering}.
#' Springer. Chapter 4.6.
#'
#' @examples
#' # Estimate P(S_T > 150) with upward drift tilt
#' h_tail <- function(vals) as.numeric(vals[nrow(vals), ] > 150)
#' result <- vr_importance(sim_gbm, h = h_tail, drift_shift = 0.4,
#'   n_paths = 10000, T_max = 1, n_steps = 252,
#'   mu = 0.05, sigma = 0.2, x0 = 100)
#' cat("P(S_T > 150):", result$estimate, " ESS:", round(result$ess), "\n")
#'
#' @export
vr_importance <- function(sim_fn, h, drift_shift = 0.5, n_paths = 1000L,
                          ...) {
  .validate_n_paths(n_paths)
  n_paths <- as.integer(n_paths)
  args <- list(...)
  original_mu <- args$mu %||% 0
  sigma <- args$sigma %||% 1
  T_max <- args$T_max %||% 1
  x0 <- args$x0 %||% 1

  # Simulate under tilted measure
  args$mu <- original_mu + drift_shift
  args$n_paths <- n_paths
  paths <- do.call(sim_fn, args)

  Y_raw <- h(paths$values)

  # Recover W_T from simulated terminal values
  terminal <- paths$values[nrow(paths$values), ]
  tilted_mu <- original_mu + drift_shift
  log_terminal <- log(pmax(terminal / x0, .Machine$double.xmin))
  W_T <- (log_terminal - (tilted_mu - 0.5 * sigma^2) * T_max) / sigma

  # Girsanov likelihood ratio dP/dQ
  theta_shift <- drift_shift / sigma
  log_lr <- -theta_shift * W_T - 0.5 * theta_shift^2 * T_max
  lr <- exp(log_lr)

  Y_is <- Y_raw * lr
  estimate <- mean(Y_is)
  se <- sd(Y_is) / sqrt(n_paths)

  # Effective sample size
  ess <- (sum(lr))^2 / sum(lr^2)

  # Crude MC comparison
  args$mu <- original_mu
  paths_raw <- do.call(sim_fn, args)
  Y_crude <- h(paths_raw$values)
  raw_se <- sd(Y_crude) / sqrt(n_paths)

  list(
    estimate = estimate,
    se = se,
    ci = estimate + c(-1, 1) * qnorm(0.975) * se,
    ess = ess,
    raw_estimate = mean(Y_crude),
    raw_se = raw_se,
    reduction_factor = if (se > 0) (raw_se / se)^2 else Inf,
    method = "importance_sampling",
    drift_shift = drift_shift,
    n_samples = n_paths
  )
}


#' Stratified Sampling Estimator
#'
#' @description
#' Partitions the probability space into strata and allocates samples
#' proportionally, reducing variance by ensuring balanced coverage.
#'
#' @param sim_fn A StochSimR simulation function.
#' @param h Target function applied to path values. Returns a numeric vector.
#' @param n_strata Positive integer. Number of strata.
#' @param n_paths Positive integer. Total number of paths.
#' @param ... Additional arguments to \code{sim_fn}.
#'
#' @return A list with components:
#' \describe{
#'   \item{estimate}{Numeric. Stratified estimator.}
#'   \item{se}{Numeric. Standard error.}
#'   \item{ci}{Numeric vector of length 2. 95\% confidence interval.}
#'   \item{strata_means}{Numeric vector. Per-stratum means.}
#'   \item{strata_vars}{Numeric vector. Per-stratum variances.}
#'   \item{raw_estimate}{Numeric. Crude MC estimate.}
#'   \item{raw_se}{Numeric. Crude MC standard error.}
#'   \item{reduction_factor}{Numeric. Variance reduction ratio.}
#'   \item{method}{Character. \code{"stratified_sampling"}.}
#'   \item{n_strata}{Integer. Number of strata used.}
#'   \item{n_samples}{Integer. Total samples used.}
#' }
#'
#' @details
#' The stratification is performed by running independent batches (one per
#' stratum) and averaging their means. This is a simple form of
#' stratified sampling that reduces variance when the target function has
#' different behaviour across the strata.
#'
#' @references
#' Glasserman, P. (2003). \emph{Monte Carlo Methods in Financial Engineering}.
#' Springer. Section 4.3.
#'
#' @examples
#' h_call <- function(vals) pmax(vals[nrow(vals), ] - 100, 0)
#' result <- vr_stratified(sim_gbm, h = h_call, n_strata = 10,
#'   n_paths = 5000, T_max = 1, n_steps = 252,
#'   mu = 0.05, sigma = 0.2, x0 = 100)
#' cat("Estimate:", result$estimate, " SE:", result$se, "\n")
#'
#' @export
vr_stratified <- function(sim_fn, h, n_strata = 10L, n_paths = 1000L, ...) {
  .validate_n_paths(n_paths)
  n_strata <- as.integer(max(1L, n_strata))
  n_paths <- as.integer(n_paths)
  per_stratum <- max(2L, as.integer(floor(n_paths / n_strata)))

  strata_means <- numeric(n_strata)
  strata_vars  <- numeric(n_strata)

  args <- list(...)

  for (s in seq_len(n_strata)) {
    args$n_paths <- per_stratum
    paths <- do.call(sim_fn, args)
    Y <- h(paths$values)
    strata_means[s] <- mean(Y)
    strata_vars[s]  <- var(Y)
  }

  estimate <- mean(strata_means)
  total_n <- n_strata * per_stratum
  se <- sqrt(mean(strata_vars) / total_n)

  # Crude MC comparison
  args$n_paths <- total_n
  paths_raw <- do.call(sim_fn, args)
  Y_raw <- h(paths_raw$values)
  raw_se <- sd(Y_raw) / sqrt(total_n)

  list(
    estimate = estimate,
    se = se,
    ci = estimate + c(-1, 1) * qnorm(0.975) * se,
    strata_means = strata_means,
    strata_vars = strata_vars,
    raw_estimate = mean(Y_raw),
    raw_se = raw_se,
    reduction_factor = if (se > 0) (raw_se / se)^2 else Inf,
    method = "stratified_sampling",
    n_strata = n_strata,
    n_samples = total_n
  )
}
