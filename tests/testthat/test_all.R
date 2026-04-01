# ============================================================================
# Tests for StochSimR
# ============================================================================

# -- Core class ---------------------------------------------------------------

test_that("new_stoch_path creates valid objects", {
  sp <- new_stoch_path(0:10, matrix(rnorm(11), ncol = 1),
                       "test", "test_method")
  expect_true(is_stoch_path(sp))
  expect_equal(sp$n_paths, 1L)
  expect_equal(sp$n_steps, 11L)
})

test_that("new_stoch_path coerces vector to single-column matrix", {
  sp <- new_stoch_path(0:4, 1:5, "test", "test")
  expect_equal(ncol(sp$values), 1L)
  expect_equal(nrow(sp$values), 5L)
})

test_that("is_stoch_path returns FALSE for non-stoch_path", {
  expect_false(is_stoch_path(42))
  expect_false(is_stoch_path(data.frame()))
})

test_that("print.stoch_path produces output", {
  sp <- new_stoch_path(0:5, matrix(1:6, ncol = 1), "Test", "test")
  expect_output(print(sp), "StochSimR path object")
  expect_output(print(sp), "Process")
})

# -- Input validation ---------------------------------------------------------

test_that("simulators reject invalid inputs", {
  expect_error(sim_poisson(T_max = -1), "positive")
  expect_error(sim_poisson(lambda = -1), "positive")
  expect_error(sim_brownian(sigma = -1), "positive")
  expect_error(sim_gbm(x0 = -1), "positive")
  expect_error(sim_ou(theta = -1), "positive")
  expect_error(sim_hawkes(mu = -1), "positive")
})

test_that("sim_markov validates transition matrix", {
  P_bad_sum <- matrix(c(0.5, 0.6, 0.4, 0.6), nrow = 2, byrow = TRUE)
  expect_error(sim_markov(P_bad_sum), "sum to 1")

  P_neg <- matrix(c(1.1, -0.1, 0.4, 0.6), nrow = 2, byrow = TRUE)
  expect_error(sim_markov(P_neg), "non-negative")

  P_rect <- matrix(1:6, nrow = 2)
  expect_error(sim_markov(P_rect), "square")
})

test_that("sim_markov validates x0 range", {
  P <- matrix(c(0.5, 0.5, 0.5, 0.5), nrow = 2)
  expect_error(sim_markov(P, x0 = 5), "between 1 and 2")
})

# -- Poisson Process ----------------------------------------------------------

test_that("sim_poisson returns correct structure", {
  p <- sim_poisson(T_max = 5, lambda = 2, n_paths = 10)
  expect_true(is_stoch_path(p))
  expect_equal(p$n_paths, 10L)
  expect_equal(p$process, "Poisson Process")
  expect_equal(p$method, "exact")
})

test_that("Poisson paths are non-decreasing", {
  p <- sim_poisson(T_max = 5, lambda = 3, n_paths = 5)
  for (k in seq_len(p$n_paths)) {
    expect_true(all(diff(p$values[, k]) >= 0))
  }
})

test_that("inhomogeneous Poisson uses thinning", {
  rate_fn <- function(t) 2 + sin(t)
  p <- sim_poisson(T_max = 10, lambda = rate_fn, lambda_max = 3, n_paths = 3)
  expect_equal(p$method, "thinning")
})

test_that("inhomogeneous Poisson requires lambda_max", {
  expect_error(sim_poisson(lambda = function(t) t), "lambda_max")
})

# -- Brownian Motion ----------------------------------------------------------

test_that("sim_brownian starts at x0", {
  b <- sim_brownian(T_max = 1, n_steps = 100, x0 = 5, n_paths = 10)
  expect_true(all(b$values[1, ] == 5))
})

test_that("Brownian terminal mean is approximately correct", {
  set.seed(42)
  b <- sim_brownian(T_max = 1, n_steps = 500, mu = 3, n_paths = 10000)
  terminal_mean <- mean(b$values[nrow(b$values), ])
  expect_equal(terminal_mean, 3, tolerance = 0.1)
})

test_that("Brownian bridge method works", {
  b <- sim_brownian(T_max = 1, n_steps = 200, n_paths = 5, method = "bridge")
  expect_equal(b$method, "bridge")
  expect_true(all(b$values[1, ] == 0))
})

# -- Markov Chain -------------------------------------------------------------

test_that("sim_markov produces valid states", {
  P <- matrix(c(0.7, 0.3, 0.4, 0.6), nrow = 2, byrow = TRUE)
  m <- sim_markov(P, n_steps = 100, x0 = 1, n_paths = 5)
  expect_true(is_stoch_path(m))
  expect_true(all(m$values %in% 1:2))
  expect_true(all(m$values[1, ] == 1))
})

test_that("Markov chain converges to stationary distribution", {
  P <- matrix(c(0.7, 0.2, 0.1,
                0.3, 0.4, 0.3,
                0.2, 0.3, 0.5), nrow = 3, byrow = TRUE)
  set.seed(123)
  m <- sim_markov(P, n_steps = 50000, x0 = 1, n_paths = 1)
  freq <- as.numeric(table(factor(m$values, levels = 1:3))) / length(m$values)
  # Stationary: pi = (21/46, 13/46, 12/46) ≈ (0.457, 0.283, 0.261)
  expect_equal(freq[1], 21/46, tolerance = 0.03)
  expect_equal(freq[2], 13/46, tolerance = 0.03)
})

# -- Levy Processes -----------------------------------------------------------

test_that("Gamma subordinator is non-decreasing", {
  g <- sim_levy(T_max = 5, n_steps = 200, type = "gamma",
                shape = 2, rate = 1, n_paths = 5)
  expect_true(is_stoch_path(g))
  for (k in seq_len(g$n_paths)) {
    expect_true(all(diff(g$values[, k]) >= 0))
  }
})

test_that("Variance-gamma process runs", {
  vg <- sim_levy(T_max = 1, n_steps = 100, type = "variance_gamma",
                 theta = 0.1, sigma = 0.3, nu = 0.5, n_paths = 3)
  expect_true(is_stoch_path(vg))
  expect_true(all(is.finite(vg$values)))
})

test_that("Stable process rejects invalid alpha", {
  expect_error(sim_levy(type = "stable", alpha = 3), "alpha")
})

# -- Jump-Diffusion -----------------------------------------------------------

test_that("Jump-diffusion returns positive values", {
  set.seed(42)
  jd <- sim_jump_diffusion(T_max = 1, n_steps = 500, n_paths = 10,
                           mu = 0.05, sigma = 0.2, lambda = 2,
                           mu_j = 0, sigma_j = 0.05, x0 = 100)
  expect_true(is_stoch_path(jd))
  expect_true(all(jd$values > 0))
})

# -- Hawkes Process -----------------------------------------------------------

test_that("Hawkes produces non-decreasing counting process", {
  h <- sim_hawkes(T_max = 20, mu = 0.5, alpha = 0.6, beta = 1, n_paths = 3)
  expect_true(is_stoch_path(h))
  for (k in seq_len(h$n_paths)) {
    expect_true(all(diff(h$values[, k]) >= 0))
  }
})

test_that("Hawkes warns for explosive regime", {
  expect_warning(sim_hawkes(alpha = 2, beta = 1), "non-stationary")
})

# -- GBM ----------------------------------------------------------------------

test_that("GBM exact and euler both produce positive values", {
  set.seed(42)
  g1 <- sim_gbm(n_steps = 252, n_paths = 10, method = "exact")
  g2 <- sim_gbm(n_steps = 252, n_paths = 10, method = "euler")
  expect_true(all(g1$values > 0))
  # Euler can go negative in extreme cases, but should be mostly positive
  expect_true(mean(g2$values > 0) > 0.99)
})

# -- Ornstein-Uhlenbeck -------------------------------------------------------

test_that("OU converges to long-run mean", {
  set.seed(42)
  ou <- sim_ou(T_max = 50, n_steps = 5000, theta = 5, mu = 3,
               sigma = 0.5, x0 = 0, n_paths = 500)
  terminal_mean <- mean(ou$values[nrow(ou$values), ])
  expect_equal(terminal_mean, 3, tolerance = 0.1)
})

test_that("OU exact and euler methods both work", {
  o1 <- sim_ou(n_steps = 100, n_paths = 5, method = "exact")
  o2 <- sim_ou(n_steps = 100, n_paths = 5, method = "euler")
  expect_equal(o1$method, "exact")
  expect_equal(o2$method, "euler")
})

# -- Visualization ------------------------------------------------------------

test_that("plot_paths returns ggplot", {
  p <- sim_brownian(n_paths = 10)
  plt <- plot_paths(p)
  expect_s3_class(plt, "ggplot")
})

test_that("plot_paths rejects non-stoch_path", {
  expect_error(plot_paths(42), "stoch_path")
})

test_that("plot_distribution returns ggplot", {
  p <- sim_gbm(n_paths = 100)
  plt <- plot_distribution(p)
  expect_s3_class(plt, "ggplot")
})

test_that("plot_acf_paths returns ggplot", {
  p <- sim_ou(n_steps = 200, n_paths = 1)
  plt <- plot_acf_paths(p)
  expect_s3_class(plt, "ggplot")
})

test_that("plot_acf_paths validates path_idx", {
  p <- sim_brownian(n_paths = 2)
  expect_error(plot_acf_paths(p, path_idx = 5), "between 1 and 2")
})

# -- Summary ------------------------------------------------------------------

test_that("path_summary returns correct data frame", {
  p <- sim_brownian(n_paths = 50)
  s <- path_summary(p)
  expect_s3_class(s, "data.frame")
  expect_equal(ncol(s), 2L)
  expect_true("terminal_mean" %in% s$statistic)
  expect_true("terminal_kurtosis" %in% s$statistic)
  expect_equal(nrow(s), 14L)
})

# -- Monte Carlo --------------------------------------------------------------

test_that("mc_estimate returns convergence diagnostics", {
  h_pos <- function(vals) pmax(vals[nrow(vals), ], 0)
  mc <- mc_estimate(sim_brownian, h = h_pos, n_paths = 2000,
                    batch_size = 200, T_max = 1, n_steps = 100)
  expect_true(is.numeric(mc$estimate))
  expect_true(is.numeric(mc$se))
  expect_equal(length(mc$ci), 2L)
  expect_true(nrow(mc$convergence) > 0L)
  expect_true(mc$ci[1] < mc$ci[2])
})

# -- Variance Reduction -------------------------------------------------------

test_that("vr_control_variate reduces variance", {
  set.seed(42)
  h_call <- function(vals) pmax(vals[nrow(vals), ] - 100, 0)
  g_term <- function(vals) vals[nrow(vals), ]
  result <- vr_control_variate(sim_gbm, h = h_call, g = g_term,
    E_g = 100 * exp(0.05), n_paths = 3000,
    T_max = 1, n_steps = 252, mu = 0.05, sigma = 0.2, x0 = 100)
  expect_true(is.numeric(result$estimate))
  expect_true(result$reduction_factor > 0)
  expect_true(abs(result$correlation) > 0.3)  # should be highly correlated
})

# -- Compare Methods ----------------------------------------------------------

test_that("compare_methods returns comparison table", {
  comp <- compare_methods(sim_ou, methods = c("exact", "euler"),
                          n_paths = 100, n_reps = 3,
                          T_max = 10, n_steps = 500,
                          theta = 2, mu = 1, sigma = 0.5, x0 = 0)
  expect_s3_class(comp, "data.frame")
  expect_equal(nrow(comp), 2L)
  expect_true(all(c("method", "mean_terminal", "time_seconds") %in%
                    names(comp)))
})
