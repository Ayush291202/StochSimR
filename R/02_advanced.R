# ============================================================================
# Advanced Stochastic Processes
# ============================================================================

#' Simulate a Levy Process
#'
#' Simulates sample paths from a Levy process. Four families are supported:
#' alpha-stable, gamma subordinator, normal inverse Gaussian (NIG), and
#' variance-gamma.
#'
#' @param T_max Positive numeric. End time.
#' @param n_steps Positive integer. Number of time steps.
#' @param type Character. One of \code{"stable"}, \code{"gamma"}, \code{"nig"},
#'   or \code{"variance_gamma"}.
#' @param alpha Numeric in \eqn{(0, 2]}. Stability index for \code{"stable"}.
#' @param beta Numeric in \eqn{[-1, 1]}. Skewness for \code{"stable"}.
#' @param shape Positive numeric. Shape parameter for \code{"gamma"} and
#'   \code{"nig"}.
#' @param rate Positive numeric. Rate parameter for \code{"gamma"}.
#' @param theta Numeric. Drift for \code{"nig"} and \code{"variance_gamma"}.
#' @param sigma Positive numeric. Volatility for \code{"nig"} and
#'   \code{"variance_gamma"}.
#' @param nu Positive numeric. Variance rate for \code{"variance_gamma"}.
#' @param n_paths Positive integer. Number of paths.
#'
#' @return A \code{\link{new_stoch_path}} object.
#'
#' @details
#' \describe{
#'   \item{\code{"stable"}}{Uses the Chambers--Mallows--Stuck algorithm to
#'     generate alpha-stable increments.}
#'   \item{\code{"gamma"}}{Gamma subordinator with shape \code{shape * dt} and
#'     rate \code{rate} per increment.}
#'   \item{\code{"nig"}}{Normal inverse Gaussian: Brownian motion subordinated
#'     by an inverse Gaussian process.}
#'   \item{\code{"variance_gamma"}}{Brownian motion subordinated by a gamma
#'     process with drift \code{theta}.}
#' }
#'
#' @references
#' Chambers, J. M., Mallows, C. L. & Stuck, B. W. (1976). A method for
#' simulating stable random variables. \emph{Journal of the American
#' Statistical Association}, 71(354), 340--344.
#'
#' @examples
#' # Gamma subordinator (non-decreasing)
#' paths <- sim_levy(T_max = 5, n_steps = 500, type = "gamma",
#'                   shape = 2, rate = 1, n_paths = 20)
#' plot_paths(paths)
#'
#' # Variance-Gamma
#' paths_vg <- sim_levy(T_max = 1, n_steps = 500, type = "variance_gamma",
#'                      theta = -0.1, sigma = 0.3, nu = 0.5, n_paths = 15)
#' plot_paths(paths_vg)
#'
#' @export
sim_levy <- function(T_max = 1, n_steps = 500L,
                     type = c("stable", "gamma", "nig", "variance_gamma"),
                     alpha = 1.5, beta = 0,
                     shape = 1, rate = 1,
                     theta = 0, sigma = 1, nu = 0.5,
                     n_paths = 1L) {
  .validate_positive(T_max, "T_max")
  .validate_n_paths(n_paths)
  type <- match.arg(type)
  n_steps <- as.integer(n_steps)
  n_paths <- as.integer(n_paths)
  dt <- T_max / n_steps
  times <- seq(0, T_max, length.out = n_steps + 1L)
  values <- matrix(0, nrow = n_steps + 1L, ncol = n_paths)

  for (k in seq_len(n_paths)) {
    increments <- switch(type,
      "stable" = {
        .rstable(n_steps, alpha = alpha, beta = beta,
                 scale = dt^(1 / alpha))
      },
      "gamma" = {
        rgamma(n_steps, shape = shape * dt, rate = rate)
      },
      "nig" = {
        delta_t <- shape * dt
        ig <- .rinvgauss(n_steps, mu = delta_t, lambda = delta_t^2)
        rnorm(n_steps, mean = theta * ig, sd = sigma * sqrt(ig))
      },
      "variance_gamma" = {
        g <- rgamma(n_steps, shape = dt / nu, rate = 1 / nu)
        rnorm(n_steps, mean = theta * g, sd = sigma * sqrt(g))
      }
    )
    values[, k] <- c(0, cumsum(increments))
  }

  params <- switch(type,
    "stable"         = list(alpha = alpha, beta = beta),
    "gamma"          = list(shape = shape, rate = rate),
    "nig"            = list(shape = shape, theta = theta, sigma = sigma),
    "variance_gamma" = list(theta = theta, sigma = sigma, nu = nu)
  )
  params$T_max <- T_max
  params$type  <- type

  new_stoch_path(times, values,
                 process = paste0("Levy Process (", type, ")"),
                 method = "incremental", params = params)
}


# -- Chambers-Mallows-Stuck stable RNG (internal) ----------------------------

#' @noRd
.rstable <- function(n, alpha, beta, scale = 1) {
  if (alpha <= 0 || alpha > 2) {
    stop("'alpha' must be in (0, 2].", call. = FALSE)
  }
  if (abs(alpha - 2) < 1e-12) {
    return(rnorm(n, sd = scale * sqrt(2)))
  }

  U <- runif(n, -pi / 2, pi / 2)
  W <- rexp(n)

  if (abs(alpha - 1) < 1e-12) {
    X <- (2 / pi) * ((pi / 2 + beta * U) * tan(U) -
           beta * log((pi / 2 * W * cos(U)) / (pi / 2 + beta * U)))
  } else {
    theta0 <- atan(beta * tan(pi * alpha / 2)) / alpha
    S <- (1 + beta^2 * tan(pi * alpha / 2)^2)^(1 / (2 * alpha))
    B <- theta0
    X <- S * sin(alpha * (U + B)) / cos(U)^(1 / alpha) *
         (cos(U - alpha * (U + B)) / W)^((1 - alpha) / alpha)
  }
  X * scale
}


# -- Inverse Gaussian RNG (internal) -----------------------------------------

#' @noRd
.rinvgauss <- function(n, mu = 1, lambda = 1) {
  z <- rnorm(n)
  y <- z^2
  x <- mu + (mu^2 * y) / (2 * lambda) -
       (mu / (2 * lambda)) * sqrt(4 * mu * lambda * y + mu^2 * y^2)
  u <- runif(n)
  ifelse(u <= mu / (mu + x), x, mu^2 / x)
}


# ============================================================================
# Jump-Diffusion (Merton Model)
# ============================================================================

#' Simulate a Jump-Diffusion Process (Merton Model)
#'
#' Simulates paths from the Merton (1976) jump-diffusion model, which combines
#' geometric Brownian motion with compound Poisson jumps in log-price.
#'
#' @param T_max Positive numeric. End time.
#' @param n_steps Positive integer. Number of time steps.
#' @param mu Numeric. Drift of the diffusion component.
#' @param sigma Positive numeric. Volatility of the diffusion component.
#' @param lambda Non-negative numeric. Jump intensity (mean jumps per unit
#'   time).
#' @param mu_j Numeric. Mean of the log-jump size distribution.
#' @param sigma_j Positive numeric. Standard deviation of the log-jump size
#'   distribution.
#' @param x0 Positive numeric. Initial value (default 1).
#' @param n_paths Positive integer. Number of paths.
#' @param log_scale Logical. If \code{TRUE}, return log-prices instead of
#'   prices. Default \code{FALSE}.
#'
#' @return A \code{\link{new_stoch_path}} object. Values are prices (or
#'   log-prices if \code{log_scale = TRUE}).
#'
#' @details
#' The log-price dynamics are
#' \deqn{d\log S = (\mu - \tfrac{1}{2}\sigma^2 - \lambda k)\,dt +
#'   \sigma\,dW + J\,dN}
#' where \eqn{N} is a Poisson process with rate \eqn{\lambda}, jump sizes
#' \eqn{J \sim N(\mu_J, \sigma_J^2)}, and
#' \eqn{k = e^{\mu_J + \sigma_J^2/2} - 1} is the compensator.
#'
#' @references
#' Merton, R. C. (1976). Option pricing when underlying stock returns are
#' discontinuous. \emph{Journal of Financial Economics}, 3(1-2), 125--144.
#'
#' @examples
#' paths <- sim_jump_diffusion(
#'   T_max = 1, n_steps = 1000, mu = 0.05, sigma = 0.2,
#'   lambda = 3, mu_j = -0.02, sigma_j = 0.1, n_paths = 30
#' )
#' plot_paths(paths)
#'
#' @export
sim_jump_diffusion <- function(T_max = 1, n_steps = 1000L, mu = 0.05,
                               sigma = 0.2, lambda = 1, mu_j = 0,
                               sigma_j = 0.1, x0 = 1, n_paths = 1L,
                               log_scale = FALSE) {
  .validate_positive(T_max, "T_max")
  .validate_positive(sigma, "sigma")
  .validate_nonneg(lambda, "lambda")
  .validate_positive(sigma_j, "sigma_j")
  .validate_positive(x0, "x0")
  .validate_n_paths(n_paths)
  n_steps <- as.integer(n_steps)
  n_paths <- as.integer(n_paths)

  dt <- T_max / n_steps
  times <- seq(0, T_max, length.out = n_steps + 1L)
  values <- matrix(0, nrow = n_steps + 1L, ncol = n_paths)

  k_comp <- exp(mu_j + 0.5 * sigma_j^2) - 1

  for (p in seq_len(n_paths)) {
    log_x <- log(x0)
    path <- numeric(n_steps + 1L)
    path[1L] <- log_x

    for (i in seq_len(n_steps)) {
      dW <- rnorm(1L, sd = sqrt(dt))
      drift <- (mu - 0.5 * sigma^2 - lambda * k_comp) * dt
      diffusion <- sigma * dW

      n_jumps <- rpois(1L, lambda * dt)
      jump <- if (n_jumps > 0L) sum(rnorm(n_jumps, mu_j, sigma_j)) else 0

      log_x <- log_x + drift + diffusion + jump
      path[i + 1L] <- log_x
    }

    values[, p] <- if (log_scale) path else exp(path)
  }

  new_stoch_path(times, values, process = "Jump-Diffusion (Merton)",
                 method = "euler",
                 params = list(mu = mu, sigma = sigma, lambda = lambda,
                               mu_j = mu_j, sigma_j = sigma_j,
                               x0 = x0, T_max = T_max))
}


# ============================================================================
# Hawkes Process
# ============================================================================

#' Simulate a Hawkes (Self-Exciting) Process
#'
#' Simulates a univariate Hawkes process with exponential kernel
#' \eqn{\phi(t) = \alpha e^{-\beta t}}{phi(t) = alpha * exp(-beta * t)}
#' using Ogata's modified thinning algorithm.
#'
#' @param T_max Positive numeric. End time.
#' @param mu Positive numeric. Baseline intensity.
#' @param alpha Positive numeric. Excitation magnitude.
#' @param beta Positive numeric. Exponential decay rate. The process is
#'   stationary when \code{alpha < beta} (branching ratio < 1).
#' @param n_paths Positive integer. Number of independent paths.
#'
#' @return A \code{\link{new_stoch_path}} object (counting process on a
#'   regular grid).
#'
#' @details
#' The conditional intensity is
#' \deqn{\lambda^*(t) = \mu + \alpha \sum_{t_i < t} e^{-\beta(t - t_i)}.}
#' Simulation uses Ogata's thinning with an adaptive upper bound that is
#' updated after each event.
#'
#' @references
#' Ogata, Y. (1981). On Lewis' simulation method for point processes.
#' \emph{IEEE Transactions on Information Theory}, 27(1), 23--31.
#'
#' Hawkes, A. G. (1971). Spectra of some self-exciting and mutually exciting
#' point processes. \emph{Biometrika}, 58(1), 83--90.
#'
#' @examples
#' paths <- sim_hawkes(T_max = 50, mu = 0.5, alpha = 0.8, beta = 1.2,
#'                     n_paths = 10)
#' plot_paths(paths)
#'
#' @export
sim_hawkes <- function(T_max = 10, mu = 0.5, alpha = 0.8, beta = 1.0,
                       n_paths = 1L) {
  .validate_positive(T_max, "T_max")
  .validate_positive(mu, "mu")
  .validate_positive(alpha, "alpha")
  .validate_positive(beta, "beta")
  .validate_n_paths(n_paths)
  n_paths <- as.integer(n_paths)

  if (alpha >= beta) {
    warning("alpha >= beta: process is non-stationary (explosive regime).",
            call. = FALSE)
  }

  n_grid <- min(max(500L, as.integer(T_max * 50)), 10000L)
  grid <- seq(0, T_max, length.out = n_grid)
  values <- matrix(0, nrow = n_grid, ncol = n_paths)

  for (k in seq_len(n_paths)) {
    events <- numeric(0)
    t_curr <- 0
    lambda_bar <- mu

    repeat {
      lambda_bar <- max(lambda_bar, mu)
      dt <- rexp(1L, rate = lambda_bar)
      t_curr <- t_curr + dt
      if (t_curr > T_max) break

      # Compute exact intensity at candidate time
      if (length(events) > 0L) {
        intensity <- mu + alpha * sum(exp(-beta * (t_curr - events)))
      } else {
        intensity <- mu
      }

      u <- runif(1L)
      if (u <= intensity / lambda_bar) {
        events <- c(events, t_curr)
        lambda_bar <- intensity + alpha
      } else {
        lambda_bar <- intensity
      }
    }

    if (length(events) > 0L) {
      values[, k] <- vapply(grid, function(t) sum(events <= t), numeric(1))
    }
  }

  new_stoch_path(grid, values, process = "Hawkes Process",
                 method = "ogata_thinning",
                 params = list(mu = mu, alpha = alpha, beta = beta,
                               T_max = T_max,
                               branching_ratio = alpha / beta))
}


# ============================================================================
# Geometric Brownian Motion
# ============================================================================

#' Simulate Geometric Brownian Motion
#'
#' Simulates paths of the geometric Brownian motion (GBM, Black--Scholes
#' model). The exact method uses the log-normal distribution; the Euler
#' method uses Euler--Maruyama discretisation.
#'
#' @param T_max Positive numeric. End time.
#' @param n_steps Positive integer. Number of steps.
#' @param mu Numeric. Drift rate.
#' @param sigma Positive numeric. Volatility.
#' @param x0 Positive numeric. Initial value (default 100).
#' @param n_paths Positive integer. Number of paths.
#' @param method Character. \code{"exact"} (log-normal, default) or
#'   \code{"euler"} (Euler--Maruyama).
#'
#' @return A \code{\link{new_stoch_path}} object with positive values.
#'
#' @details
#' The SDE is \eqn{dS = \mu S\,dt + \sigma S\,dW}. With method
#' \code{"exact"}, the solution
#' \eqn{S_t = S_0 \exp\bigl((\mu - \sigma^2/2)t + \sigma W_t\bigr)}
#' is used directly.
#'
#' @examples
#' paths <- sim_gbm(T_max = 1, n_steps = 252, mu = 0.08, sigma = 0.25,
#'                  x0 = 100, n_paths = 50)
#' plot_paths(paths)
#' plot_distribution(paths)
#'
#' @export
sim_gbm <- function(T_max = 1, n_steps = 252L, mu = 0.05, sigma = 0.2,
                    x0 = 100, n_paths = 1L,
                    method = c("exact", "euler")) {
  .validate_positive(T_max, "T_max")
  .validate_positive(sigma, "sigma")
  .validate_positive(x0, "x0")
  .validate_n_paths(n_paths)
  method <- match.arg(method)
  n_steps <- as.integer(n_steps)
  n_paths <- as.integer(n_paths)

  dt <- T_max / n_steps
  times <- seq(0, T_max, length.out = n_steps + 1L)
  values <- matrix(x0, nrow = n_steps + 1L, ncol = n_paths)

  for (k in seq_len(n_paths)) {
    if (method == "exact") {
      dW <- rnorm(n_steps, sd = sqrt(dt))
      log_inc <- (mu - 0.5 * sigma^2) * dt + sigma * dW
      values[, k] <- x0 * c(1, exp(cumsum(log_inc)))
    } else {
      x <- x0
      for (i in seq_len(n_steps)) {
        dW <- rnorm(1L, sd = sqrt(dt))
        x <- x + mu * x * dt + sigma * x * dW
        values[i + 1L, k] <- x
      }
    }
  }

  new_stoch_path(times, values, process = "Geometric Brownian Motion",
                 method = method,
                 params = list(mu = mu, sigma = sigma, x0 = x0,
                               T_max = T_max))
}


# ============================================================================
# Ornstein-Uhlenbeck Process
# ============================================================================

#' Simulate an Ornstein--Uhlenbeck Process
#'
#' Simulates paths from a mean-reverting Ornstein--Uhlenbeck (OU) diffusion
#' \eqn{dX_t = \theta(\mu - X_t)\,dt + \sigma\,dW_t}.
#'
#' @param T_max Positive numeric. End time.
#' @param n_steps Positive integer. Number of steps.
#' @param theta Positive numeric. Speed of mean reversion.
#' @param mu Numeric. Long-run mean level.
#' @param sigma Positive numeric. Volatility.
#' @param x0 Numeric. Initial value.
#' @param n_paths Positive integer. Number of paths.
#' @param method Character. \code{"exact"} (transition density, default) or
#'   \code{"euler"} (Euler--Maruyama).
#'
#' @return A \code{\link{new_stoch_path}} object.
#'
#' @details
#' With method \code{"exact"}, the conditional distribution
#' \eqn{X_{t+\Delta t} | X_t} is Gaussian with known mean and variance,
#' yielding an exact (discretisation-error-free) simulation. The Euler
#' method introduces \eqn{O(\Delta t)} weak error.
#'
#' @examples
#' paths <- sim_ou(T_max = 10, n_steps = 1000, theta = 2, mu = 5,
#'                 sigma = 0.5, x0 = 0, n_paths = 30)
#' plot_paths(paths, show_mean = TRUE, show_bands = TRUE)
#'
#' @export
sim_ou <- function(T_max = 10, n_steps = 1000L, theta = 1, mu = 0,
                   sigma = 1, x0 = 0, n_paths = 1L,
                   method = c("exact", "euler")) {
  .validate_positive(T_max, "T_max")
  .validate_positive(theta, "theta")
  .validate_positive(sigma, "sigma")
  .validate_n_paths(n_paths)
  method <- match.arg(method)
  n_steps <- as.integer(n_steps)
  n_paths <- as.integer(n_paths)

  dt <- T_max / n_steps
  times <- seq(0, T_max, length.out = n_steps + 1L)
  values <- matrix(x0, nrow = n_steps + 1L, ncol = n_paths)

  for (k in seq_len(n_paths)) {
    x <- x0
    for (i in seq_len(n_steps)) {
      if (method == "exact") {
        e_decay <- exp(-theta * dt)
        cond_mean <- mu + (x - mu) * e_decay
        cond_var  <- sigma^2 / (2 * theta) * (1 - e_decay^2)
        x <- rnorm(1L, mean = cond_mean, sd = sqrt(cond_var))
      } else {
        dW <- rnorm(1L, sd = sqrt(dt))
        x <- x + theta * (mu - x) * dt + sigma * dW
      }
      values[i + 1L, k] <- x
    }
  }

  new_stoch_path(times, values, process = "Ornstein-Uhlenbeck",
                 method = method,
                 params = list(theta = theta, mu = mu, sigma = sigma,
                               x0 = x0, T_max = T_max))
}
