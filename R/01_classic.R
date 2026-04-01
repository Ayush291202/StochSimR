# ============================================================================
# Classic Stochastic Processes
# ============================================================================

#' Simulate a Poisson Process
#'
#' Generates sample paths of a homogeneous or inhomogeneous Poisson process.
#' Homogeneous processes use exact inter-arrival time simulation; inhomogeneous
#' processes use the Lewis--Shedler thinning algorithm.
#'
#' @param T_max Positive numeric. End time of the simulation.
#' @param lambda Rate parameter. Either a single positive number (homogeneous
#'   case) or a function of time \code{lambda(t)} returning the instantaneous
#'   rate (inhomogeneous case).
#' @param lambda_max Positive numeric. Upper bound on \code{lambda(t)}, required
#'   when \code{lambda} is a function.
#' @param n_paths Positive integer. Number of independent paths to simulate.
#' @param method Character string. One of \code{"auto"} (default),
#'   \code{"exact"}, or \code{"thinning"}. \code{"auto"} selects \code{"exact"}
#'   for homogeneous and \code{"thinning"} for inhomogeneous processes.
#'
#' @return A \code{\link{new_stoch_path}} object containing the counting
#'   process evaluated on a regular time grid.
#'
#' @details
#' For the homogeneous case with rate \eqn{\lambda}, inter-arrival times
#' are i.i.d. \eqn{\mathrm{Exp}(\lambda)}{Exp(lambda)}.
#'
#' For the inhomogeneous case with rate function \eqn{\lambda(t)}, the
#' Lewis--Shedler thinning algorithm generates candidates at rate
#' \code{lambda_max} and accepts each with probability
#' \eqn{\lambda(t) / \lambda_{\max}}{lambda(t) / lambda_max}.
#'
#' @references
#' Lewis, P. A. W. & Shedler, G. S. (1979). Simulation of nonhomogeneous
#' Poisson processes by thinning. \emph{Naval Research Logistics Quarterly},
#' 26(3), 403--413.
#'
#' @examples
#' # Homogeneous Poisson with rate 5
#' paths <- sim_poisson(T_max = 10, lambda = 5, n_paths = 20)
#' plot_paths(paths)
#'
#' # Inhomogeneous Poisson with sinusoidal rate
#' paths_ih <- sim_poisson(
#'   T_max = 10,
#'   lambda = function(t) 3 + 2 * sin(2 * pi * t / 5),
#'   lambda_max = 5,
#'   n_paths = 10
#' )
#' plot_paths(paths_ih)
#'
#' @export
sim_poisson <- function(T_max = 1, lambda = 1, lambda_max = NULL,
                        n_paths = 1L,
                        method = c("auto", "exact", "thinning")) {
  .validate_positive(T_max, "T_max")
  .validate_n_paths(n_paths)
  method <- match.arg(method)
  n_paths <- as.integer(n_paths)

  is_inhomogeneous <- is.function(lambda)

  if (is_inhomogeneous) {
    if (is.null(lambda_max)) {
      stop("'lambda_max' required for inhomogeneous Poisson (function lambda).",
           call. = FALSE)
    }
    .validate_positive(lambda_max, "lambda_max")
    if (method == "auto") method <- "thinning"
  } else {
    .validate_positive(lambda, "lambda")
    if (method == "auto") method <- "exact"
  }

  n_grid <- min(max(500L, as.integer(T_max * 100)), 10000L)
  grid <- seq(0, T_max, length.out = n_grid)
  values <- matrix(0, nrow = n_grid, ncol = n_paths)

  for (k in seq_len(n_paths)) {
    if (method == "exact" && !is_inhomogeneous) {
      arrivals <- numeric(0)
      t_curr <- 0
      repeat {
        dt <- rexp(1L, rate = lambda)
        t_curr <- t_curr + dt
        if (t_curr > T_max) break
        arrivals <- c(arrivals, t_curr)
      }
    } else {
      rate <- if (is_inhomogeneous) lambda_max else lambda
      arrivals <- numeric(0)
      t_curr <- 0
      repeat {
        dt <- rexp(1L, rate = rate)
        t_curr <- t_curr + dt
        if (t_curr > T_max) break
        if (is_inhomogeneous) {
          u <- runif(1L)
          if (u <= lambda(t_curr) / lambda_max) {
            arrivals <- c(arrivals, t_curr)
          }
        } else {
          arrivals <- c(arrivals, t_curr)
        }
      }
    }

    if (length(arrivals) > 0L) {
      values[, k] <- vapply(grid, function(t) sum(arrivals <= t),
                            numeric(1))
    }
  }

  params <- if (is_inhomogeneous) {
    list(lambda = "function", lambda_max = lambda_max, T_max = T_max)
  } else {
    list(lambda = lambda, T_max = T_max)
  }

  new_stoch_path(grid, values, process = "Poisson Process",
                 method = method, params = params)
}


#' Simulate Brownian Motion
#'
#' Generates sample paths of standard or drifted Brownian motion
#' (Wiener process).
#'
#' @param T_max Positive numeric. End time.
#' @param n_steps Positive integer. Number of time steps.
#' @param mu Numeric. Drift coefficient (default 0).
#' @param sigma Positive numeric. Volatility / diffusion coefficient
#'   (default 1).
#' @param x0 Numeric. Starting value (default 0).
#' @param n_paths Positive integer. Number of independent paths.
#' @param method Character. \code{"exact"} (default) uses cumulative normal
#'   increments; \code{"bridge"} uses Brownian bridge interpolation on a
#'   coarse skeleton.
#'
#' @return A \code{\link{new_stoch_path}} object.
#'
#' @details
#' With method \code{"exact"}, increments are drawn as
#' \eqn{X_{i+1} - X_i \sim N(\mu \Delta t,\; \sigma^2 \Delta t)}{
#' X[i+1] - X[i] ~ N(mu*dt, sigma^2*dt)}.
#'
#' With method \code{"bridge"}, a coarse skeleton is first simulated exactly,
#' then intermediate points are filled using the Brownian bridge conditional
#' distribution.
#'
#' @examples
#' paths <- sim_brownian(T_max = 1, n_steps = 1000, n_paths = 50)
#' plot_paths(paths, show_mean = TRUE, show_bands = TRUE)
#'
#' # Drifted Brownian motion
#' paths_drift <- sim_brownian(T_max = 2, n_steps = 500, mu = 1, sigma = 0.5,
#'                             n_paths = 30)
#' plot_paths(paths_drift)
#'
#' @export
sim_brownian <- function(T_max = 1, n_steps = 1000L, mu = 0, sigma = 1,
                         x0 = 0, n_paths = 1L,
                         method = c("exact", "bridge")) {
  .validate_positive(T_max, "T_max")
  .validate_positive(sigma, "sigma")
  .validate_n_paths(n_paths)
  method <- match.arg(method)
  n_steps <- as.integer(n_steps)
  n_paths <- as.integer(n_paths)

  dt <- T_max / n_steps
  times <- seq(0, T_max, length.out = n_steps + 1L)
  values <- matrix(x0, nrow = n_steps + 1L, ncol = n_paths)

  if (method == "exact") {
    for (k in seq_len(n_paths)) {
      dW <- rnorm(n_steps, mean = mu * dt, sd = sigma * sqrt(dt))
      values[, k] <- c(x0, x0 + cumsum(dW))
    }
  } else {
    # Brownian bridge: coarse skeleton then interpolate
    for (k in seq_len(n_paths)) {
      coarse_n <- min(64L, n_steps)
      coarse_dt <- T_max / coarse_n
      coarse_dW <- rnorm(coarse_n, mean = mu * coarse_dt,
                         sd = sigma * sqrt(coarse_dt))
      coarse_vals <- c(x0, x0 + cumsum(coarse_dW))
      coarse_times <- seq(0, T_max, length.out = coarse_n + 1L)

      vals <- numeric(n_steps + 1L)
      vals[1L] <- x0
      for (i in seq_len(coarse_n)) {
        t_start <- coarse_times[i]
        t_end   <- coarse_times[i + 1L]
        v_start <- coarse_vals[i]
        v_end   <- coarse_vals[i + 1L]
        idx <- which(times > t_start & times <= t_end)
        if (length(idx) == 0L) next
        for (j in seq_along(idx)) {
          t_j <- times[idx[j]]
          if (j == 1L) {
            t_prev <- t_start
            v_prev <- v_start
          } else {
            t_prev <- times[idx[j - 1L]]
            v_prev <- vals[idx[j - 1L]]
          }
          remaining <- t_end - t_prev
          if (remaining < .Machine$double.eps) {
            vals[idx[j]] <- v_end
          } else {
            frac <- (t_j - t_prev) / remaining
            bridge_mean <- v_prev + frac * (v_end - v_prev)
            bridge_var  <- sigma^2 * (t_j - t_prev) * (t_end - t_j) / remaining
            vals[idx[j]] <- rnorm(1L, mean = bridge_mean,
                                  sd = sqrt(max(bridge_var, 0)))
          }
        }
      }
      values[, k] <- vals
    }
  }

  new_stoch_path(times, values, process = "Brownian Motion",
                 method = method,
                 params = list(mu = mu, sigma = sigma, x0 = x0,
                               T_max = T_max))
}


#' Simulate a Discrete-Time Markov Chain
#'
#' Simulates sample paths from a discrete-time Markov chain with a given
#' transition probability matrix.
#'
#' @param P Numeric matrix. Transition probability matrix where \code{P[i, j]}
#'   is the probability of moving from state \code{i} to state \code{j}. Must
#'   be square with non-negative entries and rows summing to 1.
#' @param n_steps Positive integer. Number of transitions.
#' @param x0 Integer. Initial state (1-indexed). If \code{NULL} (default),
#'   sampled uniformly from all states.
#' @param n_paths Positive integer. Number of independent chains.
#' @param states Optional character vector of state names (length must equal
#'   \code{nrow(P)}).
#'
#' @return A \code{\link{new_stoch_path}} object with integer-valued paths.
#'
#' @details
#' At each step the next state is sampled from the categorical distribution
#' defined by the current row of \code{P}, using inverse-CDF sampling on
#' precomputed cumulative row probabilities.
#'
#' @examples
#' # Simple 3-state chain
#' P <- matrix(c(0.7, 0.2, 0.1,
#'               0.3, 0.4, 0.3,
#'               0.2, 0.3, 0.5), nrow = 3, byrow = TRUE)
#' paths <- sim_markov(P, n_steps = 200, n_paths = 10)
#' plot_paths(paths)
#'
#' # Check convergence to stationary distribution
#' long_chain <- sim_markov(P, n_steps = 10000, x0 = 1, n_paths = 1)
#' table(long_chain$values) / length(long_chain$values)
#'
#' @export
sim_markov <- function(P, n_steps = 100L, x0 = NULL, n_paths = 1L,
                       states = NULL) {
  .validate_prob_matrix(P)
  .validate_n_paths(n_paths)
  n_states <- nrow(P)
  n_steps <- as.integer(n_steps)
  n_paths <- as.integer(n_paths)

  if (is.null(x0)) {
    x0 <- sample.int(n_states, 1L)
  }
  if (x0 < 1L || x0 > n_states) {
    stop(sprintf("'x0' must be between 1 and %d.", n_states), call. = FALSE)
  }

  times  <- seq(0L, n_steps, by = 1L)
  values <- matrix(0L, nrow = n_steps + 1L, ncol = n_paths)

  cum_P <- t(apply(P, 1, cumsum))

  for (k in seq_len(n_paths)) {
    state <- x0
    values[1L, k] <- state
    for (i in seq_len(n_steps)) {
      u <- runif(1L)
      state <- which(cum_P[state, ] >= u)[1L]
      values[i + 1L, k] <- state
    }
  }

  params <- list(n_states = n_states, x0 = x0, n_steps = n_steps)
  if (!is.null(states)) params$state_names <- states

  new_stoch_path(times, values, process = "Markov Chain",
                 method = "exact", params = params)
}
