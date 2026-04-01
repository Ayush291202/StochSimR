# ============================================================================
# Parallel Simulation via future framework
# ============================================================================

#' Parallel Simulation of Stochastic Processes
#'
#' Distributes path simulation across multiple cores using the
#' \pkg{future} framework for cross-platform parallelism.
#'
#' @param sim_fn Any StochSimR simulation function.
#' @param n_paths Positive integer. Total number of paths to simulate.
#' @param n_workers Positive integer. Number of parallel workers. Default
#'   \code{NULL} uses \code{parallel::detectCores() - 1} (at least 1).
#' @param chunk_size Positive integer. Number of paths per chunk. Default
#'   \code{NULL} splits evenly across workers.
#' @param seed Integer. Base random seed for reproducibility. Worker \code{i}
#'   receives seed \code{seed + i}.
#' @param ... Additional arguments passed to \code{sim_fn}.
#'
#' @return A \code{\link{new_stoch_path}} object combining all paths.
#'
#' @details
#' The function temporarily sets \code{future::plan(multisession)} for
#' parallel execution and restores the previous plan on exit. Each chunk
#' is simulated independently with a deterministic seed derived from
#' \code{seed}.
#'
#' @examples
#' \donttest{
#' paths <- sim_parallel(sim_gbm, n_paths = 1000, n_workers = 2,
#'   T_max = 1, n_steps = 252, mu = 0.05, sigma = 0.2, x0 = 100)
#' plot_paths(paths)
#' }
#'
#' @export
sim_parallel <- function(sim_fn, n_paths = 1000L, n_workers = NULL,
                         chunk_size = NULL, seed = 42L, ...) {
  .validate_n_paths(n_paths)
  n_paths <- as.integer(n_paths)

  if (is.null(n_workers)) {
    n_workers <- max(1L, parallel::detectCores() - 1L)
  }
  n_workers <- as.integer(max(1L, min(n_workers, n_paths)))

  if (is.null(chunk_size)) {
    chunk_size <- ceiling(n_paths / n_workers)
  }
  chunk_size <- as.integer(max(1L, chunk_size))

  n_chunks <- ceiling(n_paths / chunk_size)
  paths_per_chunk <- rep(chunk_size, n_chunks)
  remainder <- n_paths - chunk_size * (n_chunks - 1L)
  if (remainder > 0L) paths_per_chunk[n_chunks] <- remainder

  args <- list(...)
  seed <- as.integer(seed)

  # Save and restore future plan
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = n_workers)

  results <- future.apply::future_lapply(seq_len(n_chunks), function(i) {
    set.seed(seed + i)
    chunk_args <- args
    chunk_args$n_paths <- paths_per_chunk[i]
    do.call(sim_fn, chunk_args)
  }, future.seed = TRUE)

  # Combine all path matrices
  all_values <- do.call(cbind, lapply(results, function(r) r$values))
  times <- results[[1L]]$times

  new_stoch_path(
    times   = times,
    values  = all_values,
    process = results[[1L]]$process,
    method  = paste0(results[[1L]]$method, " (parallel, ",
                     n_workers, " workers)"),
    params  = results[[1L]]$params
  )
}
