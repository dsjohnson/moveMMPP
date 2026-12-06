#' @title Simulate a Markov Modulated Poisson Process
#' @param n Number of independent simulations.
#' @param max_time Maximum simulation duration (in days).
#' @param min_obs Stop early once at least \code{min_obs} detections have occurred (set to
#'   \code{Inf} to simulate for the full \code{max_time}).
#' @param Q A movement rate matrix (sparse \code{Matrix} or dense matrix), or a list of rate
#'   matrices (one per period) for time-inhomogeneous simulation.
#' @param L A detection rate vector of length \code{ns}, or an \code{ns x np} matrix (one
#'   column per period) for time-inhomogeneous simulation.
#' @param start_loc Starting cell index (\code{1..ns}). If \code{NULL}, sampled from the
#'   limiting distribution implied by \code{Q} (period 1 if time-varying).
#' @param period_breaks Optional numeric vector of period transition times (in days, length
#'   \code{np - 1}, strictly inside \code{(0, max_time)}) when simulating time-inhomogeneous
#'   models. Defaults to equal-length periods over \code{[0, max_time]}.
#' @param start_time Origin \code{POSIXct} timestamp for simulated observations. Defaults to
#'   \code{Sys.time()}.
#' @importFrom Matrix diag
#' @importFrom methods as
#' @importFrom stats rexp rpois runif
#' @author Devin S. Johnson, Brett T. McClintock
#' @export
sim_mmpp <- function(
  n = 1,
  max_time,
  min_obs = Inf,
  Q,
  L,
  start_loc = NULL,
  period_breaks = NULL,
  start_time = Sys.time()
) {
  Q_list <- if (is.list(Q)) Q else list(Q)
  L_mat <- if (is.matrix(L)) L else matrix(as.numeric(L), ncol = 1L)
  np <- max(length(Q_list), ncol(L_mat))
  if (length(Q_list) == 1L && np > 1L) Q_list <- rep(Q_list, np)
  if (ncol(L_mat) == 1L && np > 1L) L_mat <- L_mat[, rep(1L, np), drop = FALSE]

  # Pre-extract sparse neighbor lists per period (zero dense ns x ns allocations!)
  prep_Q <- lapply(Q_list, \(Qp) {
    exp_rate <- -as.numeric(Matrix::diag(Qp))
    Qm <- methods::as(Qp, "dgCMatrix")
    Qt <- Matrix::t(Qm)
    p_ptr <- Qt@p
    j_idx <- Qt@i + 1L
    x_val <- Qt@x
    list(exp_rate = exp_rate, p = p_ptr, j = j_idx, x = x_val)
  })

  if (is.null(start_loc)) {
    ud <- get_lim_ud(Q = Q_list[[1L]])
  } else {
    ud <- NULL
  }

  if (np > 1L) {
    if (is.null(period_breaks)) {
      period_breaks <- seq(0, max_time, length.out = np + 1L)[-c(1L, np + 1L)]
    }
    bounds <- c(period_breaks, max_time)
  } else {
    bounds <- max_time
  }

  obs_list <- vector("list", n)
  path_list <- vector("list", n)
  for (i in seq_len(n)) {
    sim <- sim_mmpp_1(max_time, min_obs, prep_Q, L_mat, bounds, start_loc, ud, start_time)
    if (nrow(sim$obs) > 0L) obs_list[[i]] <- cbind(id = i, sim$obs)
    path_list[[i]] <- cbind(id = i, sim$path)
  }
  obs_df <- do.call(rbind, obs_list)
  path_df <- do.call(rbind, path_list)
  if (!is.null(obs_df)) rownames(obs_df) <- NULL
  if (!is.null(path_df)) rownames(path_df) <- NULL
  list(obs = obs_df, path = path_df)
}

#' @noRd
sim_mmpp_1 <- function(max_time, min_obs, prep_Q, L_mat, bounds, start_loc, ud, start_time) {
  ns <- nrow(L_mat)
  np <- length(prep_Q)
  cur_loc <- if (is.null(start_loc)) sample.int(ns, 1L, prob = ud) else as.integer(start_loc)
  cur_time <- 0
  cur_per <- 1L

  path_t <- cur_time
  path_loc <- cur_loc
  obs_t <- numeric(0L)
  obs_c <- integer(0L)
  total_obs <- 0L

  while (cur_time < max_time && total_obs < min_obs) {
    pq <- prep_Q[[cur_per]]
    rate <- pq$exp_rate[cur_loc]
    dt_move <- if (rate > 0) stats::rexp(1L, rate = rate) else Inf
    next_bound <- bounds[cur_per]
    t_end <- min(cur_time + dt_move, next_bound, max_time)
    dt_stay <- t_end - cur_time

    lam_cur <- L_mat[cur_loc, cur_per]
    if (lam_cur > 0 && dt_stay > 0) {
      num_det <- stats::rpois(1L, lam_cur * dt_stay)
      if (num_det > 0L) {
        obs_t <- c(obs_t, sort(stats::runif(num_det, cur_time, t_end)))
        obs_c <- c(obs_c, rep.int(cur_loc, num_det))
        total_obs <- total_obs + num_det
      }
    }

    cur_time <- t_end
    if (cur_time >= max_time || total_obs >= min_obs) break

    if (cur_time >= next_bound && cur_per < np) {
      # Crossed period boundary before jumping (memoryless property of CTMC)
      cur_per <- cur_per + 1L
    } else {
      # Jumped to a neighbor from sparse row of Q
      k0 <- pq$p[cur_loc] + 1L
      k1 <- pq$p[cur_loc + 1L]
      nbrs <- pq$j[k0:k1]
      wts <- pq$x[k0:k1]
      keep <- nbrs != cur_loc & wts > 0
      nbrs <- nbrs[keep]
      wts <- wts[keep]
      cur_loc <- if (length(nbrs) == 1L) nbrs else nbrs[sample.int(length(nbrs), 1L, prob = wts)]
      path_t <- c(path_t, cur_time)
      path_loc <- c(path_loc, cur_loc)
    }
  }

  obs_df <- data.frame(timestamp = start_time + obs_t * 86400, cell = obs_c)
  path_df <- data.frame(timestamp = start_time + path_t * 86400, loc = path_loc)
  list(obs = obs_df, path = path_df)
}
