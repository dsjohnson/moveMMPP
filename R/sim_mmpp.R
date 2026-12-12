#' @title Simulate a Markov Modulated Poisson Process
#' @description Simulates animals moving among cells according to \code{Q} and being sighted
#'   according to \code{L} (last of three simulation steps, see \code{\link{make_sim_dm}}).
#'   \code{Q} and \code{L} are rates per \code{time_unit} (per day by default), and
#'   \code{max_time} and \code{period_breaks} are in that unit too.
#' @param n Number of animals (independent simulations).
#' @param max_time Maximum simulation duration, in \code{time_unit}.
#' @param min_obs Stop early once at least \code{min_obs} detections have occurred (set to
#'   \code{Inf} to simulate for the full \code{max_time}).
#' @param Q A movement rate matrix (sparse \code{Matrix} or dense matrix), or a list of rate
#'   matrices (one per period) for time-inhomogeneous simulation.
#' @param L A detection rate vector of length \code{ns}, or an \code{ns x np} matrix (one
#'   column per period) for time-inhomogeneous simulation.
#' @param start_loc Starting cell, as a row index \code{1..ns} of \code{Q} (a \code{cellx}
#'   value, not a raster cell number). If \code{NULL}, sampled from the
#'   limiting distribution implied by \code{Q} (period 1 if time-varying).
#' @param period_breaks Optional numeric vector of period transition times (in \code{time_unit}, length
#'   \code{np - 1}, strictly inside \code{(0, max_time)}) when simulating time-inhomogeneous
#'   models. Defaults to equal-length periods over \code{[0, max_time]}.
#' @param start_time Origin \code{POSIXct} timestamp for simulated observations. Defaults to
#'   \code{Sys.time()}.
#' @param time_unit The time unit of the rates in \code{Q} and \code{L} and of \code{max_time}
#'   and \code{period_breaks}: one of \code{"secs"}, \code{"mins"}, \code{"hours"},
#'   \code{"days"} (default) or \code{"weeks"}. For example, with \code{time_unit = "hours"} a
#'   detection rate of \code{0.5} means one sighting every two hours on average, and
#'   \code{max_time = 48} simulates two days. The unit is stored as the \code{"time_unit"}
#'   attribute of \code{obs}, and \code{\link{process_data}} uses it when its own
#'   \code{time_unit} is not given, so a model fitted to the simulated data estimates rates in
#'   the same unit as \code{Q} and \code{L}.
#' @return A list of two data frames:
#'   \describe{
#'     \item{\code{obs}}{the sightings, with columns \code{id} (animal 1, ..., \code{n}),
#'       \code{timestamp} (\code{POSIXct}) and \code{cell} (row index of \code{Q}), ready for
#'       \code{process_data(sim$obs, cell_name = "cell")}. If the design data came from a masked
#'       raster or from \code{sf} polygons, first convert \code{cell} to cell numbers or ids with
#'       \code{ddl$q_r$cell[sim$obs$cell]} (for static \code{q_r}). Its \code{"time_unit"}
#'       attribute records \code{time_unit}.}
#'     \item{\code{path}}{the true track: \code{id}, the \code{timestamp} of the start and of each
#'       move, and \code{loc}, the cell entered (row index of \code{Q}).}
#'   }
#' @seealso \code{\link{make_sim_dm}}, \code{\link{make_sim_par}}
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
  start_time = Sys.time(),
  time_unit = "days"
) {
  time_unit <- check_time_unit(time_unit)
  unit_secs <- secs_per_unit(time_unit)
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
    sim <- sim_mmpp_1(max_time, min_obs, prep_Q, L_mat, bounds, start_loc, ud, start_time,
                      unit_secs)
    if (nrow(sim$obs) > 0L) obs_list[[i]] <- cbind(id = i, sim$obs)
    path_list[[i]] <- cbind(id = i, sim$path)
  }
  obs_df <- do.call(rbind, obs_list)
  path_df <- do.call(rbind, path_list)
  if (!is.null(obs_df)) rownames(obs_df) <- NULL
  if (!is.null(path_df)) rownames(path_df) <- NULL
  if (!is.null(obs_df)) attr(obs_df, "time_unit") <- time_unit
  if (!is.null(path_df)) attr(path_df, "time_unit") <- time_unit
  list(obs = obs_df, path = path_df)
}

#' @noRd
# unit_secs: seconds per time unit, used to turn simulated times into timestamps.
sim_mmpp_1 <- function(max_time, min_obs, prep_Q, L_mat, bounds, start_loc, ud, start_time,
                       unit_secs = 86400) {
  ns <- nrow(L_mat)
  np <- length(prep_Q)
  cur_loc <- if (is.null(start_loc)) sample.int(ns, 1L, prob = ud) else as.integer(start_loc)
  cur_time <- 0
  cur_per <- 1L

  # Preallocated buffers, doubled when full: appending with c() copies the whole vector at
  # every move, which made long tracks (many moves) quadratic in the number of moves.
  n_path <- 1L
  path_t <- numeric(1024L)
  path_loc <- integer(1024L)
  path_t[1L] <- cur_time
  path_loc[1L] <- cur_loc
  n_obs <- 0L
  obs_t <- numeric(64L)
  obs_c <- integer(64L)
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
        need <- n_obs + num_det
        if (need > length(obs_t)) {
          new_len <- max(2L * length(obs_t), need)
          obs_t <- c(obs_t, numeric(new_len - length(obs_t)))
          obs_c <- c(obs_c, integer(new_len - length(obs_c)))
        }
        idx <- (n_obs + 1L):need
        obs_t[idx] <- sort(stats::runif(num_det, cur_time, t_end))
        obs_c[idx] <- cur_loc
        n_obs <- need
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
      n_path <- n_path + 1L
      if (n_path > length(path_t)) {
        path_t <- c(path_t, numeric(length(path_t)))
        path_loc <- c(path_loc, integer(length(path_loc)))
      }
      path_t[n_path] <- cur_time
      path_loc[n_path] <- cur_loc
    }
  }

  obs_t <- obs_t[seq_len(n_obs)]
  obs_c <- obs_c[seq_len(n_obs)]
  path_t <- path_t[seq_len(n_path)]
  path_loc <- path_loc[seq_len(n_path)]
  obs_df <- data.frame(timestamp = start_time + obs_t * unit_secs, cell = obs_c)
  path_df <- data.frame(timestamp = start_time + path_t * unit_secs, loc = path_loc)
  list(obs = obs_df, path = path_df)
}
