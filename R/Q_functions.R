#' @title Get movement rate matrix from fitted moveMMPP object
#' @description Returns the estimated rate matrix \eqn{Q} of the movement process: entry
#'   \eqn{(i, j)} is the rate (per \code{time_unit} of \code{\link{process_data}}) of moving from
#'   cell \eqn{i} to neighboring cell \eqn{j}, and the diagonal is minus the total rate of leaving
#'   cell \eqn{i}. Rows and columns are in \code{cellx} order; \code{fit$data_list$cell_map}
#'   gives the matching cell numbers or ids.
#' @param fit A moveMMPP fitted model object from \code{\link{fit_mmpp}}.
#' @param period Period number (see \code{\link{get_periods}}) when movement covariates are
#'   time-varying; ignored otherwise. Defaults to \code{1L}.
#' @param clip Logical. Apply model \code{clip} (if any)? Defaults to \code{TRUE}.
#' @param sparse Logical. Should the matrix be returned in sparse format from the
#'   \code{Matrix} package? Defaults to \code{TRUE}.
#' @return An \code{ns x ns} matrix (\code{ns} = number of cells): a sparse \code{dgCMatrix} if
#'   \code{sparse = TRUE}, otherwise a base matrix.
#' @seealso \code{\link{get_lim_ud}}, \code{\link{fit_mmpp}}
#' @author Devin S. Johnson
#' @export
get_Q <- function(fit, period = 1L, clip = TRUE, sparse = TRUE) {
  dl <- fit$data_list
  ns <- dl$ns
  E <- ncol(dl$from_to)
  p_idx <- if (dl$np_q == 1L) 1L else as.integer(period)
  if (p_idx < 1L || p_idx > dl$np_q) stop("'period' out of range [1, ", dl$np_q, "].")

  lp <- extract_linpreds(fit$par, dl)
  r_rows <- if (length(lp$Xb_q_r) == ns) seq_len(ns) else (p_idx - 1L) * ns + seq_len(ns)
  m_rows <- if (length(lp$Xb_q_m) == E) seq_len(E) else (p_idx - 1L) * E + seq_len(E)

  Q <- build_Q_sparse(
    dl$from_to, lp$Xb_q_r[r_rows], lp$Xb_q_m[m_rows], ns,
    link_r = link_code(dl$link_r), a_r = dl$a_r, l_r = dl$l_r, u_r = dl$u_r,
    link_m = link_code(dl$link_m), a_m = dl$a_m,
    struc = struc_code(dl$struc), norm = dl$norm,
    clip = if (isTRUE(clip)) dl$clip else 0
  )
  if (!sparse) Q <- as.matrix(Q)
  Q
}

#' @noRd
# ns x np_l matrix of detection rates for parameter vector 'par'.
get_L <- function(par, data_list) {
  dl <- data_list
  build_L_mat(
    dl$period_l, dl$cell_l, dl$fix_l, extract_linpreds(par, dl)$Xb_l, dl$ns, dl$np_l,
    link_l = link_code(dl$link_l), a_l = dl$a_l, l_l = dl$l_l, u_l = dl$u_l
  )
}

#' @title Get the limiting utilization distribution of the CTMC movement process
#' @description The limiting (long-run) utilization distribution (UD) is the proportion of time
#'   an animal would spend in each cell in the long run if the movement rates of the chosen period
#'   applied indefinitely.
#' @param fit A moveMMPP fitted model object from \code{\link{fit_mmpp}}.
#' @param Q Optional rate matrix (used directly if \code{fit} is \code{NULL}).
#' @param period Period number (see \code{\link{get_periods}}) when movement covariates are
#'   time-varying; ignored otherwise. Defaults to \code{1L}.
#' @param hpd Optional vector of probabilities for highest-probability-density columns (e.g.
#'   \code{c(0.5, 0.95)}). Column \code{hpd_95}, say, holds the UD value of the cells in the
#'   smallest set of cells containing 95% of the UD, and \code{NA} for the other cells.
#' @param clip Logical. Apply model \code{clip} (if any)? Defaults to \code{TRUE}.
#' @param method \code{"lu"} (sparse solve of the deflated balance equations; see Details)
#'   or \code{"closed"} (default for reversible \code{struc = "logistic"} models).
#' @details For \code{method = "lu"} the stationary distribution \eqn{\pi Q = 0} is computed
#'   by fixing \eqn{\pi_k = 1} for the state \eqn{k} with the largest exit rate and solving the
#'   remaining \eqn{(n-1) \times (n-1)} sparse system, which is non-singular for an
#'   irreducible \eqn{Q}, then normalising.
#' @return With \code{fit}: a data frame of class \code{"mmpp_ud"} with one row per cell and
#'   columns \code{cell}, \code{cellx}, the cell coordinates \code{x}, \code{y} (raster
#'   \code{cell_data}), \code{ud} (sums to 1) and any \code{hpd_*} columns; \code{plot()} maps
#'   it. With only \code{Q}: a numeric vector of UD values in the row order of \code{Q}.
#' @seealso \code{\link{get_Q}}, \code{\link{plot.mmpp_ud}}
#' @author Devin S. Johnson
#' @importFrom Matrix diag solve t
#' @export
get_lim_ud <- function(
  fit = NULL,
  Q = NULL,
  period = 1L,
  hpd = NULL,
  clip = TRUE,
  method = NULL
) {
  if (is.null(fit) && is.null(Q)) {
    stop("Either 'fit' or 'Q' must be provided.")
  }

  if (is.null(method)) {
    method <- if (!is.null(fit) && ud_closed_ok(fit$data_list)) "closed" else "lu"
  }

  if (method == "closed") {
    if (is.null(fit) || !ud_closed_ok(fit$data_list)) {
      stop("method = 'closed' requires a fit with struc = 'logistic' and symmetric neighborhoods.")
    }
    ud <- lim_ud_logistic(fit$par, fit$data_list, period = period, clip = clip)$ud
    return(lim_ud_finish(ud, fit, hpd))
  }

  if (method != "lu") stop("'method' must be 'lu' or 'closed'.")

  Q_mat <- if (!is.null(Q)) Q else get_Q(fit, period = period, clip = clip)
  ud <- ctmcCore::stat_dist_deflate(Q_mat)

  if (is.null(fit)) return(ud)
  lim_ud_finish(ud, fit, hpd)
}

#' @noRd
lim_ud_finish <- function(ud, fit, hpd) {
  ctmcCore::ud_table(ud, fit$data_list$cell_map, hpd, class = "mmpp_ud")
}
