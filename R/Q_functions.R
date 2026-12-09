#' @title Get movement transition matrix from fitted moveMMPP object
#' @param fit A moveMMPP fitted model object from \code{\link{fit_mmpp}}.
#' @param period Period index (1-based) when movement covariates are time-varying. Defaults
#'   to \code{1L}.
#' @param clip Logical. Apply model \code{clip} (if any)? Defaults to \code{TRUE}.
#' @param sparse Logical. Should the matrix be returned in sparse format from the
#'   \code{Matrix} package? Defaults to \code{TRUE}.
#' @author Devin S. Johnson
#' @export
get_Q <- function(fit, period = 1L, clip = TRUE, sparse = TRUE) {
  par <- fit$par
  dl <- fit$data_list
  par_map <- dl$par_map
  ns <- dl$ns
  E <- length(dl$from)
  np_q <- if (!is.null(dl$np_q)) dl$np_q else 1L
  p_idx <- if (np_q == 1L) 1L else as.integer(period)
  if (p_idx < 1L || p_idx > np_q) stop("'period' out of range [1, ", np_q, "].")

  beta_q_r <- par[par_map$beta_q_r]
  beta_q_m <- if (!is.null(par_map$beta_q_m)) par[par_map$beta_q_m] else numeric(0L)

  r_rows <- if (nrow(dl$X_q_r) == ns) seq_len(ns) else (p_idx - 1L) * ns + seq_len(ns)
  Xb_q_r <- as.vector(dl$X_q_r[r_rows, , drop = FALSE] %*% beta_q_r)

  if (length(beta_q_m)) {
    m_rows <- if (nrow(dl$X_q_m) == E) seq_len(E) else (p_idx - 1L) * E + seq_len(E)
    Xb_q_m <- as.vector(dl$X_q_m[m_rows, , drop = FALSE] %*% beta_q_m)
  } else {
    Xb_q_m <- rep(0, E)
  }

  from_to <- get_from_to(dl)
  clip_v <- if (isTRUE(clip) && !is.null(dl$clip)) as.numeric(dl$clip) else 0
  l_r <- if (!is.null(dl$l_r)) dl$l_r else 0
  u_r <- if (!is.null(dl$u_r)) dl$u_r else 0

  if (dl$struc %in% c("mult", "logistic")) {
    Q <- load_Q_mult(
      from_to,
      Xb_q_r,
      Xb_q_m,
      ns,
      link_r = link_code(dl$link_r),
      link_m = link_code(dl$link_m),
      a_r = dl$a_r,
      a_m = dl$a_m,
      norm = isTRUE(dl$norm),
      l_r = l_r,
      u_r = u_r,
      clip = clip_v
    )
  } else {
    Q <- load_Q_add(
      from_to,
      Xb_q_r,
      Xb_q_m,
      ns,
      link_r = link_code(dl$link_r),
      link_m = link_code(dl$link_m),
      a_r = dl$a_r,
      a_m = dl$a_m,
      l_r = l_r,
      u_r = u_r,
      clip = clip_v
    )
  }
  if (!sparse) Q <- as.matrix(Q)
  Q
}

#' @title Get the limiting utilization distribution of the CTMC movement process
#' @param fit A moveMMPP fitted model object from \code{\link{fit_mmpp}}.
#' @param Q Optional rate matrix (used directly if \code{fit} is \code{NULL}).
#' @param period Period index (1-based) when movement covariates are time-varying. Defaults
#'   to \code{1L}.
#' @param hpd Optional vector of probabilities for highest-probability-density columns (e.g.
#'   \code{c(0.5, 0.95)}).
#' @param clip Logical. Apply model \code{clip} (if any)? Defaults to \code{TRUE}.
#' @param method Eigen/nullspace method: \code{"lu"} (sparse solve of the deflated balance equations), \code{"arpack"}, or \code{"closed"}
#'   (default for reversible \code{struc = "logistic"} models).
#' @param ... Extra arguments passed to \code{\link[rARPACK]{eigs}}.
#' @author Devin S. Johnson
#' @export
#' @importFrom Matrix t lu expand Matrix solve
#' @importFrom stats median
#' @importFrom rARPACK eigs
get_lim_ud <- function(
  fit = NULL,
  Q = NULL,
  period = 1L,
  hpd = NULL,
  clip = TRUE,
  method = NULL,
  ...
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

  Q_mat <- if (!is.null(Q)) Q else get_Q(fit, period = period, clip = clip)
  tQ <- Matrix::t(Q_mat)

  if (method %in% c("lu", "deflate")) {
    # t(Q) is singular, so an LU of it relies on the zero pivot landing in the
    # last column; with sparse fill-reducing orderings that is not guaranteed and
    # Matrix::lu() can stop with "near-singular A". Instead fix ud[k] = 1 for one
    # state k and solve the remaining (ns-1) x (ns-1) system, which is
    # non-singular for an irreducible Q (a nonsingular M-matrix), keeps the sparsity
    # of Q (no dense row), then normalise. k = state with largest exit rate.
    n <- nrow(tQ)
    tQ <- methods::as(tQ, "CsparseMatrix")
    k <- which.max(abs(Matrix::diag(tQ)))
    x <- as.numeric(Matrix::solve(tQ[-k, -k, drop = FALSE], -as.numeric(tQ[-k, k])))
    ud <- numeric(n)
    ud[-k] <- x
    ud[k] <- 1
  } else if (method == "arpack") {
    ud <- rARPACK::eigs(tQ, 3, "LM", sigma = 0, ...)$vectors[, 1]
    ud <- Re(ud) * sign(stats::median(Re(ud)))
  } else {
    stop("Unknown method for calculation! Should be 'lu', 'arpack', or 'closed'.")
  }

  ud <- ud / sum(ud)
  ud <- pmax(0, ud)
  ud <- ud / sum(ud)

  if (is.null(fit)) return(ud)
  lim_ud_finish(ud, fit, hpd)
}

#' @noRd
lim_ud_finish <- function(ud, fit, hpd) {
  ud <- cbind(fit$data_list$cell_map, ud = ud)
  if (!is.null(hpd)) {
    hpd <- round(hpd * 100, 0)
    ud <- ud[order(ud$ud, decreasing = TRUE), ]
    val <- cumsum(ud$ud)
    hpd_df <- NULL
    for (i in seq_along(hpd)) {
      col_i <- ud$ud
      col_i[val > hpd[i] / 100] <- NA
      hpd_df <- cbind(hpd_df, col_i)
    }
    colnames(hpd_df) <- paste0("hpd_", hpd)
    ud <- cbind(ud, hpd_df)
    ud <- ud[order(ud$cellx), ]
  }
  rownames(ud) <- NULL
  class(ud) <- c("mmpp_ud", "data.frame")
  ud
}
