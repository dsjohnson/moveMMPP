#' @title Create Q and L matrices for MMPP simulation
#' @param sim_dm A list of design matrices resulting from \code{\link{make_sim_dm}}.
#' @param par A list corresponding to the coefficients for \code{beta_l}, \code{beta_q_r}, and
#'   (optionally) \code{beta_q_m}.
#' @export
make_sim_par <- function(sim_dm, par) {
  par_map <- sim_dm$par_map
  mp <- sim_dm$model_parameters

  if (length(par$beta_l) != length(par_map$beta_l)) stop("Length of beta_l vector is not correct!")
  if (length(par$beta_q_r) != length(par_map$beta_q_r)) {
    stop("Length of beta_q_r vector is not correct!")
  }
  if (length(par$beta_q_m) != length(par_map$beta_q_m)) {
    stop("Length of beta_q_m vector is not correct!")
  }

  from_to <- t(as.matrix(sim_dm$from_to)) - 1L
  ns <- sim_dm$ns
  np <- sim_dm$np
  E <- ncol(from_to)

  Xb_l <- as.vector(sim_dm$X_l %*% par$beta_l)
  Xb_q_r <- as.vector(sim_dm$X_q_r %*% par$beta_q_r)
  Xb_q_m <- if (length(par$beta_q_m)) as.vector(sim_dm$X_q_m %*% par$beta_q_m) else rep(0, E)

  build_Qp <- function(r_p, m_p) {
    build_Q_sparse(
      from_to, r_p, m_p, ns,
      link_r = link_code(mp$q_r$link), a_r = mp$q_r$a, l_r = mp$q_r$L, u_r = mp$q_r$U,
      link_m = link_code(mp$q_m$link), a_m = mp$q_m$a,
      struc = struc_code(mp$struc), norm = mp$norm, clip = mp$clip
    )
  }

  r_tv <- length(Xb_q_r) == ns * np && np > 1L
  m_tv <- length(Xb_q_m) == E * np && np > 1L
  if (r_tv || m_tv) {
    Q <- lapply(seq_len(np), \(p) {
      rp <- if (r_tv) Xb_q_r[(p - 1L) * ns + seq_len(ns)] else Xb_q_r
      mp_v <- if (m_tv) Xb_q_m[(p - 1L) * E + seq_len(E)] else Xb_q_m
      build_Qp(rp, mp_v)
    })
  } else {
    Q <- build_Qp(Xb_q_r, Xb_q_m)
  }

  L <- build_L_mat(
    as.integer(sim_dm$period_l - 1L), as.integer(sim_dm$cell_l - 1L), sim_dm$fix_l, Xb_l, ns, np,
    link_l = link_code(mp$lambda$link), a_l = mp$lambda$a, l_l = mp$lambda$L, u_l = mp$lambda$U
  )

  list(Q = Q, L = L)
}
