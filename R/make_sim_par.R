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
  ns <- if (!is.null(sim_dm$ns)) sim_dm$ns else nrow(sim_dm$X_l)
  np <- if (!is.null(sim_dm$np)) sim_dm$np else 1L
  E <- ncol(from_to)

  Xb_l <- as.vector(sim_dm$X_l %*% par$beta_l)
  Xb_q_r <- as.vector(sim_dm$X_q_r %*% par$beta_q_r)
  Xb_q_m <- if (length(par$beta_q_m)) as.vector(sim_dm$X_q_m %*% par$beta_q_m) else rep(0, E)

  link_l <- mp$lambda$link
  a_l <- mp$lambda$a
  l_l <- if (!is.null(mp$lambda$L)) mp$lambda$L else 0
  u_l <- if (!is.null(mp$lambda$U)) mp$lambda$U else 0

  link_r <- mp$q_r$link
  a_r <- mp$q_r$a
  l_r <- if (!is.null(mp$q_r$L)) mp$q_r$L else 0
  u_r <- if (!is.null(mp$q_r$U)) mp$q_r$U else 0

  link_m <- if (identical(mp$struc, "logistic")) "logistic" else mp$q_m$link
  a_m <- mp$q_m$a
  norm <- isTRUE(mp$norm)
  clip <- if (!is.null(mp$clip)) mp$clip else 0

  build_Qp <- function(r_p, m_p) {
    if (mp$struc %in% c("mult", "logistic")) {
      load_Q_mult(
        from_to, r_p, m_p, ns,
        link_r = link_code(link_r),
        link_m = link_code(link_m),
        a_r = a_r, a_m = a_m, norm = norm,
        l_r = l_r, u_r = u_r, clip = clip
      )
    } else {
      load_Q_add(
        from_to, r_p, m_p, ns,
        link_r = link_code(link_r),
        link_m = link_code(link_m),
        a_r = a_r, a_m = a_m,
        l_r = l_r, u_r = u_r, clip = clip
      )
    }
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

  per_l <- if (!is.null(sim_dm$period_l)) sim_dm$period_l - 1L else rep(0L, ns)
  cel_l <- if (!is.null(sim_dm$cell_l)) sim_dm$cell_l - 1L else seq_len(ns) - 1L
  L <- load_L(
    period_l = per_l,
    cell_l = cel_l,
    fix_l = sim_dm$fix_l,
    Xb_l = Xb_l,
    ns = ns,
    np = np,
    link_l = link_code(link_l),
    a_l = a_l,
    l_l = l_l,
    u_l = u_l
  )

  list(Q = Q, L = L)
}
