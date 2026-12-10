#' @noRd
link_code <- function(link) {
  match(link, c("soft_plus", "log", "logit", "logistic"))
}

#' @noRd
struc_code <- function(struc) {
  match(struc, c("mult", "add", "logistic"))
}

#' @noRd
# Arguments shared by the C++ likelihood, gradient, and prediction engines.
engine_args <- function(data_list, lp) {
  dl <- data_list
  list(
    ns = dl$ns, np = dl$np,
    Xb_l = lp$Xb_l, fix_l = dl$fix_l, period_l = dl$period_l, cell_l = dl$cell_l, np_l = dl$np_l,
    from_to = dl$from_to, Xb_q_r = lp$Xb_q_r, Xb_q_m = lp$Xb_q_m, np_q = dl$np_q,
    eq_prec = dl$eq_prec,
    link_l = link_code(dl$link_l), a_l = dl$a_l, l_l = dl$l_l, u_l = dl$u_l,
    link_r = link_code(dl$link_r), a_r = dl$a_r, l_r = dl$l_r, u_r = dl$u_r,
    link_m = link_code(dl$link_m), a_m = dl$a_m,
    struc = struc_code(dl$struc), norm = dl$norm, clip = dl$clip,
    max_unif = unif_cap(dl)
  )
}

#' @noRd
# Cap on alpha * dt (uniformization series length) passed to the C++ engines; data_list objects
# made before max_unif existed get the default.
unif_cap <- function(data_list) {
  mu <- data_list$max_unif
  if (is.null(mu)) 1e6 else as.numeric(mu)
}

#' @noRd
is_unif_cap_error <- function(e) {
  inherits(e, "error") && grepl("^mmpp_unif_cap", conditionMessage(e))
}

#' @noRd
extract_linpreds <- function(par, data_list) {
  par_map <- data_list$par_map
  beta_l <- par[par_map$beta_l]
  beta_q_r <- par[par_map$beta_q_r]
  beta_q_m <- if (!is.null(par_map$beta_q_m)) par[par_map$beta_q_m] else numeric(0L)

  Xb_l <- as.vector(data_list$X_l %*% beta_l)
  Xb_q_r <- as.vector(data_list$X_q_r %*% beta_q_r)
  Xb_q_m <- if (length(beta_q_m)) as.vector(data_list$X_q_m %*% beta_q_m) else rep(0, nrow(data_list$X_q_m))

  list(Xb_l = Xb_l, Xb_q_r = Xb_q_r, Xb_q_m = Xb_q_m)
}

#' @title Evaluate movement MMPP -2 log-likelihood
#' @param par Parameter vector
#' @param data_list List of required data objects to evaluate likelihood (from
#'   \code{\link{fit_mmpp}}).
#' @param by_id Logical. Return per-individual -2 log-likelihoods instead of their sum?
#' @param debug For developers only, leave in the default setting.
#' @param ... Extra wiggle room for ignored arguments.
#' @author Devin S. Johnson, Brett T. McClintock
#' @export
mmpp_ll <- function(par, data_list, by_id = FALSE, debug = 0, ...) {
  if (debug > 0) browser()
  lp <- extract_linpreds(par, data_list)
  r <- do.call(mmpp_n2ll_arma, c(
    list(id = data_list$id, period = data_list$period, dt = data_list$dt, cell = data_list$cell),
    engine_args(data_list, lp),
    list(nthreads = data_list$nthreads, drop = data_list$drop)
  ))

  out <- if (by_id) as.numeric(r$n2ll) else sum(r$n2ll)
  if (length(r$zero_obs)) attr(out, "zero_obs") <- r$zero_obs
  out
}

#' @title Evaluate movement MMPP -2 log-likelihood and exact analytic gradient
#' @description Computes the same -2 log-likelihood as \code{\link{mmpp_ll}} together with its
#'   exact gradient with respect to \code{par} in a single forward pass (forward-mode
#'   differentiation of the uniformization series). Supports all model structures
#'   (\code{"mult"}, \code{"add"}, \code{"logistic"}), link functions (\code{"soft_plus"},
#'   \code{"log"}, \code{"logit"}), \code{clip}, \code{fix_l}, and static or time-varying
#'   covariates in \code{lambda}, \code{q_r}, and \code{q_m}.
#' @param par Parameter vector.
#' @param data_list List of required data objects from \code{\link{fit_mmpp}}.
#' @param by_id Logical. Return per-individual -2 log-likelihoods (with an
#'   \code{n_par x n_id} gradient attribute) instead of their sum?
#' @param debug For developers only, leave in the default setting.
#' @param ... Ignored.
#' @return The -2 log-likelihood with attribute \code{gradient} (and \code{zero_obs} if any
#'   observation has zero predictive probability).
#' @export
mmpp_n2ll_grad <- function(par, data_list, by_id = FALSE, debug = 0, ...) {
  if (debug > 0) browser()
  lp <- extract_linpreds(par, data_list)
  par_map <- data_list$par_map
  r <- do.call(mmpp_n2ll_grad_arma, c(
    list(id = data_list$id, period = data_list$period, dt = data_list$dt, cell = data_list$cell),
    engine_args(data_list, lp),
    list(X_l = data_list$X_l, X_q_r = data_list$X_q_r, X_q_m = data_list$X_q_m,
         nthreads = data_list$nthreads, drop = data_list$drop)
  ))

  ord <- c(par_map$beta_l, par_map$beta_q_r, par_map$beta_q_m)
  G <- r$grad
  Gp <- matrix(0, nrow = length(par), ncol = ncol(G))
  Gp[ord, ] <- G

  if (by_id) {
    out <- as.numeric(r$n2ll)
    attr(out, "gradient") <- Gp
  } else {
    out <- sum(r$n2ll)
    attr(out, "gradient") <- rowSums(Gp)
  }
  if (length(r$zero_obs)) attr(out, "zero_obs") <- r$zero_obs
  out
}

#' @noRd
link_r_eval <- function(eta, data_list) {
  switch(
    data_list$link_r,
    soft_plus = {
      a <- data_list$a_r
      list(
        f = pmax(0, eta) + log1p(exp(-abs(a * eta))) / a,
        df = stats::plogis(a * eta)
      )
    },
    log = {
      f <- exp(pmin(eta, log(.Machine$double.xmax)))
      list(f = f, df = f)
    },
    logit = {
      s <- stats::plogis(eta)
      d <- data_list$u_r - data_list$l_r
      list(f = data_list$l_r + d * s, df = d * s * (1 - s))
    }
  )
}

#' @noRd
ud_closed_ok <- function(data_list) {
  identical(data_list$struc, "logistic") &&
    isTRUE(data_list$ud_closed) &&
    !is.null(data_list$X_q_m_cell)
}

#' @title Closed-form limiting distribution of the "logistic" MMPP movement form
#' @param par Parameter vector.
#' @param data_list \code{data_list} element from a \code{\link{fit_mmpp}} object using
#'   \code{struc = "logistic"}.
#' @param period Period index (1-based) when movement covariates are time-varying. Defaults
#'   to \code{1L}.
#' @param clip Logical. Apply model \code{clip} (if any)?
#' @return A list with \code{ud}, \code{log_potential}, and \code{lambda}.
#' @importFrom stats plogis
#' @export
lim_ud_logistic <- function(par, data_list, period = 1L, clip = TRUE) {
  dl <- data_list
  if (!identical(dl$struc, "logistic")) {
    stop("'data_list' must use struc = \"logistic\".")
  }
  ns <- dl$ns
  E <- ncol(dl$from_to)
  pm <- dl$par_map
  np_q <- dl$np_q
  p_idx <- if (np_q == 1L) 1L else as.integer(period)

  r_rows <- if (nrow(dl$X_q_r) == ns) seq_len(ns) else (p_idx - 1L) * ns + seq_len(ns)
  X_r <- as.matrix(dl$X_q_r[r_rows, , drop = FALSE])

  Xc <- dl$X_q_m_cell
  c_rows <- if (nrow(Xc) == ns) seq_len(ns) else (p_idx - 1L) * ns + seq_len(ns)
  Xc_p <- Xc[c_rows, , drop = FALSE]

  b <- if (!is.null(pm$beta_q_m)) par[pm$beta_q_m] else numeric(0L)
  pot <- if (length(b)) as.vector(Xc_p %*% b) else rep(0, ns)
  lr <- link_r_eval(as.vector(X_r %*% par[pm$beta_q_r]), dl)
  lam <- lr$f

  clip_v <- if (clip) dl$clip else 0
  if (clip_v > 0 && dl$link_r != "logit") {
    m_rows <- if (nrow(dl$X_q_m) == E) seq_len(E) else (p_idx - 1L) * E + seq_len(E)
    d <- if (length(b)) as.vector(dl$X_q_m[m_rows, , drop = FALSE] %*% b) else rep(0, E)
    sg <- stats::plogis(d)
    from <- dl$from_to[1L, ] + 1L
    S <- as.numeric(tapply(sg, factor(from, levels = seq_len(ns)), sum))
    S[is.na(S)] <- 0
    clipped <- lam * S > clip_v
    lam[clipped] <- clip_v / S[clipped]
  }
  lu <- pot - log(lam)
  u <- exp(lu - max(lu))
  u <- u / sum(u)
  list(ud = u, log_potential = pot, lambda = lam)
}
