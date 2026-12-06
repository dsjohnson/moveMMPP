#' @title Predict movement path from fitted MMPP model
#' @description Computes smoothed posterior state probabilities at sightings and auxiliary
#'   prediction times using sparse forward-backward recursion in parallel across independent
#'   inter-sighting blocks.
#' @param fit A fitted model object produced by \code{\link{fit_mmpp}}.
#' @param data Processed sighting data (the \code{data} passed to \code{\link{fit_mmpp}}).
#' @param aux_timestamp Optional \code{POSIXct} vector of additional timestamps at which
#'   smoothed state probabilities are desired. Each individual receives the auxiliary times
#'   falling within its observation span.
#' @param trunc_tol Threshold for truncating small posterior probabilities (default
#'   \code{1.0e-8}).
#' @param nthreads Number of OpenMP threads. Defaults to \code{fit$data_list$nthreads}.
#' @param drop Forward-pass mass-dropping tolerance (default \code{0}, exact).
#' @param sparse Logical. Return \code{local_state_prob} as a sparse \code{dgCMatrix}
#'   (\code{TRUE}, default) or dense matrix (\code{FALSE})?
#' @param debug Developer debugging level.
#' @return A list of class \code{"mmpp_pred"} with elements \code{local_state_prob}
#'   (rows = \code{times$row}, columns = cells in \code{cells$cellx} order), \code{times},
#'   and \code{cells}.
#' @export
predict_mmpp <- function(
  fit,
  data,
  aux_timestamp = NULL,
  trunc_tol = 1.0e-8,
  nthreads = NULL,
  drop = 0,
  sparse = TRUE,
  debug = 0
) {
  if (debug == 1) browser()
  dl <- fit$data_list
  ns <- dl$ns
  np <- dl$np
  if (is.null(nthreads)) nthreads <- if (is.null(dl$nthreads)) 1L else dl$nthreads

  time_unit <- attr(data, "time_unit")
  if (is.null(time_unit)) time_unit <- "days"
  aug_times <- attr(data, "aug_times")

  cell_map <- dl$cell_map
  dat <- dplyr::left_join(
    as.data.frame(data),
    cell_map[, c("cell", "cellx"), drop = FALSE],
    by = "cell"
  )

  # Insert optional auxiliary prediction timestamps within each individual's span
  if (!is.null(aux_timestamp) && length(aux_timestamp) > 0L) {
    ids <- unique(dat$id)
    res_list <- vector("list", length(ids))
    aug_num <- if (!is.null(aug_times)) as.numeric(aug_times) else NULL
    for (k in seq_along(ids)) {
      dk <- dat[dat$id == ids[k], , drop = FALSE]
      dk$type <- ifelse(is.na(dk$cell), "q", "o")
      ak <- aux_timestamp[aux_timestamp > min(dk$timestamp) & aux_timestamp < max(dk$timestamp)]
      ak <- ak[!(as.numeric(ak) %in% as.numeric(dk$timestamp))]
      if (length(ak)) {
        if (!is.null(aug_num)) {
          aper <- findInterval(as.numeric(ak), aug_num, left.open = TRUE)
          aper[aper < 1L] <- 1L
          aper[aper > np] <- np
        } else {
          aper <- rep(1L, length(ak))
        }
        aux_df <- data.frame(
          id = dk$id[1L],
          timestamp = ak,
          period = as.integer(aper),
          cell = NA,
          quad = 0,
          idx = dk$idx[1L],
          cellx = NA_integer_,
          type = "p",
          stringsAsFactors = FALSE
        )
        keep_cols <- intersect(names(dk), names(aux_df))
        dk <- rbind(dk[, keep_cols, drop = FALSE], aux_df[, keep_cols, drop = FALSE])
        dk <- dk[order(dk$timestamp, is.na(dk$cell)), , drop = FALSE]
      }
      t_diff <- diff(dk$timestamp)
      units(t_diff) <- time_unit
      dk$delta <- c(0, as.numeric(t_diff))
      res_list[[k]] <- dk
    }
    dat <- do.call(rbind, res_list)
    rownames(dat) <- NULL
  } else {
    dat$type <- ifelse(is.na(dat$cell), "q", "o")
    dat$delta[is.na(dat$delta)] <- 0
  }

  period_adj <- ifelse(is.na(dat$cell) & dat$type == "q", dat$period - 1L, dat$period)
  period_adj[period_adj < 1L] <- 1L
  period_adj[period_adj > np] <- np

  lp <- extract_linpreds(fit$par, dl)
  from_to <- get_from_to(dl)
  np_l <- if (!is.null(dl$np_l)) as.integer(dl$np_l) else np
  np_q <- if (!is.null(dl$np_q)) as.integer(dl$np_q) else 1L

  out <- mmpp_predict_joint_arma(
    id = as.integer(as.integer(factor(dat$id)) - 1L),
    period = as.integer(period_adj - 1L),
    dt = as.numeric(dat$delta),
    cell = as.integer(dat$cellx - 1L),
    ns = as.integer(ns),
    np = as.integer(np),
    Xb_l = lp$Xb_l,
    fix_l = dl$fix_l,
    period_l = as.integer(dl$period_l),
    cell_l = as.integer(dl$cell_l),
    np_l = np_l,
    from_to = from_to,
    Xb_q_r = lp$Xb_q_r,
    Xb_q_m = lp$Xb_q_m,
    np_q = np_q,
    eq_prec = dl$eq_prec,
    trunc_tol = trunc_tol,
    link_l = link_code(dl$link_l),
    a_l = dl$a_l,
    l_l = if (!is.null(dl$l_l)) dl$l_l else 0,
    u_l = if (!is.null(dl$u_l)) dl$u_l else 0,
    link_r = link_code(dl$link_r),
    a_r = dl$a_r,
    l_r = if (!is.null(dl$l_r)) dl$l_r else 0,
    u_r = if (!is.null(dl$u_r)) dl$u_r else 0,
    link_m = link_code(dl$link_m),
    a_m = dl$a_m,
    struc = struc_code(dl$struc),
    norm = isTRUE(dl$norm),
    clip = if (!is.null(dl$clip)) dl$clip else 0,
    nthreads = as.integer(nthreads),
    drop = drop
  )

  if (length(out$zero_obs)) {
    warning(
      "Observation(s) with zero predictive probability at row(s) ",
      paste(utils::head(out$zero_obs, 10), collapse = ", "), "."
    )
  }

  Ntot <- nrow(dat)
  lsp <- Matrix::sparseMatrix(
    i = out$i + 1L,
    j = out$j + 1L,
    x = out$x,
    dims = c(Ntot, ns),
    repr = "C"
  )
  if (!sparse) lsp <- as.matrix(lsp)

  dat$row <- seq_len(Ntot)
  out_obj <- list(local_state_prob = lsp, times = dat, cells = cell_map)
  class(out_obj) <- c("mmpp_pred", "list")
  out_obj
}
