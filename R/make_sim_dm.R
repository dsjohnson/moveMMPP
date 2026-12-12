#' @title Create model data necessary for MMPP simulation
#' @description First of three steps to simulate data: \code{make_sim_dm} builds the model
#'   matrices, \code{\link{make_sim_par}} turns chosen coefficient values into rates, and
#'   \code{\link{sim_mmpp}} simulates movement paths and sightings from them.
#' @param ddl Design data list created by \code{\link{make_design_data}}, usually with
#'   \code{sighting_data = NULL}.
#' @param model_parameters Model specification from \code{\link{mmpp_control}}.
#' @return A list of model matrices (\code{X_l}, \code{X_q_r}, \code{X_q_m}), the index
#'   \code{par_map} of each component's coefficients, and cell and period bookkeeping used by
#'   \code{\link{make_sim_par}}. \code{colnames(X_l)} etc. give the order in which coefficients
#'   must be supplied to \code{\link{make_sim_par}}.
#' @seealso \code{\link{make_sim_par}}, \code{\link{sim_mmpp}}, and the example in
#'   \code{\link{fit_mmpp}}
#' @export
#' @author Devin S. Johnson
make_sim_dm <- function(ddl, model_parameters = mmpp_control()) {
  if (!inherits(model_parameters, "mmpp_cont")) {
    stop("'model_parameters' must be created with mmpp_control().")
  }
  dml <- dm_lambda(model_parameters$lambda$form, ddl)
  dmq_r <- dm_q_r(model_parameters$q_r$form, ddl)
  if (identical(model_parameters$struc, "logistic")) {
    Xc <- dm_q_cell(model_parameters$q_m$form, ddl)$X_q_m_cell
    q_r_cells <- ddl$q_r[!duplicated(ddl$q_r$cellx), , drop = FALSE]
    ns <- nrow(q_r_cells)
    q_m_p1 <- if ("period" %in% names(ddl$q_m)) {
      ddl$q_m[ddl$q_m$period == min(ddl$q_m$period), , drop = FALSE]
    } else {
      ddl$q_m
    }
    from_x <- q_m_p1$from_cellx
    to_x <- q_m_p1$cellx
    X_q_m <- if (ncol(Xc) > 0L) Xc[to_x, , drop = FALSE] - Xc[from_x, , drop = FALSE] else
      matrix(0, nrow = length(from_x), ncol = 0L)
    dmq_m <- list(X_q_m = X_q_m)
  } else {
    dmq_m <- dm_q_m(model_parameters$q_m$form, ddl)
  }

  par_map <- list(
    beta_l = seq_len(ncol(dml$X_l)),
    beta_q_r = seq_len(ncol(dmq_r$X_q_r)) + ncol(dml$X_l)
  )
  if (ncol(dmq_m$X_q_m) != 0L) {
    par_map$beta_q_m <- seq_len(ncol(dmq_m$X_q_m)) + ncol(dmq_r$X_q_r) + ncol(dml$X_l)
  }

  q_m_p1 <- if ("period" %in% names(ddl$q_m)) {
    ddl$q_m[ddl$q_m$period == min(ddl$q_m$period), , drop = FALSE]
  } else {
    ddl$q_m
  }
  from_to <- q_m_p1[, c("from_cellx", "cellx")]
  fix_l <- ddl$lambda$fix

  list(
    X_l = dml$X_l,
    X_q_r = dmq_r$X_q_r,
    X_q_m = dmq_m$X_q_m,
    par_map = par_map,
    from_to = from_to,
    fix_l = fix_l,
    period_l = ddl$lambda$period,
    cell_l = ddl$lambda$cellx,
    ns = length(unique(ddl$q_r$cellx)),
    np = max(ddl$lambda$period),
    model_parameters = model_parameters
  )
}
