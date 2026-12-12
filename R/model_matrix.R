#' @title Create design matrices for movement and resight models
#' @param formula An \code{R} formula object for the parameter vector.
#' @param ddl Design data list produced by \code{\link{make_design_data}}.
#' @details These helpers construct model matrices while dropping unidentifiable constant
#'   columns. They are used internally by \code{\link{fit_mmpp}} and \code{\link{make_sim_dm}},
#'   and are exported mainly to inspect the columns a formula produces.
#' @return A list holding one model matrix: \code{X_l} (\code{dm_lambda}; rows of
#'   \code{ddl$lambda}), \code{X_q_r} (\code{dm_q_r}; rows of \code{ddl$q_r}), \code{X_q_m}
#'   (\code{dm_q_m}; rows of \code{ddl$q_m}) or \code{X_q_m_cell} (\code{dm_q_cell}: the
#'   \code{q_m} formula evaluated per cell, rows of \code{ddl$q_r}, used when
#'   \code{struc = "logistic"}).
#' @name dm_matrix
NULL

# is_col_const(): exact constant-column test, from ctmcCore
#' @importFrom ctmcCore is_col_const
NULL

#' @rdname dm_matrix
#' @importFrom stats model.frame model.matrix
#' @export
dm_lambda <- function(formula, ddl) {
  X <- stats::model.matrix(formula, ddl$lambda)
  if ("fix" %in% names(ddl$lambda)) {
    rX <- X[is.na(ddl$lambda$fix), , drop = FALSE]
  } else {
    rX <- X
  }
  if (nrow(rX) > 1L) {
    const_col <- is_col_const(rX)
    keep_col <- !((colMeans(rX) != 1) & const_col)
    X <- X[, keep_col, drop = FALSE]
  }
  list(X_l = X)
}

#' @rdname dm_matrix
#' @export
dm_q_m <- function(formula, ddl) {
  X <- stats::model.matrix(formula, ddl$q_m)
  keep_col <- !is_col_const(X)
  X <- X[, keep_col, drop = FALSE]
  list(X_q_m = X)
}

#' @rdname dm_matrix
#' @export
dm_q_r <- function(formula, ddl) {
  X <- stats::model.matrix(formula, ddl$q_r)
  const_col <- is_col_const(X)
  keep_col <- !((colMeans(X) != 1) & const_col)
  X <- X[, keep_col, drop = FALSE]
  list(X_q_r = X)
}

#' @rdname dm_matrix
#' @export
dm_q_cell <- function(formula, ddl) {
  X <- stats::model.matrix(formula, ddl$q_r)
  keep_col <- !is_col_const(X)
  X <- X[, keep_col, drop = FALSE]
  list(X_q_m_cell = X)
}
