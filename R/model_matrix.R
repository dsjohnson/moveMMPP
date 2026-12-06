#' @title Create design matrices for movement and resight models
#' @param formula An \code{R} formula object for the parameter vector.
#' @param ddl Design data list produced by \code{\link{make_design_data}}.
#' @details These helpers construct model matrices while dropping unidentifiable constant
#'   columns.
#' @name dm_matrix
NULL

#' @noRd
is_col_const <- function(X) {
  nc <- ncol(X)
  if (nc == 0L) return(logical(0L))
  if (nrow(X) <= 1L) return(rep(FALSE, nc))
  vapply(seq_len(nc), \(j) {
    x <- X[, j]
    all(x == x[1L])
  }, logical(1L))
}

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
