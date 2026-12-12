#' @title Summarize beta parameter values
#' @description Takes fitted model parameters and produces a summary of the beta estimates.
#' @param par Model estimated parameters (e.g. \code{fit$par}).
#' @param V Optional variance-covariance matrix for the parameters. If none is given, no
#'   standard errors will be provided.
#' @param data_list The \code{data_list} from a fitted model object.
#' @return A list with elements \code{lambda}, \code{q_r} and \code{q_m}, each a data frame
#'   with columns \code{parameter} (model-matrix column name) and \code{est}, plus
#'   \code{se_beta}, \code{z} and \code{p_value} (Wald test) when \code{V} is given; \code{NULL}
#'   for a component with no coefficients. \code{\link{fit_mmpp}} stores this as
#'   \code{fit$results}.
#' @author Devin S. Johnson
#' @importFrom stats pnorm
#' @export
get_betas <- function(par, V = NULL, data_list) {
  have_V <- !is.null(V)

  mk_df <- function(idx, nms) {
    if (is.null(idx) || !length(idx)) return(NULL)
    est <- par[idx]
    if (have_V) {
      Vm <- as.matrix(V[idx, idx, drop = FALSE])
      se <- sqrt(pmax(0, diag(Vm)))
      z <- est / se
      data.frame(
        parameter = nms,
        est = est,
        se_beta = se,
        z = z,
        p_value = 2 * stats::pnorm(-abs(z)),
        stringsAsFactors = FALSE
      )
    } else {
      data.frame(parameter = nms, est = est, stringsAsFactors = FALSE)
    }
  }

  list(
    lambda = mk_df(data_list$par_map$beta_l, colnames(data_list$X_l)),
    q_r = mk_df(data_list$par_map$beta_q_r, colnames(data_list$X_q_r)),
    q_m = mk_df(data_list$par_map$beta_q_m, colnames(data_list$X_q_m))
  )
}
