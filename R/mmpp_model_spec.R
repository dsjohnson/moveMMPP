#' @title Define specifics for model structure and fitting control
#' @name arg_funs
#' @aliases mmpp_model
#' @aliases mmpp_control
#' @param form Model formula for MMPP model components (residency, movement, and detection).
#' @param link A link function for the model component. One of `"soft_plus"`, `"log"`, or
#'   `"logit"` (and `"logistic"` is set automatically for `q_m` when `struc = "logistic"`).
#' @param a Scale parameter for the `"soft_plus"` link function. Ignored for `link = "log"` or
#'   `"logit"`. Must be greater than or equal to 1.
#' @param L Lower bound for general logit link.
#' @param U Upper bound for general logit link.
#' @param q_r A named list for the residency model. Construct with \code{\link{mmpp_model}}.
#' @param q_m A named list for the movement portion of the model. Construct with
#'   \code{\link{mmpp_model}}.
#' @param lambda A named list for the detection portion of the model. Construct with
#'   \code{\link{mmpp_model}}.
#' @param struc The form of the rate matrix entries: `"mult"` (default) for residency times
#'   movement (\eqn{q_{ij} = q_r(i) \pi_m(i,j)}), `"add"` for additive rates
#'   (\eqn{q_{ij} = q_r(i) + \pi_m(i,j)}), or `"logistic"` for reversible rates
#'   \eqn{q_{ij} = \lambda_i \mathrm{logistic}((x_j - x_i)' \beta)} with closed-form limiting UD.
#' @param norm Logical. Should the movement portion be normalized to sum to 1 (Hewitt et al.,
#'   2023)? Ignored (set to `FALSE`) when `struc` is `"add"` or `"logistic"`.
#' @param clip Non-negative upper cap on cell exit rates \eqn{-Q_{ii}}. `0` (default) disables
#'   clipping. Not applied when `link_r = "logit"` under `struc = "mult"` or `"logistic"`.
#' @references Hewitt, J., Gelfand, A. E., & Schick, R. S. (2023). Time-discretization
#'   approximation enriches continuous-time discrete-space models for animal movement.
#'   The Annals of Applied Statistics, 17:740-760.
#' @export
mmpp_model <- function(form = ~1, link = "soft_plus", a = 1, L = 0, U = 0) {
  if (!link %in% c("soft_plus", "log", "logit", "logistic")) {
    stop("'link' must be one of 'soft_plus', 'log', 'logit', or 'logistic'.")
  }
  if (link == "soft_plus" && a < 1) {
    stop("'a' must be >= 1 for the 'soft_plus' link function.")
  }
  if (link == "logit" && (L < 0 || U <= 0 || U <= L)) {
    stop("L >= 0, U > 0, and U > L must be specified when using the logit link.")
  }
  out <- list(form = form, link = link, a = a, L = L, U = U)
  class(out) <- c("mmpp_mod", "list")
  out
}

#' @name arg_funs
#' @export
mmpp_control <- function(
  lambda = mmpp_model(),
  q_r = mmpp_model(),
  q_m = mmpp_model(),
  struc = "mult",
  norm = TRUE,
  clip = 0
) {
  struc <- match.arg(struc, c("mult", "add", "logistic"))
  if (!is.numeric(clip) || length(clip) != 1L || is.na(clip) || clip < 0) {
    stop("'clip' must be a single number >= 0.")
  }
  if (!is.logical(norm) || length(norm) != 1L || is.na(norm)) {
    stop("'norm' must be TRUE or FALSE.")
  }
  if (struc == "logistic") {
    norm <- FALSE
    q_m$link <- "logistic"
  }
  if (struc == "add") {
    norm <- FALSE
  }
  out <- list(
    lambda = lambda,
    q_r = q_r,
    q_m = q_m,
    struc = struc,
    norm = norm,
    clip = clip
  )
  class(out) <- c("mmpp_cont", "list")
  out
}
