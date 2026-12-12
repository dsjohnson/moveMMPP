#' @title Summary and Extractor Methods for Fitted MMPP Models
#' @description Standard model summary and extractor methods for objects of class
#'   \code{"mmpp_fit"} returned by \code{\link{fit_mmpp}}.
#' @name mmpp_fit_methods
#' @param object An object of class \code{"mmpp_fit"} returned by \code{\link{fit_mmpp}}.
#' @param x An object of class \code{"summary.mmpp_fit"} returned by \code{summary.mmpp_fit}.
#' @param level Confidence level for Wald confidence intervals. Defaults to \code{0.95}.
#' @param parm Parameter indices or names (matching \code{names(coef(object))}) for
#'   \code{confint}. If missing, all parameters are returned.
#' @param k Numeric penalty per parameter for \code{AIC}. Defaults to \code{2}.
#' @param digits Minimum number of significant digits to print.
#' @param signif.stars Logical. Print significance stars in \code{print.summary.mmpp_fit}?
#'   Defaults to \code{getOption("show.signif.stars")}.
#' @param ... Additional objects (for \code{AIC}) or unused arguments.
#' @return \code{coef}: named coefficient vector. \code{vcov}: its variance-covariance matrix.
#'   \code{nobs}: number of sightings. \code{logLik}: a \code{"logLik"} object. \code{AIC}: a
#'   number for one model, or a data frame with columns \code{df} and \code{AIC} for several
#'   (with a warning if the models were fitted with different \code{time_unit}s, because the
#'   log-likelihood of sighting times depends on the unit they are measured in).
#'   \code{confint}: a matrix of lower and upper Wald limits. \code{summary}: an object of class
#'   \code{"summary.mmpp_fit"}, which prints coefficient tables; its print method returns it
#'   invisibly.
#' @seealso \code{\link{fit_mmpp}}, \code{\link{plot.mmpp_fit}}, \code{\link{print.mmpp_fit}}
#' @importFrom stats AIC coef confint logLik nobs vcov qnorm median na.omit printCoefmat
NULL

#' @rdname mmpp_fit_methods
#' @export
#' @method coef mmpp_fit
coef.mmpp_fit <- function(object, ...) {
  par <- as.numeric(object$par)
  names(par) <- mmpp_par_names(object)
  par
}

#' @rdname mmpp_fit_methods
#' @export
#' @method vcov mmpp_fit
vcov.mmpp_fit <- function(object, ...) {
  V <- object$vcov
  if (is.null(V)) return(NULL)
  V <- as.matrix(V)
  nms <- mmpp_par_names(object)
  if (length(nms) == nrow(V) && length(nms) == ncol(V)) {
    dimnames(V) <- list(nms, nms)
  }
  V
}

#' @rdname mmpp_fit_methods
#' @export
#' @method nobs mmpp_fit
nobs.mmpp_fit <- function(object, ...) {
  as.integer(sum(!is.na(object$data_list$cell)))
}

#' @rdname mmpp_fit_methods
#' @export
#' @method logLik mmpp_fit
logLik.mmpp_fit <- function(object, ...) {
  if (length(object$log_lik) == 1L && is.finite(object$log_lik)) {
    val <- as.numeric(object$log_lik)
  } else if (!is.null(object$opt$value) && is.finite(object$opt$value)) {
    val <- -0.5 * as.numeric(object$opt$value)
  } else {
    val <- NA_real_
  }
  attr(val, "df") <- length(object$par)
  attr(val, "nobs") <- stats::nobs(object)
  class(val) <- "logLik"
  val
}

#' @rdname mmpp_fit_methods
#' @export
#' @method AIC mmpp_fit
AIC.mmpp_fit <- function(object, ..., k = 2) {
  if (missing(...)) {
    ll <- stats::logLik(object)
    return(-2 * as.numeric(ll) + k * attr(ll, "df"))
  }
  objs <- list(object, ...)
  lls <- lapply(objs, stats::logLik)
  df <- vapply(lls, \(el) as.numeric(attr(el, "df")), numeric(1L))
  ll_val <- vapply(lls, as.numeric, numeric(1L))
  nobs_vec <- vapply(lls, \(el) {
    no <- attr(el, "nobs")
    if (is.null(no)) NA_integer_ else as.integer(no)
  }, integer(1L))
  nos <- stats::na.omit(nobs_vec)
  if (length(nos) > 1L && any(nos != nos[1L])) {
    warning("models are not all fitted to the same number of observations", call. = FALSE)
  }
  units <- unique(unlist(lapply(objs, \(o) o$data_list$time_unit)))
  if (length(units) > 1L) {
    warning("models were fitted with different time units (", paste(units, collapse = ", "),
            "); their log-likelihoods, and so AICs, are not comparable. Process the data with the ",
            "same process_data(time_unit = ) for every model.", call. = FALSE)
  }
  val <- data.frame(df = df, AIC = -2 * ll_val + k * df)
  cl <- match.call()
  cl$k <- NULL
  rownames(val) <- make.unique(as.character(cl[-1L]))
  val
}

#' @rdname mmpp_fit_methods
#' @export
#' @method confint mmpp_fit
confint.mmpp_fit <- function(object, parm, level = 0.95, ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("'level' must be a single number strictly between 0 and 1.", call. = FALSE)
  }
  cf <- stats::coef(object)
  V <- stats::vcov(object)
  if (is.null(V)) {
    stop("Variance-covariance matrix is not available (re-fit with hessian = TRUE).", call. = FALSE)
  }
  pnames <- names(cf)
  if (missing(parm)) {
    parm <- pnames
  } else if (is.numeric(parm)) {
    parm <- pnames[parm]
  }
  a <- (1 - level) / 2
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3L), "%")
  z <- stats::qnorm(1 - a)
  se <- sqrt(pmax(0, diag(V)[parm]))
  ci <- array(NA_real_, dim = c(length(parm), 2L), dimnames = list(parm, pct))
  ci[, 1L] <- cf[parm] - z * se
  ci[, 2L] <- cf[parm] + z * se
  ci
}

#' @rdname mmpp_fit_methods
#' @export
#' @method summary mmpp_fit
summary.mmpp_fit <- function(object, level = 0.95, ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("'level' must be a single number strictly between 0 and 1.", call. = FALSE)
  }

  dl <- object$data_list
  mp <- object$model_parameters
  ll <- stats::logLik(object)
  n_sight <- stats::nobs(object)
  n_rows <- dl$N
  n_quad <- n_rows - n_sight
  n_par <- length(object$par)
  fitted_flag <- !is.null(object$opt$convergence)

  a <- (1 - level) / 2
  z_crit <- stats::qnorm(1 - a)
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3L), "%")

  format_coef_tab <- function(df) {
    if (is.null(df) || nrow(df) == 0L) return(NULL)
    rn <- make.unique(as.character(df$parameter))
    if ("se_beta" %in% names(df)) {
      se <- df$se_beta
      mat <- cbind(
        Estimate = df$est,
        `Std. Error` = se,
        df$est - z_crit * se,
        df$est + z_crit * se,
        `z value` = df$z,
        `Pr(>|z|)` = df$p_value
      )
      colnames(mat)[3L:4L] <- pct
    } else {
      mat <- cbind(Estimate = df$est)
    }
    rownames(mat) <- rn
    mat
  }

  coefs <- list(
    lambda = format_coef_tab(object$results$lambda),
    q_r = format_coef_tab(object$results$q_r),
    q_m = format_coef_tab(object$results$q_m)
  )

  n_id <- nrow(object$id_info)

  out <- list(
    struc = dl$struc,
    lambda_spec = format_mmpp_mod(mp$lambda),
    q_r_spec = format_mmpp_mod(mp$q_r),
    q_m_spec = format_mmpp_mod(mp$q_m),
    norm = dl$norm,
    clip = dl$clip,
    n_sight = n_sight,
    n_quad = n_quad,
    n_rows = n_rows,
    n_id = n_id,
    id_info = object$id_info,
    n_periods = dl$np,
    np_l = dl$np_l,
    np_q = dl$np_q,
    n_cells = dl$ns,
    n_edges = ncol(dl$from_to),
    n_par = n_par,
    fitted = fitted_flag,
    log_lik = as.numeric(ll),
    aic = stats::AIC(object),
    bic = if (!is.na(n_sight) && n_sight > 0L) -2 * as.numeric(ll) + log(n_sight) * n_par else NA_real_,
    convergence = object$opt$convergence,
    opt_message = object$opt$message,
    has_vcov = !is.null(object$vcov),
    level = level,
    coefficients = coefs
  )
  class(out) <- c("summary.mmpp_fit", "list")
  out
}

#' @rdname mmpp_fit_methods
#' @export
#' @method print summary.mmpp_fit
print.summary.mmpp_fit <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  signif.stars = getOption("show.signif.stars"),
  ...
) {
  cat("Summary of MMPP movement model fit (struc = \"", x$struc, "\")\n", sep = "")
  cat(
    "  Sightings    : ", x$n_sight,
    if (x$n_quad > 0L) paste0(" (+ ", x$n_quad, " quad rows)") else "",
    " across ", x$n_id, " ", if (x$n_id == 1L) "individual" else "individuals", "\n",
    sep = ""
  )
  if (!is.null(x$id_info) && nrow(x$id_info) > 1L) {
    id_n <- x$id_info$n
    cat(
      "  Rows per ID  : min = ", min(id_n),
      ", median = ", stats::median(id_n),
      ", max = ", max(id_n), "\n",
      sep = ""
    )
  }
  cat(
    "  Habitat      : ", x$n_cells, " cells, ", x$n_edges, " directed edges, ",
    x$n_periods, " ", if (x$n_periods == 1L) "period" else "periods",
    " (lambda: ", if (x$np_l > 1L) "time-varying" else "static",
    ", Q: ", if (x$np_q > 1L) "time-varying" else "static", ")\n",
    sep = ""
  )
  cat("  Detection    : ", x$lambda_spec, "\n", sep = "")
  cat("  Residency    : ", x$q_r_spec, "\n", sep = "")
  cat("  Movement     : ", x$q_m_spec, "\n", sep = "")
  cat("  Options      : norm = ", x$norm, ", clip = ", x$clip, "\n", sep = "")

  status_str <- if (!isTRUE(x$fitted)) {
    "not optimized (fit = FALSE)"
  } else if (identical(as.integer(x$convergence), 0L)) {
    "0 (converged)"
  } else {
    paste0(x$convergence, if (!is.null(x$opt_message)) paste0(" (", x$opt_message, ")") else "")
  }
  cat("  Convergence  : ", status_str, "\n", sep = "")

  if (is.finite(x$log_lik)) {
    cat(
      "  Fit criteria : logLik = ", formatC(x$log_lik, digits = digits, format = "f"),
      " (df = ", x$n_par, ")",
      ", AIC = ", formatC(x$aic, digits = digits, format = "f"),
      if (is.finite(x$bic)) paste0(", BIC = ", formatC(x$bic, digits = digits, format = "f")) else "",
      "\n",
      sep = ""
    )
  }

  print_mmpp_summary_coef_block(
    "Detection parameters (lambda):",
    x$coefficients$lambda,
    has_vcov = x$has_vcov,
    digits = digits,
    signif.stars = signif.stars
  )
  print_mmpp_summary_coef_block(
    "Residency parameters (q_r):",
    x$coefficients$q_r,
    has_vcov = x$has_vcov,
    digits = digits,
    signif.stars = signif.stars
  )
  print_mmpp_summary_coef_block(
    "Movement parameters (q_m):",
    x$coefficients$q_m,
    has_vcov = x$has_vcov,
    digits = digits,
    signif.stars = signif.stars
  )

  if (!isTRUE(x$has_vcov)) {
    cat("\n(Standard errors and confidence intervals not computed; fit with hessian = TRUE.)\n")
  }

  invisible(x)
}

#' @noRd
mmpp_par_names <- function(object) {
  dl <- object$data_list
  pm <- dl$par_map
  nms <- character(length(object$par))
  if (length(pm$beta_l) > 0L) {
    cn <- colnames(dl$X_l)
    if (is.null(cn)) cn <- paste0("b", seq_along(pm$beta_l))
    nms[pm$beta_l] <- paste0("lambda:", cn)
  }
  if (length(pm$beta_q_r) > 0L) {
    cn <- colnames(dl$X_q_r)
    if (is.null(cn)) cn <- paste0("b", seq_along(pm$beta_q_r))
    nms[pm$beta_q_r] <- paste0("q_r:", cn)
  }
  if (length(pm$beta_q_m) > 0L) {
    cn <- colnames(dl$X_q_m)
    if (is.null(cn)) cn <- paste0("b", seq_along(pm$beta_q_m))
    nms[pm$beta_q_m] <- paste0("q_m:", cn)
  }
  nms
}

#' @noRd
print_mmpp_summary_coef_block <- function(title, mat, has_vcov, digits, signif.stars) {
  if (is.null(mat) || nrow(mat) == 0L) return(invisible(NULL))
  cat("\n", title, "\n", sep = "")
  if (isTRUE(has_vcov) && ncol(mat) == 6L) {
    stats::printCoefmat(
      mat,
      digits = digits,
      signif.stars = isTRUE(signif.stars),
      P.values = TRUE,
      has.Pvalue = TRUE,
      cs.ind = 1L:4L,
      tst.ind = 5L
    )
  } else {
    print(mat, digits = digits)
  }
  invisible(NULL)
}
