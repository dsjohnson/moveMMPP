#' @title Print Methods for moveMMPP Objects
#' @description Concise summary print methods for objects produced by
#'   \code{\link{fit_mmpp}}, \code{\link{get_lim_ud}}, \code{\link{predict_mmpp}},
#'   \code{\link{make_design_data}}, \code{\link{mmpp_model}}, and \code{\link{mmpp_control}}.
#' @name print_mmpp
#' @param x Object to print.
#' @param digits Minimum number of significant digits to display.
#' @param n Maximum number of rows to preview for \code{mmpp_ud} objects.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{x}.
NULL

#' @rdname print_mmpp
#' @export
#' @method print mmpp_fit
print.mmpp_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  dl <- x$data_list
  mp <- x$model_parameters
  cat("MMPP movement model fit (struc = \"", dl$struc, "\")\n", sep = "")

  n_sight <- sum(!is.na(dl$cell))
  n_quad <- dl$N - n_sight
  n_id <- nrow(x$id_info)
  cat(
    "  Sightings    : ", n_sight,
    if (n_quad > 0L) paste0(" (+ ", n_quad, " quad rows)") else "",
    " across ", n_id, " ", if (n_id == 1L) "individual" else "individuals", "\n",
    sep = ""
  )

  cat(
    "  Habitat      : ", dl$ns, " cells, ", ncol(dl$from_to), " directed edges, ",
    dl$np, " ", if (dl$np == 1L) "period" else "periods",
    " (lambda: ", if (dl$np_l > 1L) "time-varying" else "static",
    ", Q: ", if (dl$np_q > 1L) "time-varying" else "static", ")\n",
    sep = ""
  )

  if (!is.null(dl$time_unit)) {
    cat("  Time unit    : ", dl$time_unit, " (rates are per ", sub("s$", "", dl$time_unit), ")\n",
        sep = "")
  }
  cat("  Detection    : ", format_mmpp_mod(mp$lambda), "\n", sep = "")
  cat("  Residency    : ", format_mmpp_mod(mp$q_r), "\n", sep = "")
  cat("  Movement     : ", format_mmpp_mod(mp$q_m), "\n", sep = "")

  cat(
    "  Options      : norm = ", dl$norm,
    ", clip = ", dl$clip, "\n",
    sep = ""
  )

  n_par <- length(x$par)
  if (length(x$log_lik) == 1L && is.finite(x$log_lik)) {
    opt_tag <- if (is.null(x$opt$convergence)) " (not optimized)" else ""
    cat(
      "  Log-lik      : ", formatC(x$log_lik, digits = digits, format = "f"),
      "  |  AIC : ", formatC(x$aic, digits = digits, format = "f"),
      "  (", n_par, " ", if (n_par == 1L) "parameter" else "parameters", ")",
      opt_tag, "\n",
      sep = ""
    )
  }

  if (!is.null(x$opt$convergence)) {
    conv_msg <- if (identical(as.integer(x$opt$convergence), 0L)) "converged" else "check opt$message"
    cat("  Convergence  : ", x$opt$convergence, " (", conv_msg, ")\n", sep = "")
  }

  print_mmpp_beta_block("Detection parameters (lambda):", x$results$lambda, digits = digits)
  print_mmpp_beta_block("Residency parameters (q_r):", x$results$q_r, digits = digits)
  print_mmpp_beta_block("Movement parameters (q_m):", x$results$q_m, digits = digits)

  invisible(x)
}

#' @rdname print_mmpp
#' @export
#' @method print mmpp_ud
print.mmpp_ud <- function(x, n = 6L, digits = max(3L, getOption("digits") - 3L), ...) {
  nr <- nrow(x)
  cat("MMPP limiting utilization distribution (", nr, " cells)\n", sep = "")
  if ("ud" %in% names(x) && nr > 0L) {
    u <- x$ud
    rng <- range(u, na.rm = TRUE)
    cat(
      "  UD range : [", format(rng[1L], digits = digits), ", ",
      format(rng[2L], digits = digits), "]  (median = ",
      format(stats::median(u, na.rm = TRUE), digits = digits),
      ", sum = ", format(sum(u, na.rm = TRUE), digits = digits), ")\n",
      sep = ""
    )
  }

  hpd_cols <- grep("^hpd_", names(x), value = TRUE)
  if (length(hpd_cols) > 0L) {
    hpd_info <- vapply(hpd_cols, \(cc) {
      paste0(cc, " (", sum(!is.na(x[[cc]])), " cells)")
    }, character(1L))
    cat("  HPD cols : ", paste(hpd_info, collapse = ", "), "\n", sep = "")
  }

  n_show <- if (is.infinite(n)) nr else min(nr, max(0L, as.integer(n)))
  if (n_show > 0L) {
    cat("\n")
    df_show <- as.data.frame(x[seq_len(n_show), , drop = FALSE])
    print(df_show, digits = digits)
    if (nr > n_show) {
      cat("# ... with ", nr - n_show, " more rows\n", sep = "")
    }
  }
  invisible(x)
}

#' @rdname print_mmpp
#' @export
#' @method print mmpp_pred
print.mmpp_pred <- function(x, ...) {
  times <- x$times
  lsp <- x$local_state_prob
  n_tot <- nrow(times)
  n_obs <- if (!is.null(times$type)) sum(times$type == "o") else sum(!is.na(times$cellx))
  n_quad <- if (!is.null(times$type)) sum(times$type == "q") else 0L
  n_aux <- if (!is.null(times$type)) sum(times$type == "p") else 0L
  n_id <- if (!is.null(times$id)) length(unique(times$id)) else 1L
  ns <- ncol(lsp)

  cat("MMPP movement path prediction\n")
  cat(
    "  Time steps  : ", n_tot, " (", n_obs, " observed",
    if (n_quad > 0L) paste0(", ", n_quad, " quad") else "",
    ", ", n_aux, " auxiliary)\n",
    sep = ""
  )
  cat("  Individuals : ", n_id, "\n", sep = "")
  if (!is.null(times$timestamp) && n_tot > 0L) {
    ts_rng <- range(times$timestamp, na.rm = TRUE)
    cat("  Time range  : ", format(ts_rng[1L]), " to ", format(ts_rng[2L]), "\n", sep = "")
  }
  cat("  Habitat     : ", ns, " cells\n", sep = "")
  if (inherits(lsp, "sparseMatrix")) {
    nnz <- length(lsp@x)
    pct <- if (n_tot * ns > 0) 100 * nnz / (as.numeric(n_tot) * as.numeric(ns)) else 0
    cat(
      "  Storage     : sparse (", class(lsp)[1L], ", ",
      formatC(pct, digits = 2L, format = "f"), "% non-zero)\n",
      sep = ""
    )
  } else {
    cat("  Storage     : dense matrix (", n_tot, " x ", ns, ")\n", sep = "")
  }
  invisible(x)
}

#' @rdname print_mmpp
#' @export
#' @method print mmpp_ddl
print.mmpp_ddl <- function(x, ...) {
  n_cells <- length(unique(x$q_r$cellx))
  np_l <- if (!is.null(x$lambda$period)) max(x$lambda$period) else 1L
  qr_tv <- "period" %in% names(x$q_r) && length(unique(x$q_r$period)) > 1L
  qm_tv <- "period" %in% names(x$q_m) && length(unique(x$q_m$period)) > 1L
  n_edges <- if (qm_tv) nrow(x$q_m) / length(unique(x$q_m$period)) else nrow(x$q_m)
  dirs <- attr(x$q_m, "directions")
  dir_str <- if (!is.null(dirs)) paste0(" (", dirs, ")") else ""

  base_keys <- c("cell", "cellx", "x", "y", "period", "timestamp", "obs", "fix")
  l_covs <- setdiff(names(x$lambda), base_keys)
  qr_covs <- setdiff(names(x$q_r), base_keys)

  cat("MMPP design data (mmpp_ddl)\n")
  cat(
    "  Habitat      : ", n_cells, " cells, ", n_edges, " directed edges", dir_str, "\n",
    sep = ""
  )
  cat(
    "  Periods      : ", np_l,
    " (q_r: ", if (qr_tv) "time-varying" else "static",
    ", q_m: ", if (qm_tv) "time-varying" else "static", ")\n",
    sep = ""
  )
  cat(
    "  Lambda covs  : ",
    if (length(l_covs) > 0L) paste(l_covs, collapse = ", ") else "(none)", "\n",
    sep = ""
  )
  cat(
    "  Q_r covs     : ",
    if (length(qr_covs) > 0L) paste(qr_covs, collapse = ", ") else "(none)", "\n",
    sep = ""
  )
  invisible(x)
}

#' @rdname print_mmpp
#' @export
#' @method print mmpp_mod
print.mmpp_mod <- function(x, ...) {
  cat("MMPP model component: ", format_mmpp_mod(x), "\n", sep = "")
  invisible(x)
}

#' @rdname print_mmpp
#' @export
#' @method print mmpp_cont
print.mmpp_cont <- function(x, ...) {
  cat("MMPP model specification (struc = \"", x$struc, "\")\n", sep = "")
  cat("  Detection (lambda) : ", format_mmpp_mod(x$lambda), "\n", sep = "")
  cat("  Residency (q_r)    : ", format_mmpp_mod(x$q_r), "\n", sep = "")
  cat("  Movement  (q_m)    : ", format_mmpp_mod(x$q_m), "\n", sep = "")
  cat(
    "  Options            : norm = ", x$norm,
    ", clip = ", x$clip, "\n",
    sep = ""
  )
  invisible(x)
}

#' @noRd
format_mmpp_mod <- function(mod) {
  f_str <- paste(deparse(mod$form), collapse = " ")
  lnk <- mod$link
  extra <- character(0L)
  if (identical(lnk, "soft_plus")) {
    extra <- c(extra, paste0("a = ", mod$a))
  } else if (identical(lnk, "logit")) {
    extra <- c(extra, paste0("L = ", mod$L), paste0("U = ", mod$U))
  }
  detail <- paste(c(paste0("link = \"", lnk, "\""), extra), collapse = ", ")
  paste0(f_str, "  [", detail, "]")
}

#' @noRd
print_mmpp_beta_block <- function(title, df, digits = 4L) {
  if (is.null(df) || nrow(df) == 0L) return(invisible(NULL))
  cat("\n", title, "\n", sep = "")
  tab <- as.data.frame(df)
  if ("parameter" %in% names(tab)) {
    rownames(tab) <- make.unique(as.character(tab$parameter))
    tab$parameter <- NULL
  }
  print(tab, digits = digits)
  invisible(NULL)
}
