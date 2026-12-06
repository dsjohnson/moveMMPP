#' @title Plot Limiting Utilization Distribution
#' @description Plot a limiting utilization distribution (or derived cell surface) returned
#'   by \code{\link{get_lim_ud}}.
#' @param x An object of class \code{"mmpp_ud"} returned by \code{\link{get_lim_ud}}.
#' @param col Optional column name in \code{x} to plot. Defaults to \code{"ud"} if present,
#'   otherwise the first non-coordinate column (e.g., \code{"hpd_95"}).
#' @param trans Transformation for plotted values: \code{"identity"} (default),
#'   \code{"log"}, \code{"log10"}, \code{"log2"}, a function (e.g., \code{log}), or another
#'   ggplot2 scale transform name.
#' @param obs Optional data frame (with columns \code{x} and \code{y}) or \code{sf} point
#'   object of observed locations to overlay.
#' @param ddl Optional design data list from \code{\link{make_design_data}} (only needed if
#'   \code{x} lacks \code{x} and \code{y} columns).
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_tile}}.
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{get_lim_ud}}, \code{\link{plot.mmpp_fit}}, \code{\link{plot.mmpp_pred}}
#' @export
#' @method plot mmpp_ud
plot.mmpp_ud <- function(
  x,
  col = NULL,
  trans = "identity",
  obs = NULL,
  ddl = NULL,
  ...
) {
  trans_name <- if (is.symbol(substitute(trans))) deparse(substitute(trans)) else NULL
  plot_mmpp_ud_impl(
    x = x,
    col = col,
    trans = trans,
    trans_name = trans_name,
    obs = obs,
    ddl = ddl,
    ...
  )
}

#' @title Plot Fitted MMPP Movement Model
#' @description Plot spatial surfaces derived from a fitted MMPP model returned by
#'   \code{\link{fit_mmpp}}: the limiting utilization distribution (\code{"ud"}), cell
#'   detection rate (\code{"detection"}), expected cell residence time (\code{"residence"}),
#'   or total cell leaving rate (\code{"rate"}).
#' @param x An object of class \code{"mmpp_fit"} returned by \code{\link{fit_mmpp}}.
#' @param what Character string specifying what to plot: \code{"ud"} (default),
#'   \code{"detection"} (cell detection rate \eqn{\lambda_{i,p}}), \code{"residence"}
#'   (\eqn{-1 / Q_{ii}}), or \code{"rate"} (\eqn{-Q_{ii}}).
#' @param period Period index (1-based) to display when \code{lambda} or \code{Q} is
#'   time-varying. Defaults to \code{1L}.
#' @param trans Transformation for plotted values: \code{"identity"} (default),
#'   \code{"log"}, \code{"log10"}, \code{"log2"}, a function, or a ggplot2 transform name.
#' @param hpd Optional probability (e.g., \code{0.95}) passed to \code{\link{get_lim_ud}}
#'   when \code{what = "ud"}.
#' @param obs Optional data frame (with \code{x}, \code{y}) or \code{sf} points to overlay.
#' @param clip Logical. Passed to \code{\link{get_lim_ud}} and \code{\link{get_Q}}. Defaults
#'   to \code{TRUE}.
#' @param method Optional method passed to \code{\link{get_lim_ud}} when \code{what = "ud"}.
#' @param ddl Optional design data list from \code{\link{make_design_data}} (only needed if
#'   \code{x$data_list$cell_map} lacks \code{x} and \code{y}).
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_tile}}.
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{fit_mmpp}}, \code{\link{plot.mmpp_ud}}, \code{\link{plot.mmpp_pred}}
#' @export
#' @method plot mmpp_fit
plot.mmpp_fit <- function(
  x,
  what = c("ud", "detection", "residence", "rate"),
  period = 1L,
  trans = "identity",
  hpd = NULL,
  obs = NULL,
  clip = TRUE,
  method = NULL,
  ddl = NULL,
  ...
) {
  what <- match.arg(what)
  trans_name <- if (is.symbol(substitute(trans))) deparse(substitute(trans)) else NULL

  if (what == "ud") {
    ud <- get_lim_ud(x, period = period, hpd = hpd, clip = clip, method = method)
    col_use <- if (!is.null(hpd)) paste0("hpd_", round(hpd[1L] * 100, 0)) else "ud"
    return(plot_mmpp_ud_impl(
      x = ud,
      col = col_use,
      trans = trans,
      trans_name = trans_name,
      obs = obs,
      ddl = ddl,
      ...
    ))
  }

  coords <- extract_mmpp_fit_cells(x, ddl)
  if (what == "detection") {
    dl <- x$data_list
    lp <- extract_linpreds(x$par, dl)
    np_l <- if (!is.null(dl$np_l)) dl$np_l else dl$np
    p_idx <- if (np_l == 1L) 1L else as.integer(period)
    if (p_idx < 1L || p_idx > np_l) stop("'period' out of range [1, ", np_l, "].", call. = FALSE)
    L_mat <- load_L(
      period_l = dl$period_l,
      cell_l = dl$cell_l,
      fix_l = dl$fix_l,
      Xb_l = lp$Xb_l,
      ns = dl$ns,
      np = np_l,
      link_l = link_code(dl$link_l),
      a_l = dl$a_l,
      l_l = if (!is.null(dl$l_l)) dl$l_l else 0,
      u_l = if (!is.null(dl$u_l)) dl$u_l else 0
    )
    vals <- as.numeric(L_mat[, p_idx])
    base_label <- "Detection rate"
  } else {
    Q <- get_Q(x, period = period, clip = clip)
    leaving_rate <- -as.numeric(Matrix::diag(Q))
    if (what == "residence") {
      vals <- ifelse(leaving_rate > 0, 1 / leaving_rate, NA_real_)
      base_label <- "E[residence]"
    } else {
      vals <- leaving_rate
      base_label <- "Leaving rate"
    }
  }

  surf <- data.frame(x = coords$x, y = coords$y, val = vals)
  plot_mmpp_tile_surface(
    df = surf,
    coords = coords,
    base_label = base_label,
    trans = trans,
    trans_name = trans_name,
    obs = obs,
    ...
  )
}

#' @title Plot MMPP Design Data
#' @description Plot a habitat covariate surface (or admissible domain) from a
#'   \code{\link{make_design_data}} object, optionally highlighting observed sighting cells.
#' @param x An object of class \code{"mmpp_ddl"} returned by \code{\link{make_design_data}}.
#' @param col Optional covariate column name in \code{x$lambda} to plot. Defaults to the first
#'   covariate column if present.
#' @param period Period index (1-based) to display. Defaults to \code{1L}.
#' @param show_obs Logical. Highlight cells where sightings occurred (\code{obs == 1})?
#'   Defaults to \code{TRUE}.
#' @param trans Transformation for covariate fill values: \code{"identity"} (default),
#'   \code{"log"}, \code{"log10"}, \code{"log2"}, a function, or a ggplot2 transform name.
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_tile}}.
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{make_design_data}}, \code{\link{plot.mmpp_fit}}, \code{\link{plot.mmpp_pred}}
#' @export
#' @method plot mmpp_ddl
plot.mmpp_ddl <- function(
  x,
  col = NULL,
  period = 1L,
  show_obs = TRUE,
  trans = "identity",
  ...
) {
  trans_name <- if (is.symbol(substitute(trans))) deparse(substitute(trans)) else NULL
  lam <- as.data.frame(x$lambda)
  if (!all(c("x", "y") %in% names(lam))) {
    stop("'x$lambda' must contain 'x' and 'y' cell coordinates.", call. = FALSE)
  }
  if ("period" %in% names(lam)) {
    lam <- lam[lam$period == as.integer(period), , drop = FALSE]
    if (nrow(lam) == 0L) stop("No rows found for period = ", period, ".", call. = FALSE)
  }
  if ("cellx" %in% names(lam)) {
    lam <- lam[order(lam$cellx), , drop = FALSE]
  }

  cov_cols <- setdiff(names(lam), c("cell", "cellx", "x", "y", "period", "timestamp", "obs", "fix"))
  if (is.null(col)) {
    col_use <- if (length(cov_cols) > 0L) cov_cols[1L] else NULL
  } else {
    if (!is.character(col) || length(col) != 1L || !(col %in% names(lam))) {
      stop("'col' ('", paste(col, collapse = ", "), "') not found in 'x$lambda'.", call. = FALSE)
    }
    col_use <- col
  }

  cell_res <- mmpp_infer_cell_res(lam)
  dx <- cell_res[1L]
  dy <- cell_res[2L]

  y <- val <- NULL
  p <- ggplot2::ggplot()

  if (!is.null(col_use)) {
    tr <- mmpp_apply_surface_transform(lam[[col_use]], col_use, trans, trans_name)
    surf <- data.frame(x = lam$x, y = lam$y, val = tr$val)
    p <- p +
      ggplot2::geom_tile(
        data = surf,
        mapping = ggplot2::aes(x = x, y = y, fill = val),
        width = dx,
        height = dy,
        ...
      ) +
      ggplot2::scale_fill_viridis_c(
        name = tr$label,
        option = "viridis",
        transform = tr$scale_trans,
        na.value = "grey94",
        guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4.5, "lines"))
      )
  } else {
    p <- p +
      ggplot2::geom_tile(
        data = lam,
        mapping = ggplot2::aes(x = x, y = y),
        width = dx,
        height = dy,
        fill = "grey92",
        ...
      )
  }

  if (isTRUE(show_obs) && "obs" %in% names(lam) && any(lam$obs == 1, na.rm = TRUE)) {
    obs_df <- lam[!is.na(lam$obs) & lam$obs == 1, c("x", "y"), drop = FALSE]
    p <- p +
      ggplot2::geom_point(
        data = obs_df,
        mapping = ggplot2::aes(x = x, y = y),
        shape = 21,
        fill = "white",
        color = "grey20",
        size = 1.6,
        stroke = 0.4,
        alpha = 0.85
      )
  }

  p +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "x", y = "y") +
    ggplot2::theme_minimal()
}

#' @noRd
plot_mmpp_ud_impl <- function(
  x,
  col = NULL,
  trans = "identity",
  trans_name = NULL,
  obs = NULL,
  ddl = NULL,
  ...
) {
  df <- as.data.frame(x)
  coords <- extract_mmpp_ud_coords(df, ddl)

  key_cols <- c("cell", "cellx", "x", "y")
  cand_cols <- setdiff(names(df), key_cols)
  if (!is.null(col)) {
    if (!is.character(col) || length(col) != 1L || !(col %in% names(df))) {
      stop("'col' ('", paste(col, collapse = ", "), "') not found in 'x'.", call. = FALSE)
    }
    col_use <- col
  } else if ("ud" %in% cand_cols) {
    col_use <- "ud"
  } else if (length(cand_cols) >= 1L) {
    col_use <- cand_cols[1L]
  } else {
    stop("No value column found in 'x'.", call. = FALSE)
  }

  base_label <- if (identical(col_use, "ud")) "UD" else col_use
  surf <- data.frame(x = coords$x, y = coords$y, val = df[[col_use]][coords$idx])
  plot_mmpp_tile_surface(
    df = surf,
    coords = coords,
    base_label = base_label,
    trans = trans,
    trans_name = trans_name,
    obs = obs,
    ...
  )
}

#' @noRd
plot_mmpp_tile_surface <- function(df, coords, base_label, trans, trans_name, obs = NULL, ...) {
  cell_res <- mmpp_infer_cell_res(coords)
  dx <- cell_res[1L]
  dy <- cell_res[2L]
  tr <- mmpp_apply_surface_transform(df$val, base_label, trans, trans_name)
  df$val <- tr$val

  x <- y <- val <- NULL
  p <- ggplot2::ggplot() +
    ggplot2::geom_tile(
      data = df,
      mapping = ggplot2::aes(x = x, y = y, fill = val),
      width = dx,
      height = dy,
      ...
    ) +
    ggplot2::scale_fill_viridis_c(
      name = tr$label,
      option = "viridis",
      transform = tr$scale_trans,
      na.value = "grey94",
      guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4.5, "lines"))
    )

  obs_df <- mmpp_prepare_obs_overlay(obs)
  if (!is.null(obs_df) && nrow(obs_df) > 0L) {
    p <- p +
      ggplot2::geom_point(
        data = obs_df,
        mapping = ggplot2::aes(x = x, y = y),
        shape = 21,
        fill = "white",
        color = "grey20",
        size = 1.5,
        stroke = 0.4,
        alpha = 0.75
      )
  }

  p +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "x", y = "y") +
    ggplot2::theme_minimal()
}

#' @noRd
extract_mmpp_ud_coords <- function(df, ddl = NULL) {
  if (all(c("x", "y") %in% names(df))) {
    return(list(x = df$x, y = df$y, idx = seq_len(nrow(df))))
  }
  if (!is.null(ddl) && is.list(ddl) && !is.null(ddl$q_r)) {
    qr <- as.data.frame(ddl$q_r[!duplicated(ddl$q_r$cellx), , drop = FALSE])
    if (all(c("x", "y") %in% names(qr))) {
      if ("cellx" %in% names(df) && "cellx" %in% names(qr)) {
        m <- match(df$cellx, qr$cellx)
        keep <- !is.na(m)
        return(list(x = qr$x[m[keep]], y = qr$y[m[keep]], idx = which(keep)))
      }
      if ("cell" %in% names(df) && "cell" %in% names(qr)) {
        m <- match(df$cell, qr$cell)
        keep <- !is.na(m)
        return(list(x = qr$x[m[keep]], y = qr$y[m[keep]], idx = which(keep)))
      }
    }
  }
  stop(
    "Cell coordinates ('x', 'y') not found in 'x'. ",
    "Re-run fit_mmpp() / get_lim_ud() or pass 'ddl'.",
    call. = FALSE
  )
}

#' @noRd
extract_mmpp_fit_cells <- function(fit, ddl = NULL) {
  cm <- fit$data_list$cell_map
  if (!is.null(cm) && all(c("x", "y") %in% names(cm))) {
    cm <- as.data.frame(cm)
    if ("cellx" %in% names(cm)) cm <- cm[order(cm$cellx), , drop = FALSE]
    return(cm)
  }
  if (!is.null(ddl) && is.list(ddl) && !is.null(ddl$q_r)) {
    qr <- as.data.frame(ddl$q_r[!duplicated(ddl$q_r$cellx), , drop = FALSE])
    if (all(c("x", "y") %in% names(qr))) {
      if ("cellx" %in% names(qr)) qr <- qr[order(qr$cellx), , drop = FALSE]
      return(qr)
    }
  }
  stop(
    "Cell coordinates ('x', 'y') not found in 'x$data_list$cell_map'. ",
    "Re-run fit_mmpp() or pass 'ddl'.",
    call. = FALSE
  )
}

#' @noRd
mmpp_apply_surface_transform <- function(val, base_label, trans = "identity", trans_name = NULL) {
  scale_trans <- "identity"
  label <- base_label

  if (is.function(trans)) {
    val_new <- suppressWarnings(trans(val))
    val_new[!is.finite(val_new)] <- NA_real_
    if (any(!is.na(val)) && all(is.na(val_new))) {
      warning("All values became non-finite after applying transformation.", call. = FALSE)
    }
    val <- val_new
    if (!is.null(trans_name)) {
      label <- paste0(trans_name, "(", base_label, ")")
    }
  } else if (is.character(trans) && length(trans) == 1L && trans %in% c("log", "log10", "log2")) {
    log_fun <- switch(trans, log = log, log10 = log10, log2 = log2)
    pos <- !is.na(val) & val > 0
    if (any(!is.na(val)) && !any(pos)) {
      warning(
        "No positive values to take ", trans,
        "() of (values may already be log-transformed).",
        call. = FALSE
      )
    }
    val_new <- rep(NA_real_, length(val))
    val_new[pos] <- log_fun(val[pos])
    val <- val_new
    label <- paste0(trans, "(", base_label, ")")
  } else {
    scale_trans <- trans
  }

  list(val = val, label = label, scale_trans = scale_trans)
}
