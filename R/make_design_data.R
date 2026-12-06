#' @title Produce design data for use in fitting MMPP movement models
#' @param sighting_data Processed sighting data returned by \code{\link{process_data}}, or
#'   \code{NULL} when constructing static design data for simulation.
#' @param cell_data Spatial habitat data: a \code{SpatRaster} from \pkg{terra} or a
#'   \code{POLYGON}/\code{MULTIPOLYGON} \code{sf} object.
#' @param rast_mask Raster mask for inaccessible cells when \code{cell_data} is a
#'   \code{SpatRaster}. Ignored for \code{sf} objects.
#' @param dynamic_q Logical or character vector controlling whether movement design data are
#'   expanded across time periods to support time-varying covariates in \code{Q}. \code{FALSE}
#'   (default) keeps \code{q_r} and \code{q_m} time-invariant to minimize memory; \code{TRUE}
#'   expands both \code{q_r} and \code{q_m} by period; \code{"q_r"} or \code{"q_m"} expands only
#'   the specified component.
#' @param time_covs Optional time-varying covariates to merge onto \code{ddl$lambda} (and onto
#'   \code{ddl$q_r} / \code{ddl$q_m} when expanded by period). Can be either:
#'   \itemize{
#'     \item A named \code{list} of \code{SpatRaster} objects (each with \code{nlyr} equal to
#'       the number of periods and matching \code{cell_data} geometry), or
#'     \item A \code{data.frame} containing column \code{period} (for period-level covariates)
#'       or columns \code{cell} and \code{period} (for cell-by-period covariates).
#'   }
#' @param directions Adjacency directions for \code{SpatRaster} grids (\code{"rook"} or
#'   \code{"queen"}). Defaults to \code{"rook"}.
#' @param debug Debugging level (1-3) for package developers.
#' @param ... Ignored arguments.
#' @import dplyr
#' @importFrom terra compareGeom nlyr values
#' @importFrom units set_units
#' @export
make_design_data <- function(
  sighting_data = NULL,
  cell_data,
  rast_mask = NULL,
  dynamic_q = FALSE,
  time_covs = NULL,
  directions = "rook",
  debug = 0,
  ...
) {
  timestamp <- quad <- period <- NULL

  if (debug == 1) browser()

  have_sight_data <- !is.null(sighting_data)
  if (have_sight_data) {
    if (!isTRUE(attr(sighting_data, "proc_data"))) {
      stop("Sighting data must first be processed through the 'process_data(...)' function!")
    }
    cell_name <- attr(sighting_data, "cell_name")
    obs_cells <- unique(sighting_data$cell)
    obs_cells <- obs_cells[!is.na(obs_cells)]
    quad_data <- sighting_data |>
      dplyr::select(timestamp, quad, period) |>
      dplyr::filter(quad == 1) |>
      dplyr::distinct() |>
      dplyr::arrange(timestamp) |>
      dplyr::select(-quad)
    # Build canonical 1..np period table (handles single period and boundary edge cases)
    np <- max(quad_data$period, na.rm = TRUE)
    aug_times <- attr(sighting_data, "aug_times")
    if (!is.null(aug_times) && length(aug_times) >= np) {
      period_df <- dplyr::tibble(
        timestamp = aug_times[seq_len(np)],
        period = seq_len(np)
      )
    } else {
      period_df <- quad_data[!duplicated(quad_data$period), , drop = FALSE]
      period_df <- period_df[order(period_df$period), , drop = FALSE]
      if (!identical(as.integer(period_df$period), seq_len(np))) {
        period_df <- dplyr::tibble(period = seq_len(np)) |>
          dplyr::left_join(period_df, by = "period")
      }
    }
  } else {
    cell_name <- NULL
    quad_data <- NULL
    np <- 1L
    period_df <- dplyr::tibble(period = 1L)
  }

  if (debug == 2) browser()

  if (inherits(cell_data, "SpatRaster")) {
    q_list <- make_q_data_rast(cell_data, directions = directions, rast_mask = rast_mask)
  } else if (inherits(cell_data, "sf")) {
    q_list <- make_q_data_sf(cell_data, cell_name)
  } else {
    stop("'cell_data' must be a 'SpatRaster' or 'sf' object.")
  }

  q_r_base <- q_list$q_r
  q_m_base <- q_list$q_m
  ns <- nrow(q_r_base)
  E <- nrow(q_m_base)

  if (have_sight_data) {
    avail_cells <- q_r_base$cell
    if (!all(obs_cells %in% avail_cells)) {
      stop("There are observed cells in the sighting data not in the cell data!")
    }
  }

  # Expand lambda_data directly without slow many-to-many join (ordered by period, cellx)
  if (have_sight_data) {
    idx_cell <- rep(seq_len(ns), times = np)
    idx_per <- rep(seq_len(np), each = ns)
    lambda_data <- dplyr::bind_cols(
      q_r_base[idx_cell, , drop = FALSE],
      period_df[idx_per, , drop = FALSE]
    )
    lambda_data$obs <- ifelse(lambda_data$cell %in% obs_cells, 1, 0)
  } else {
    lambda_data <- q_r_base
    lambda_data$period <- 1L
    lambda_data$obs <- NA
  }
  lambda_data$fix <- NA_real_

  # Optional period expansion for q_r and/or q_m
  expand_qr <- FALSE
  expand_qm <- FALSE
  if (isTRUE(dynamic_q)) {
    expand_qr <- TRUE
    expand_qm <- TRUE
  } else if (is.character(dynamic_q)) {
    expand_qr <- "q_r" %in% dynamic_q
    expand_qm <- "q_m" %in% dynamic_q
  }

  if (expand_qr && np > 1L) {
    idx_cell <- rep(seq_len(ns), times = np)
    idx_per <- rep(seq_len(np), each = ns)
    q_r_data <- dplyr::bind_cols(
      q_r_base[idx_cell, , drop = FALSE],
      period_df[idx_per, , drop = FALSE]
    )
  } else {
    q_r_data <- q_r_base
  }

  if (expand_qm && np > 1L) {
    idx_edge <- rep(seq_len(E), times = np)
    idx_per <- rep(seq_len(np), each = E)
    q_m_data <- dplyr::bind_cols(
      q_m_base[idx_edge, , drop = FALSE],
      period_df[idx_per, , drop = FALSE]
    )
    attr(q_m_data, "directions") <- attr(q_m_base, "directions")
  } else {
    q_m_data <- q_m_base
  }

  # Attach optional time-varying covariates
  if (!is.null(time_covs)) {
    tc_df <- prepare_time_covs(time_covs, cell_data, q_r_base, np)
    has_cell_key <- "cell" %in% names(tc_df)
    key_cols <- if (has_cell_key) c("cell", "period") else "period"
    cov_cols <- setdiff(names(tc_df), key_cols)

    if (length(cov_cols)) {
      lambda_data <- dplyr::left_join(lambda_data, tc_df, by = key_cols)
      if ("period" %in% names(q_r_data)) {
        q_r_data <- dplyr::left_join(q_r_data, tc_df, by = key_cols)
      }
      if ("period" %in% names(q_m_data)) {
        if (has_cell_key) {
          q_m_data <- dplyr::left_join(q_m_data, tc_df, by = c("cell", "period"))
          tc_from <- tc_df
          names(tc_from)[names(tc_from) == "cell"] <- "from_cell"
          for (cn in cov_cols) {
            names(tc_from)[names(tc_from) == cn] <- paste0("from_", cn)
          }
          q_m_data <- dplyr::left_join(q_m_data, tc_from, by = c("from_cell", "period"))
        } else {
          q_m_data <- dplyr::left_join(q_m_data, tc_df, by = "period")
        }
      }
    }
  }

  out <- list(
    lambda = lambda_data,
    q_r = q_r_data,
    q_m = q_m_data,
    quad_pts = quad_data
  )
  class(out) <- c("mmpp_ddl", "list")

  if (debug == 3) browser()

  out
}

#' @noRd
prepare_time_covs <- function(time_covs, cell_data, q_r_base, np) {
  if (is.data.frame(time_covs)) {
    if (!"period" %in% names(time_covs)) {
      stop("'time_covs' data frame must contain a 'period' column.")
    }
    return(dplyr::as_tibble(time_covs))
  }
  if (is.list(time_covs) && length(time_covs) > 0L &&
      all(vapply(time_covs, inherits, logical(1L), what = "SpatRaster"))) {
    if (!inherits(cell_data, "SpatRaster")) {
      stop("SpatRaster 'time_covs' requires 'cell_data' to also be a SpatRaster.")
    }
    cov_names <- names(time_covs)
    if (is.null(cov_names) || any(!nzchar(cov_names))) {
      stop("SpatRaster list 'time_covs' must be named.")
    }
    valid_cells <- q_r_base$cell
    ns <- length(valid_cells)
    res <- dplyr::tibble(
      cell = rep(valid_cells, times = np),
      period = rep(seq_len(np), each = ns)
    )
    for (nm in cov_names) {
      r <- time_covs[[nm]]
      if (!terra::compareGeom(cell_data, r, stopOnError = FALSE)) {
        stop("SpatRaster 'time_covs$", nm, "' must share geometry with 'cell_data'.")
      }
      if (terra::nlyr(r) != np) {
        stop(
          "SpatRaster 'time_covs$", nm, "' has ", terra::nlyr(r),
          " layers, expected ", np, " (number of periods)."
        )
      }
      vals <- terra::values(r, mat = TRUE)[valid_cells, , drop = FALSE]
      res[[nm]] <- as.vector(vals)
    }
    return(res)
  }
  stop("'time_covs' must be a data.frame (with 'period') or a named list of SpatRasters.")
}
