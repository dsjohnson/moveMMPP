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
#' @param time_covs Optional covariates that change over time, i.e. take a value for each period
#'   (covariates that do not change over time belong in \code{cell_data}). Temporal and
#'   spatio-temporal covariates can be given together, as a single object or as a named list of them:
#'   \itemize{
#'     \item A \code{SpatRaster} with \strong{one layer per period} (\code{nlyr} equal to the number of
#'       periods): a spatio-temporal covariate, the layer being the value in that period. Must share
#'       geometry with \code{cell_data}.
#'     \item A \code{data.frame} with \code{period} only: a temporal (non-spatial) covariate, one value
#'       per period.
#'     \item A \code{data.frame} with \code{cell} and \code{period}: a spatio-temporal covariate.
#'   }
#'   A single-layer \code{SpatRaster} or a \code{data.frame} without \code{period} is an error, as is
#'   any \code{time_covs} when there is only one period (no \code{sighting_data}, or no
#'   \code{aug_timestamp} breaks): such covariates do not change over time and belong in
#'   \code{cell_data}. A \code{data.frame} component must cover every period and, if it has \code{cell}, every cell of
#'   \code{cell_data}; rows for other cells or periods are ignored. Covariate names must not repeat those of
#'   \code{cell_data} or of another component.
#'
#'   Each covariate (in \code{cell_data} or \code{time_covs}) becomes a column of the design data frames that this function returns (see
#'   \emph{Value}), which hold the covariates available to the formulas of the matching model
#'   components in \code{\link{mmpp_control}}: \code{lambda} (detection rate) has one row per cell
#'   and period; \code{q_r} (residency, i.e. the rate of leaving a cell) has one row per cell; and
#'   \code{q_m} (movement, i.e. which neighbouring cell is moved to) has one row per possible move
#'   between neighbouring cells.
#'
#'   Because each row of \code{q_m} is a move from one cell to another, each covariate is added to
#'   \code{q_m} twice: once with its own name, giving its value in the cell moved \emph{to}, and once
#'   with the prefix \code{from_}, giving its value in the cell moved \emph{from} (e.g. \code{sst} and
#'   \code{from_sst}). Habitat layers in \code{cell_data} are handled the same way.
#'
#'   Covariates in \code{cell_data} are added to all three data frames. Covariates in
#'   \code{time_covs} need a row for each period, which \code{lambda} always has but
#'   \code{q_r} and \code{q_m} have only when \code{dynamic_q} repeats their rows for each period
#'   (\code{TRUE} for both, or \code{"q_r"} / \code{"q_m"} for one). Otherwise these covariates are
#'   left out of \code{q_r} and/or \code{q_m}, and a warning says so.
#' @param directions Adjacency directions for \code{SpatRaster} grids (\code{"rook"} or
#'   \code{"queen"}). Defaults to \code{"rook"}.
#' @param debug Debugging level (1-3) for package developers.
#' @param ... Ignored arguments.
#' @return An object of class \code{mmpp_ddl}: a list of design data frames, one per model component,
#'   each holding the covariates its formula can use.
#'   \describe{
#'     \item{\code{lambda}}{Detection rate: one row per cell and period.}
#'     \item{\code{q_r}}{Residency (rate of leaving a cell): one row per cell, or per cell and period
#'       when expanded by \code{dynamic_q}.}
#'     \item{\code{q_m}}{Movement: one row per possible move between neighbouring cells (columns
#'       \code{from_cellx}/\code{cellx} and \code{from_}-prefixed covariates for the cell moved from),
#'       or per move and period when expanded by \code{dynamic_q}.}
#'     \item{\code{quad_pts}}{Times and periods of the quadrature points (\code{NULL} without
#'       sighting data).}
#'   }
#' @importFrom terra compareGeom nlyr values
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

  # Attach optional spatial, temporal and spatio-temporal covariates
  if (!is.null(time_covs)) {
    tc <- prepare_time_covs(time_covs, cell_data, q_r_base, np,
                            existing = unique(c(names(q_r_base), "period")))
    lambda_data <- merge_time_covs(lambda_data, tc, edges = FALSE)
    q_r_data <- merge_time_covs(q_r_data, tc, edges = FALSE)
    q_m_data <- merge_time_covs(q_m_data, tc, edges = TRUE)
    attr(q_m_data, "directions") <- attr(q_m_base, "directions")

    # time-varying covariates can only enter design data that has one row per period
    tcols <- unique(c(setdiff(names(tc$temporal), "period"),
                      setdiff(names(tc$spatemp), c("cellx", "period"))))
    if (length(tcols)) {
      miss <- character(0)
      if (!tcols[1] %in% names(q_r_data)) miss <- c(miss, "q_r")
      if (!tcols[1] %in% names(q_m_data)) miss <- c(miss, "q_m")
      if (length(miss)) {
        warning("time-varying 'time_covs' (", paste(tcols, collapse = ", "), ") left out of the ",
                paste0("'", miss, "'", collapse = " and "),
                " design data (one row per cell or move, not per period); set dynamic_q = TRUE (or include ",
                paste0("\"", miss, "\"", collapse = " / "), ") to add them.", call. = FALSE)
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
# Sort the components of 'time_covs' into two tables, each complete over the accessible cells and the
# periods (np):
#   $temporal one row per period           (key: period)         -- non-spatial temporal covariates
#   $spatemp  one row per cell and period  (keys: cellx, period) -- spatio-temporal covariates
# Covariates that do not change over time belong in 'cell_data' and are rejected here.
# 'cellx' is the row index of the cell in the design data (1..ns), which every design table carries, so the
# tables join on integers whatever the cell identifiers are ('cell' ids for rasters, 'cellx' for sf).
# 'existing' are the column names already in the design data (habitat covariates, cell, x, y, ...), which
# a covariate name must not repeat.
prepare_time_covs <- function(time_covs, cell_data, q_r_base, np, existing = character(0)) {
  if (np == 1L) {
    stop("'time_covs' is for covariates that change over time, but there is only one period (no ",
         "'sighting_data', or no 'aug_timestamp' breaks in process_data()). Covariates that do not ",
         "change over time belong in 'cell_data'.", call. = FALSE)
  }
  valid_cells <- q_r_base$cell
  ns <- length(valid_cells)
  out <- list(
    temporal = dplyr::tibble(period = seq_len(np)),
    spatemp = dplyr::tibble(cellx = rep(seq_len(ns), times = np), period = rep(seq_len(np), each = ns))
  )

  # a single SpatRaster or data.frame is a list of one component
  if (inherits(time_covs, "SpatRaster") || is.data.frame(time_covs)) time_covs <- list(time_covs)
  if (!is.list(time_covs) || !length(time_covs)) {
    stop("'time_covs' must be a SpatRaster, a data.frame, or a list of SpatRasters and/or data.frames.")
  }
  comp_names <- names(time_covs)
  if (is.null(comp_names)) comp_names <- rep("", length(time_covs))

  seen <- character(0)
  add_names <- function(nms, what) {
    clash <- intersect(nms, c(existing, seen))
    if (length(clash)) {
      stop("'time_covs' ", what, ": covariate name(s) ", paste0("'", clash, "'", collapse = ", "),
           " already used (in 'cell_data' or another 'time_covs' component).", call. = FALSE)
    }
    if (anyDuplicated(nms)) stop("'time_covs' ", what, ": duplicated covariate names.", call. = FALSE)
    seen <<- c(seen, nms)
  }

  for (k in seq_along(time_covs)) {
    x <- time_covs[[k]]
    nm <- comp_names[k]
    what <- if (nzchar(nm)) paste0("$", nm) else paste0("[[", k, "]]")

    if (inherits(x, "SpatRaster")) {
      if (!inherits(cell_data, "SpatRaster")) {
        stop("SpatRaster 'time_covs' requires 'cell_data' to also be a SpatRaster.", call. = FALSE)
      }
      if (!terra::compareGeom(cell_data, x, stopOnError = FALSE)) {
        stop("SpatRaster 'time_covs", what, "' must share geometry with 'cell_data'.", call. = FALSE)
      }
      nl <- terra::nlyr(x)
      cov_name <- if (nzchar(nm)) nm else if (nl == 1L) names(x) else
        stop("Multi-layer SpatRaster 'time_covs", what, "' must be named in the 'time_covs' list.", call. = FALSE)
      if (nl != np) {
        if (nl == 1L) {
          stop("SpatRaster 'time_covs", what, "' has a single layer. 'time_covs' is for covariates that ",
               "change over time (one layer for each of the ", np, " periods); a covariate that does not ",
               "belongs in 'cell_data', e.g. cell_data = c(cell_data, x).", call. = FALSE)
        }
        stop("SpatRaster 'time_covs", what, "' has ", nl, " layers; expected ", np,
             " (one per period).", call. = FALSE)
      }
      vals <- terra::values(x, mat = TRUE)[valid_cells, , drop = FALSE]
      add_names(cov_name, what)
      out$spatemp[[cov_name]] <- as.vector(vals)         # column-major: cells within periods

    } else if (is.data.frame(x)) {
      x <- as.data.frame(x)
      has_cell <- "cell" %in% names(x)
      has_per <- "period" %in% names(x)
      if (!has_per) {
        if (has_cell) {
          stop("data.frame 'time_covs", what, "' has a 'cell' column but no 'period' column. 'time_covs' ",
               "is for covariates that change over time; a covariate that does not belongs in ",
               "'cell_data' (a column of the sf object, or a layer of the SpatRaster).", call. = FALSE)
        }
        stop("data.frame 'time_covs", what, "' must contain a 'period' column (temporal covariates), ",
             "or 'cell' and 'period' columns (spatio-temporal covariates).", call. = FALSE)
      }
      cov_cols <- setdiff(names(x), c("cell", "period"))
      if (!length(cov_cols)) next
      add_names(cov_cols, what)
      tab <- if (has_cell) "spatemp" else "temporal"
      if (has_cell) {
        x$cellx <- match(x$cell, valid_cells)
        if (anyNA(x$cellx)) {
          stop("data.frame 'time_covs", what, "' has ", sum(is.na(x$cellx)),
               " row(s) for cells that are not in 'cell_data' (or are masked out).", call. = FALSE)
        }
        x$cell <- NULL
      }
      x$period <- as.integer(x$period)
      keys <- c(if (has_cell) "cellx", "period")
      if (anyDuplicated(x[, keys, drop = FALSE])) {
        stop("data.frame 'time_covs", what, "' has duplicated ", paste(keys, collapse = "/"), " rows.",
             call. = FALSE)
      }
      # every accessible cell / period must be covered (rows for other cells or periods are ignored)
      key_str <- function(d) do.call(paste, c(lapply(keys, function(k) as.character(d[[k]])), sep = "\r"))
      miss <- !key_str(out[[tab]]) %in% key_str(x)
      if (any(miss)) {
        ex <- out[[tab]][which(miss)[1L], keys, drop = FALSE]
        if ("cellx" %in% keys) ex$cell <- valid_cells[ex$cellx]
        stop("data.frame 'time_covs", what, "' does not cover every ",
             paste(keys, collapse = " x "), " (first missing: ",
             paste(names(ex), unlist(lapply(ex, as.character)), sep = " = ", collapse = ", "), ").",
             call. = FALSE)
      }
      out[[tab]] <- dplyr::left_join(out[[tab]], x[, c(keys, cov_cols), drop = FALSE], by = keys)

    } else {
      stop("'time_covs", what, "' must be a SpatRaster or a data.frame.", call. = FALSE)
    }
  }

  # drop tables without covariates
  key_of <- list(temporal = "period", spatemp = c("cellx", "period"))
  for (tab in names(out)) if (ncol(out[[tab]]) == length(key_of[[tab]])) out[tab] <- list(NULL)
  out
}

#' @noRd
# Join the tables of prepare_time_covs() onto one design data table, if it has one row per period
# ('period' column). On the edge table (q_m) each
# covariate is added for the cell moved to ('cov') and the cell moved from ('from_cov'), as for 'cell_data'.
merge_time_covs <- function(d, tc, edges = FALSE) {
  has_per <- "period" %in% names(d)
  join_cell <- function(d, tab, keys) {
    d <- dplyr::left_join(d, tab, by = keys)
    if (edges) {
      from <- tab
      cov_cols <- setdiff(names(from), keys)
      names(from)[match(cov_cols, names(from))] <- paste0("from_", cov_cols)
      names(from)[names(from) == "cellx"] <- "from_cellx"
      d <- dplyr::left_join(d, from, by = sub("^cellx$", "from_cellx", keys))
    }
    d
  }
  if (has_per && !is.null(tc$temporal)) d <- dplyr::left_join(d, tc$temporal, by = "period")
  if (has_per && !is.null(tc$spatemp)) d <- join_cell(d, tc$spatemp, c("cellx", "period"))
  d
}
