#' @title Produce design data for use in fitting MMPP movement models
#' @description Builds the tables of covariates (the \emph{design data}) from which the model
#'   formulas in \code{\link{mmpp_control}} take their variables: one table for detection
#'   (\code{lambda}), one for residency (\code{q_r}) and one for movement between neighboring
#'   cells (\code{q_m}). It also works out which cells are neighbors.
#' @param sighting_data Processed sighting data returned by \code{\link{process_data}}, or
#'   \code{NULL} when constructing static design data for simulation (\code{\link{make_sim_dm}}).
#'   Every cell in which an animal was seen must be a cell of the model (not masked out).
#' @param cell_data The study area divided into cells, with the covariates that do not change
#'   over time (depth, habitat, distance to shore, ...). Either
#'   \itemize{
#'     \item a \code{SpatRaster} from \pkg{terra}: each grid cell is a cell of the model, and each
#'       layer is a covariate named by the layer name. Cells are identified by their \pkg{terra}
#'       cell number (1 at the top left, counting along rows); neighbors are set by
#'       \code{directions}; or
#'     \item an \code{sf} object of \code{POLYGON}/\code{MULTIPOLYGON}s: each polygon is a cell
#'       of the model, and each non-geometry column is a covariate, except the id column, which
#'       must have the same name as the \code{cell_name} column of the sighting data (when
#'       \code{sighting_data} is \code{NULL}, ids 1, 2, ... are created as a \code{cell} column).
#'       Polygons sharing a boundary are neighbors.
#'   }
#'   Covariates must not be missing (\code{NA}) in any cell of the model; for a raster, remove
#'   such cells with \code{rast_mask}. Layer or column names become the covariate names used in
#'   formulas.
#' @param rast_mask Optional single-layer \code{SpatRaster} on the same grid as \code{cell_data}
#'   that removes cells from the model (for instance land, for a marine species): cells where
#'   \code{rast_mask} is \code{NA} are removed, and every other cell (whatever its value, even 0)
#'   is kept. Animals cannot move into or through removed cells, and no sightings may be in
#'   them. \code{terra::ifel(cond, NA, 1)} builds one. Ignored for \code{sf} objects (leave
#'   unwanted polygons out instead).
#' @param dynamic_q Logical or character vector controlling whether movement design data are
#'   expanded across time periods to support time-varying covariates in \code{Q}. \code{FALSE}
#'   (default) keeps \code{q_r} and \code{q_m} time-invariant to minimize memory; \code{TRUE}
#'   expands both \code{q_r} and \code{q_m} by period; \code{"q_r"} or \code{"q_m"} expands only
#'   the specified component.
#' @param time_covs Optional covariates whose values change over time, such as monthly sea
#'   surface temperature or a seasonal survey-effort index. Leave as \code{NULL} if you have none.
#'   Covariates that do not change over time (depth, habitat type, ...) belong in
#'   \code{cell_data} instead. Give a single object or a named list of objects, each of which is
#'   one of:
#'   \itemize{
#'     \item a \code{SpatRaster} with one layer per period, for a covariate that varies over
#'       space and time;
#'     \item a \code{data.frame} with columns \code{period} and one or more covariates, for a
#'       covariate that varies over time only (the same value everywhere);
#'     \item a \code{data.frame} with columns \code{cell}, \code{period} and one or more
#'       covariates, for a covariate that varies over space and time.
#'   }
#'   See the section \emph{Time-varying covariates (time_covs)} below for what the periods are and
#'   exactly how to build each of these, with examples.
#' @param directions Which grid cells are neighbors (i.e. can be moved between directly) when
#'   \code{cell_data} is a \code{SpatRaster}: \code{"rook"} (default; the 4 cells sharing an
#'   edge) or \code{"queen"} (also the 4 diagonal cells). Ignored for \code{sf} objects.
#' @param debug Debugging level (1-3) for package developers.
#' @param ... Ignored arguments.
#' @section Time-varying covariates (time_covs):
#'
#'   \strong{What a period is.} The model allows covariates to change from one block of time to the
#'   next, but not within a block. These blocks are called periods. You choose them with the
#'   \code{aug_timestamp} argument of \code{\link{process_data}}, either as a step such as
#'   \code{"1 month"} or as a vector of dates where one period ends and the next begins. Periods
#'   are numbered 1, 2, 3, ... in time order: period 1 is the one containing the first sighting in
#'   the data (of any animal) and the last period is the one containing the last sighting. The
#'   number of periods therefore depends on the dates your sightings span. Run
#'   \code{\link{get_periods}(sighting_data)} to see how many periods there are and the start and
#'   end date of each; the examples below call that number \code{np}. A sighting is linked to the
#'   period it falls in, and a covariate's value for a period applies to the whole period.
#'
#'   \strong{What a cell is.} \code{cell_data} divides the study area into cells, and each cell
#'   has a number or id that a \code{time_covs} data frame uses in its \code{cell} column:
#'   \itemize{
#'     \item If \code{cell_data} is a \code{SpatRaster} (a grid), the cell number is the
#'       \pkg{terra} cell number: cells are numbered 1, 2, 3, ... across the top row from left to
#'       right, then across the second row, and so on, ending with \code{terra::ncell(cell_data)}
#'       at the bottom right. This is the same numbering as the \code{cell} column of the
#'       sighting data. \code{terra::cellFromXY(cell_data, xy)} gives the cell number of a
#'       coordinate.
#'     \item If \code{cell_data} is an \code{sf} object (polygons), the cell id is the polygon's
#'       value in the id column, which has the same name as the \code{cell_name} column given
#'       to \code{\link{process_data}}.
#'   }
#'   Cells removed from the model with \code{rast_mask} are skipped: rows for them may be
#'   left in a \code{time_covs} data frame and are ignored.
#'
#'   \strong{1. A covariate that varies over time only} (e.g. a seasonal index, or total survey
#'   effort per month). Use a \code{data.frame} with one row per period and these columns:
#'   \itemize{
#'     \item \code{period}: the period number, 1 to \code{np};
#'     \item one column per covariate, named as you want to use it in the model formulas.
#'   }
#'   So it has \code{np} rows. For example, with four monthly periods:
#'   \preformatted{season <- data.frame(
#'   period = 1:4,
#'   effort = c(10, 25, 40, 15)   # one value per period
#' )}
#'   Several covariates can share one data frame (more columns), or be given as separate data
#'   frames in the list.
#'
#'   \strong{2. A covariate that varies over space and time, as a raster} (e.g. monthly sea
#'   surface temperature maps). Use a \code{SpatRaster} with exactly \code{np} layers: layer 1
#'   holds the values for period 1, layer 2 for period 2, and so on. It must have the same grid
#'   as \code{cell_data} (same extent, resolution and coordinate system). Its layer names do not
#'   matter; the covariate gets its name from the list, as in
#'   \code{time_covs = list(sst = sst_stack)}. Combine single-period rasters into one with
#'   \code{c()}, e.g. \code{sst_stack <- c(sst_jan, sst_feb, sst_mar, sst_apr)}.
#'
#'   \strong{3. A covariate that varies over space and time, as a table.} Use a \code{data.frame}
#'   with one row per combination of cell and period and these columns:
#'   \itemize{
#'     \item \code{cell}: the cell number or id (see \emph{What a cell is} above);
#'     \item \code{period}: the period number, 1 to \code{np};
#'     \item one column per covariate.
#'   }
#'   For a grid, it has \code{terra::ncell(cell_data) * np} rows (rows for masked-out cells may be
#'   left out); for polygons, \code{nrow(cell_data) * np} rows. The rows may be in any order,
#'   because they are matched by \code{cell} and \code{period}, not by position.
#'   \code{expand.grid()} builds every combination:
#'   \preformatted{front <- expand.grid(cell = 1:terra::ncell(cell_data), period = 1:4)
#' front$front_dist <- ...   # one value per row}
#'
#'   \strong{Rules for all three.} Every period, and in case 3 every cell of the model, must have
#'   a value: missing rows and \code{NA} values are errors. Rows for periods after \code{np} are
#'   ignored. A covariate column may be numeric or, for a categorical covariate, character or
#'   factor. A covariate name may not be one already used by \code{cell_data} or another
#'   component, or one that \code{make_design_data()} adds itself (\code{cell}, \code{cellx},
#'   \code{x}, \code{y}, \code{period}, \code{timestamp}, \code{obs}, \code{fix}, or one
#'   starting with \code{from_}). If you have no sighting data, or did not use
#'   \code{aug_timestamp}, there is only one period and \code{time_covs} must be \code{NULL}.
#'
#'   \strong{Where the covariates end up.} Each covariate (in \code{cell_data} or
#'   \code{time_covs}) becomes a column of the design data frames that this function returns
#'   (see \emph{Value}), and can then be used in the formulas of the matching model components
#'   in \code{\link{mmpp_control}}: \code{lambda} (detection rate) has one row per cell and
#'   period; \code{q_r} (residency, i.e. the rate of leaving a cell) has one row per cell; and
#'   \code{q_m} (movement, i.e. which neighboring cell is moved to) has one row per possible
#'   move between neighboring cells.
#'
#'   Because each row of \code{q_m} is a move from one cell to another, each covariate is added to
#'   \code{q_m} twice: once with its own name, giving its value in the cell moved \emph{to}, and
#'   once with the prefix \code{from_}, giving its value in the cell moved \emph{from} (e.g.
#'   \code{sst} and \code{from_sst}). Habitat layers in \code{cell_data} are handled the same way.
#'
#'   Covariates in \code{cell_data} are added to all three data frames. Covariates in
#'   \code{time_covs} need a row for each period, which \code{lambda} always has but \code{q_r}
#'   and \code{q_m} have only when \code{dynamic_q} repeats their rows for each period
#'   (\code{TRUE} for both, or \code{"q_r"} / \code{"q_m"} for one). Otherwise they are left out of
#'   \code{q_r} and/or \code{q_m}, and a warning says so.
#' @return An object of class \code{mmpp_ddl}: a list of design data frames, one per model component,
#'   each holding the covariates its formula can use.
#'   \describe{
#'     \item{\code{lambda}}{Detection rate: one row per cell and period.}
#'     \item{\code{q_r}}{Residency (rate of leaving a cell): one row per cell, or per cell and period
#'       when expanded by \code{dynamic_q}.}
#'     \item{\code{q_m}}{Movement: one row per possible move between neighboring cells (columns
#'       \code{from_cellx}/\code{cellx} and \code{from_}-prefixed covariates for the cell moved from),
#'       or per move and period when expanded by \code{dynamic_q}.}
#'     \item{\code{quad_pts}}{Times and periods of the quadrature points (\code{NULL} without
#'       sighting data).}
#'   }
#' @seealso \code{\link{process_data}}, \code{\link{get_periods}}, \code{\link{mmpp_control}},
#'   \code{\link{fit_mmpp}}
#' @examples
#' library(terra)
#' # a 4 x 4 grid with one static covariate
#' grid <- rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
#' depth <- setValues(grid, 1:16)
#' names(depth) <- "depth"
#'
#' t0 <- as.POSIXct("2025-01-01", tz = "UTC")
#' sightings <- data.frame(
#'   id = c(1, 1, 1, 2, 2),
#'   timestamp = t0 + c(3, 40, 95, 10, 70) * 86400,
#'   cell = c(1, 2, 6, 9, 5)            # terra cell numbers of 'grid'
#' )
#' proc <- process_data(sightings, cell_name = "cell", aug_timestamp = "1 month")
#' get_periods(proc)                    # 4 periods (January to April)
#'
#' # a covariate that changes by month only, and one that changes by month and cell
#' effort <- data.frame(period = 1:4, effort = c(10, 25, 40, 15))
#' sst <- c(setValues(grid, rnorm(16, 10)), setValues(grid, rnorm(16, 11)),
#'          setValues(grid, rnorm(16, 13)), setValues(grid, rnorm(16, 12)))
#'
#' ddl <- make_design_data(proc, depth, dynamic_q = TRUE,
#'                         time_covs = list(effort = effort, sst = sst))
#' ddl
#' head(ddl$lambda)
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
    if (!is.null(cell_name) && !cell_name %in% names(cell_data)) {
      stop("'cell_data' must have an id column named '", cell_name, "' (the 'cell_name' given ",
           "to process_data()) holding the polygon ids used in the sighting data.", call. = FALSE)
    }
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
      bad <- obs_cells[!obs_cells %in% avail_cells]
      hint <- if (inherits(cell_data, "SpatRaster")) {
        nc <- terra::ncell(cell_data)
        if (is.numeric(bad) && all(bad >= 1 & bad <= nc & bad == round(bad))) {
          "Those cells were removed by 'rast_mask', so the animals could not have been there."
        } else {
          paste0("For a SpatRaster, the sighting cell must be a terra cell number between 1 and ",
                 nc, " (terra::cellFromXY() converts coordinates).")
        }
      } else {
        paste0("Their ids are not in the '", cell_name, "' column of 'cell_data'.")
      }
      stop("There are observed cells in the sighting data not in the cell data ",
           "(", length(bad), " cell(s); first: ", bad[1L], "). ", hint, call. = FALSE)
    }
  }
  cov_cols <- setdiff(names(q_r_base), c("cell", "cellx", "x", "y"))
  na_cov <- cov_cols[vapply(cov_cols, \(v) anyNA(q_r_base[[v]]), logical(1L))]
  if (length(na_cov)) {
    v <- na_cov[1L]
    first_cell <- q_r_base$cell[is.na(q_r_base[[v]])][1L]
    stop("'cell_data' covariate '", v, "' is missing (NA) in ", sum(is.na(q_r_base[[v]])),
         " cell(s) of the model (first: cell ", first_cell, "). ",
         if (inherits(cell_data, "SpatRaster")) {
           "Remove those cells with 'rast_mask' (cells where the mask is NA are dropped), "
         } else {
           "Remove those polygons from 'cell_data', "
         },
         "or fill in the values.", call. = FALSE)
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
                            existing = unique(c(names(q_r_base), paste0("from_", names(q_r_base)),
                                                names(q_m_base), names(lambda_data), "period")))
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
           " already used (by 'cell_data', by another 'time_covs' component, or by a column that ",
           "make_design_data() adds itself, such as 'cell', 'x', 'y', 'timestamp', 'obs' or 'fix'). ",
           "Rename the column.", call. = FALSE)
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
      if (anyNA(vals)) {
        bad <- which(is.na(vals), arr.ind = TRUE)[1L, ]
        stop("SpatRaster 'time_covs", what, "' has missing (NA) values in cells that are part of the ",
             "model (first: cell ", valid_cells[bad[1L]], " in layer/period ", bad[2L], "). Fill them in, ",
             "or remove those cells from the model with 'rast_mask'.", call. = FALSE)
      }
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
      # 'period' must hold period numbers 1, 2, ..., np (see get_periods()), not dates
      per <- x$period
      if (!is.numeric(per) || anyNA(per) || any(per != round(per))) {
        stop("data.frame 'time_covs", what, "': 'period' must contain whole period numbers ",
             "(1, 2, ..., ", np, "), not dates or labels. Use get_periods(sighting_data) to see which ",
             "dates each period number covers.", call. = FALSE)
      }
      x$period <- as.integer(per)
      if (has_cell) {
        x$cellx <- match(x$cell, valid_cells)
        if (anyNA(x$cellx)) {
          # cells of a raster grid that 'rast_mask' removed from the model are ignored; anything else
          # is an error
          in_grid <- if (inherits(cell_data, "SpatRaster")) {
            is.numeric(x$cell) & x$cell %in% seq_len(terra::ncell(cell_data))
          } else {
            rep(FALSE, nrow(x))
          }
          bad <- is.na(x$cellx) & !in_grid
          if (any(bad)) {
            stop("data.frame 'time_covs", what, "' has ", sum(bad), " row(s) whose 'cell' is not a cell ",
                 "of 'cell_data' (first: ", format(x$cell[which(bad)[1L]]), "). ",
                 if (inherits(cell_data, "SpatRaster")) {
                   paste0("For a SpatRaster, 'cell' must be a raster cell number between 1 and ",
                          terra::ncell(cell_data), ".")
                 } else {
                   "For an sf 'cell_data', 'cell' must be one of the polygon ids used in the sighting data."
                 }, call. = FALSE)
          }
          x <- x[!is.na(x$cellx), , drop = FALSE]
        }
        x$cell <- NULL
      }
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
      x <- x[x$period %in% seq_len(np), , drop = FALSE]        # rows for other periods are ignored
      for (cc in cov_cols) {
        if (anyNA(x[[cc]])) {
          i <- which(is.na(x[[cc]]))[1L]
          stop("data.frame 'time_covs", what, "': covariate '", cc, "' has missing (NA) values (first: ",
               if (has_cell) paste0("cell ", valid_cells[x$cellx[i]], ", "), "period ", x$period[i],
               "). Every cell and period in the model needs a value.", call. = FALSE)
        }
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
