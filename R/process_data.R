#' @title Process MMPP movement detection data for model fitting
#' @description Checks and sorts the sighting data, assigns each sighting to a time period, and
#'   adds the bookkeeping columns that \code{\link{make_design_data}} and \code{\link{fit_mmpp}}
#'   need. This is the first step of every analysis.
#' @param data Detection data: a \code{data.frame} (or tibble) with one row per sighting and
#'   these columns:
#'   \itemize{
#'     \item \code{id}: which animal was seen (any type; e.g. a number or a tag name);
#'     \item \code{timestamp}: when it was seen, as a date-time (\code{POSIXct}). Convert
#'       text or \code{Date} values first, e.g. with \code{as.POSIXct(x, tz = "UTC")};
#'     \item the column named by \code{cell_name}: where it was seen, i.e. the cell of
#'       \code{cell_data} (see \code{\link{make_design_data}}). For a \code{SpatRaster} this is
#'       the \pkg{terra} cell number (\code{terra::cellFromXY(cell_data, xy)} converts
#'       coordinates); for \code{sf} polygons it is the polygon id.
#'   }
#'   Missing values are not allowed in these columns. Other columns are ignored. Animals with
#'   only one sighting are removed with a warning.
#' @param cell_name Character. The name of the column of \code{data} holding the cell of each
#'   sighting. When \code{cell_data} is an \code{sf} object, its id column must have the same
#'   name.
#' @param aug_timestamp Optional. Splits time into periods, so that covariates and rates can
#'   change from one period to the next. Either a step accepted by \code{seq.POSIXt(by = )},
#'   e.g. \code{"1 month"} or \code{"15 days"}, or a \code{POSIXct} vector of the dates at which
#'   one period ends and the next begins. \code{NULL} (default) gives a single period. See
#'   \emph{Details}.
#' @param time_unit Unit in which the elapsed-time columns (\code{time}, \code{elapse},
#'   \code{delta}) are expressed, and therefore the time unit of every rate the fitted model
#'   reports (detection rates, movement rates, \code{\link{get_Q}}, residence times): one of
#'   \code{"secs"}, \code{"mins"}, \code{"hours"}, \code{"days"} or \code{"weeks"}. The choice
#'   does not change the fitted model, only the scale on which rates are reported (a rate of
#'   2.4 per day is 0.1 per hour), but it is recorded and checked later:
#'   \code{\link{predict_mmpp}} stops if its \code{data} were processed with a different unit
#'   from the data used in \code{\link{fit_mmpp}}. If \code{NULL} (default), the
#'   \code{"time_unit"} attribute of \code{data} is used when there is one (data simulated by
#'   \code{\link{sim_mmpp}} carry it), and \code{"days"} otherwise.
#' @details \strong{Periods.} With a step such as \code{"1 month"}, period boundaries are placed
#'   every month from the start of the month of the first sighting to the end of the month of the
#'   last sighting (calendar-aligned with \code{lubridate::floor_date}/\code{ceiling_date}). With a
#'   vector of dates, the boundaries are the dates that fall between the first and last sighting.
#'   Periods are numbered 1, 2, ... in time order; period 1 contains the first sighting in the
#'   data (of any animal). A sighting exactly on a boundary belongs to the earlier period.
#'   \code{\link{get_periods}} lists the periods and their dates; this numbering is the one used
#'   by \code{time_covs} in \code{\link{make_design_data}} and by the \code{period} argument of
#'   \code{\link{get_Q}}, \code{\link{get_lim_ud}} and the plot methods.
#'
#'   Each period boundary that falls between an animal's first and last sighting is inserted
#'   into that animal's track as an extra row with \code{cell = NA} and \code{quad = 1}, so the
#'   likelihood can switch rates at that time.
#' @return A tibble, sorted by animal and time, with one row per sighting plus the inserted
#'   period-boundary rows, and columns
#'   \describe{
#'     \item{\code{id}, \code{timestamp}}{as in \code{data};}
#'     \item{\code{period}}{period number of the row;}
#'     \item{\code{cell}}{the cell (renamed from \code{cell_name}); \code{NA} for inserted
#'       period-boundary rows;}
#'     \item{\code{quad}}{1 for inserted rows and for the very first and last time in the data,
#'       0 otherwise;}
#'     \item{\code{idx}}{animal index 1, 2, ...;}
#'     \item{\code{time}}{time since the first sighting in the data, in \code{time_unit};}
#'     \item{\code{elapse}}{time since the animal's first sighting;}
#'     \item{\code{delta}}{time since the animal's previous row (\code{NA} on its first row).}
#'   }
#'   Attributes record \code{cell_name}, \code{time_unit} and the period boundaries
#'   (\code{aug_times}). Pass the result unchanged to \code{\link{make_design_data}} and
#'   \code{\link{fit_mmpp}}.
#' @seealso \code{\link{get_periods}}, \code{\link{make_design_data}}, \code{\link{fit_mmpp}}
#' @examples
#' t0 <- as.POSIXct("2025-01-01", tz = "UTC")
#' sightings <- data.frame(
#'   id = c("A", "A", "A", "B", "B"),
#'   timestamp = t0 + c(3, 40, 95, 10, 70) * 86400,   # seconds; 86400 = 1 day
#'   cell = c(1, 2, 6, 9, 5)
#' )
#' proc <- process_data(sightings, cell_name = "cell", aug_timestamp = "1 month")
#' proc
#' get_periods(proc)
#' @export
process_data <- function(data, cell_name = NULL, aug_timestamp = NULL, time_unit = NULL) {
  data_unit <- attr(data, "time_unit")
  if (is.null(time_unit)) {
    time_unit <- if (is.null(data_unit)) "days" else check_time_unit(data_unit)
  } else {
    time_unit <- check_time_unit(time_unit)
    if (!is.null(data_unit) && !identical(check_time_unit(data_unit), time_unit)) {
      warning("'data' has time_unit \"", data_unit, "\" (e.g. the rates given to sim_mmpp()) but ",
              "process_data() was asked for time_unit = \"", time_unit, "\"; rates estimated ",
              "from the result will be per ", sub("s$", "", time_unit), ", not per ",
              sub("s$", "", data_unit), ".", call. = FALSE)
    }
  }
  if (is.null(cell_name)) {
    stop("The argument 'cell_name' must be specified as a column in the data!")
  }
  if (!cell_name %in% names(data)) {
    stop("Column '", cell_name, "' was not found in 'data'.")
  }
  data <- as.data.frame(data)
  if (!all(c("id", "timestamp") %in% names(data))) {
    stop("'data' must have columns 'id' (which animal) and 'timestamp' (when it was seen); ",
         "missing: ", paste(setdiff(c("id", "timestamp"), names(data)), collapse = ", "), ".",
         call. = FALSE)
  }
  if (!inherits(data$timestamp, "POSIXct")) {
    stop("'timestamp' must be a date-time (POSIXct), not ", class(data$timestamp)[1L],
         ". Convert it first, e.g. data$timestamp <- as.POSIXct(data$timestamp, tz = \"UTC\").",
         call. = FALSE)
  }
  for (v in c("id", "timestamp", cell_name)) {
    if (anyNA(data[[v]])) {
      stop("Column '", v, "' of 'data' has ", sum(is.na(data[[v]])), " missing value(s) ",
           "(first in row ", which(is.na(data[[v]]))[1L], "). Remove or fix those rows.",
           call. = FALSE)
    }
  }
  names(data)[names(data) == cell_name] <- "cell"

  min_dt <- min(data$timestamp, na.rm = TRUE)
  max_dt <- max(data$timestamp, na.rm = TRUE)
  if (!is.null(aug_timestamp)) {
    if (is.character(aug_timestamp)) {
      t_int <- unlist(strsplit(aug_timestamp, " "))
      unit_idx <- if (length(t_int) == 2L) 2L else 1L
      min_seq <- lubridate::floor_date(min_dt, t_int[unit_idx])
      max_seq <- lubridate::ceiling_date(max_dt, t_int[unit_idx])
      aug_times <- seq(min_seq, max_seq, by = aug_timestamp)
    } else if (length(aug_timestamp) > 1L && inherits(aug_timestamp, "POSIXt")) {
      t_int <- attr(diff(aug_timestamp), "units")
      min_seq <- lubridate::floor_date(min_dt, t_int)
      max_seq <- lubridate::ceiling_date(max_dt, t_int)
      aug_times <- sort(unique(c(
        min_seq,
        aug_timestamp[aug_timestamp > min_dt & aug_timestamp < max_dt],
        max_seq
      )))
    } else {
      stop("'aug_timestamp' must be a character interval or a POSIXt vector of length > 1.")
    }
    aug_df <- data.frame(
      timestamp = aug_times,
      period = seq_along(aug_times),
      quad = 1,
      stringsAsFactors = FALSE
    )
  } else {
    aug_times <- lubridate::floor_date(min_dt, time_unit)
    aug_df <- data.frame(
      timestamp = aug_times,
      period = 1L,
      quad = 1,
      stringsAsFactors = FALSE
    )
  }

  # Split by individual without O(n^2) repeated bind_rows
  data <- data[order(data$id, data$timestamp), , drop = FALSE]
  id_split <- split(seq_len(nrow(data)), data$id)
  counts <- lengths(id_split)
  if (any(counts <= 1L)) {
    n_drop <- sum(counts <= 1L)
    warning(paste0(n_drop, " Individuals with <= 1 sighting have been removed!"))
    id_split <- id_split[counts > 1L]
  }
  if (!length(id_split)) {
    stop("No individuals with > 1 sighting remain after filtering.")
  }

  aug_num <- as.numeric(aug_times)
  n_aug <- length(aug_num)
  out_list <- vector("list", length(id_split))

  for (k in seq_along(id_split)) {
    idx_k <- id_split[[k]]
    sub_k <- data[idx_k, , drop = FALSE]
    ts_k <- sub_k$timestamp
    ts_num <- as.numeric(ts_k)
    min_t <- ts_num[1L]
    max_t <- ts_num[length(ts_num)]

    # Period for each sighting: (aug_times[p], aug_times[p+1]] -> p
    obs_per <- findInterval(ts_num, aug_num, left.open = TRUE)
    obs_per[obs_per < 1L] <- 1L
    obs_per[obs_per > n_aug] <- n_aug

    obs_df <- data.frame(
      id = sub_k$id,
      timestamp = ts_k,
      period = as.integer(obs_per),
      cell = sub_k$cell,
      quad = 0,
      stringsAsFactors = FALSE
    )

    # Insert augmentation boundaries strictly inside (min_t, max_t) that do not
    # coincide with an existing sighting timestamp
    keep_aug <- which(aug_num > min_t & aug_num < max_t & !(aug_num %in% ts_num))
    if (length(keep_aug)) {
      q_df <- data.frame(
        id = rep(sub_k$id[1L], length(keep_aug)),
        timestamp = aug_df$timestamp[keep_aug],
        period = as.integer(aug_df$period[keep_aug]),
        cell = NA,
        quad = 1,
        stringsAsFactors = FALSE
      )
      combined <- rbind(obs_df, q_df)
      ord <- order(combined$timestamp, is.na(combined$cell))
      out_list[[k]] <- combined[ord, , drop = FALSE]
    } else {
      out_list[[k]] <- obs_df
    }
  }

  out <- dplyr::as_tibble(do.call(rbind, out_list))
  out <- out[order(out$id, out$timestamp), , drop = FALSE]
  rownames(out) <- NULL

  out$quad[out$timestamp == min(out$timestamp)] <- 1
  out$quad[out$timestamp == max(out$timestamp)] <- 1

  out$idx <- as.integer(factor(out$id))
  t_diff <- out$timestamp - min(out$timestamp)
  units(t_diff) <- time_unit
  out$time <- as.numeric(t_diff)

  # Vectorized elapse and delta within each contiguous id block
  n_out <- nrow(out)
  first_row <- c(TRUE, out$idx[-1L] != out$idx[-n_out])
  seg_id <- cumsum(first_row)
  first_times <- out$time[first_row]
  out$elapse <- out$time - first_times[seg_id]
  out$delta <- c(NA_real_, diff(out$elapse))
  out$delta[first_row] <- NA_real_

  attr(out, "cell_name") <- cell_name
  attr(out, "proc_data") <- TRUE
  attr(out, "time_unit") <- time_unit
  attr(out, "aug_times") <- aug_times

  out
}
