#' @title Process MMPP movement detection data for model fitting
#' @param data Detection data. Must contain columns \code{timestamp} and the column named by
#'   \code{cell_name} to indicate time and place of detection, plus \code{id} to indicate
#'   different individuals.
#' @param cell_name Character. The column name in the data representing the discrete spatial
#'   cells on which the animal moves.
#' @param aug_timestamp Augmented times for modeling temporally dynamic movement or detection.
#'   Can be either a \code{POSIXct} vector of period boundaries or a character string accepted
#'   by \code{seq.POSIXt(by = ...)} (e.g., \code{"1 year"}, \code{"1 month"}).
#' @param time_unit Time unit for elapsed time differences \code{delta} (passed to
#'   \code{units<-}). Defaults to \code{"days"}.
#' @import dplyr lubridate
#' @rawNamespace import(tidyr, except=expand)
#' @export
process_data <- function(data, cell_name = NULL, aug_timestamp = NULL, time_unit = "days") {
  if (is.null(cell_name)) {
    stop("The argument 'cell_name' must be specified as a column in the data!")
  }
  if (!cell_name %in% names(data)) {
    stop("Column '", cell_name, "' was not found in 'data'.")
  }
  data <- as.data.frame(data)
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
