#' @title List the time periods of processed sighting data
#' @description Shows which dates each period number covers. Period numbers are what the
#'   \code{period} column of a \code{time_covs} data frame refers to (see
#'   \code{\link{make_design_data}}), and the order of the layers of a \code{time_covs}
#'   \code{SpatRaster}.
#' @param sighting_data Processed sighting data returned by \code{\link{process_data}}.
#' @details The periods are set by the \code{aug_timestamp} argument of
#'   \code{\link{process_data}}. Period 1 is the period that contains the first sighting (of any
#'   individual), and the last period is the one that contains the last sighting, so the number
#'   of periods depends on the dates spanned by the data as well as on \code{aug_timestamp}.
#'   A sighting at exactly a boundary between two periods belongs to the earlier one (each
#'   period includes its \code{end} time). With no \code{aug_timestamp} there is a single
#'   period.
#' @return A data frame with one row per period and columns \code{period} (1, 2, ...),
#'   \code{start} and \code{end} (\code{POSIXct}; the \code{end} of the last period is the time
#'   of the last sighting if no later boundary was created), and \code{n_sightings} (number of
#'   sightings in the period).
#' @seealso \code{\link{process_data}}, \code{\link{make_design_data}}
#' @examples
#' t0 <- as.POSIXct("2025-01-01", tz = "UTC")
#' sightings <- data.frame(
#'   id = c(1, 1, 1, 2, 2),
#'   timestamp = t0 + c(3, 40, 95, 10, 70) * 86400,
#'   cell = c(1, 2, 6, 9, 5)
#' )
#' proc <- process_data(sightings, cell_name = "cell", aug_timestamp = "1 month")
#' get_periods(proc)
#' @export
get_periods <- function(sighting_data) {
  if (!isTRUE(attr(sighting_data, "proc_data"))) {
    stop("'sighting_data' must be the output of process_data().", call. = FALSE)
  }
  aug <- attr(sighting_data, "aug_times")
  np <- as.integer(max(sighting_data$period, na.rm = TRUE))
  is_sighting <- !is.na(sighting_data$cell)
  last_sighting <- max(sighting_data$timestamp[is_sighting])
  end <- if (length(aug) > np) aug[seq_len(np) + 1L] else c(aug[seq_len(np)][-1L], last_sighting)
  data.frame(
    period = seq_len(np),
    start = aug[seq_len(np)],
    end = end,
    n_sightings = tabulate(sighting_data$period[is_sighting], nbins = np)
  )
}
