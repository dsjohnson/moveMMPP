# Time-unit helpers shared by process_data(), sim_mmpp(), fit_mmpp() and predict_mmpp().
#
# All rates in moveMMPP (detection rates lambda, movement/residency rates in Q) are "per time unit".
# The unit is chosen once, in process_data(time_unit = ) for real data or sim_mmpp(time_unit = ) for
# simulations, and is recorded so that later steps can check they agree.

#' @noRd
# Units accepted by `units<-.difftime` (and lubridate::floor_date), as canonical plural names.
mmpp_time_units <- c("secs", "mins", "hours", "days", "weeks")

#' @noRd
# Validate a time unit and return its canonical name. Singular and long forms are accepted
# ("day", "hour", "minute", "second", ...).
check_time_unit <- function(time_unit, arg = "time_unit") {
  if (!is.character(time_unit) || length(time_unit) != 1L || is.na(time_unit)) {
    stop("'", arg, "' must be one of \"", paste(mmpp_time_units, collapse = "\", \""), "\".",
         call. = FALSE)
  }
  u <- tolower(trimws(time_unit))
  alias <- c(
    sec = "secs", secs = "secs", second = "secs", seconds = "secs",
    min = "mins", mins = "mins", minute = "mins", minutes = "mins",
    hour = "hours", hours = "hours",
    day = "days", days = "days",
    week = "weeks", weeks = "weeks"
  )
  if (!u %in% names(alias)) {
    stop("'", arg, "' = \"", time_unit, "\" is not a supported time unit; use one of \"",
         paste(mmpp_time_units, collapse = "\", \""), "\". (Months and years are not allowed ",
         "because their length varies.)", call. = FALSE)
  }
  unname(alias[u])
}

#' @noRd
# Number of seconds in one time unit.
secs_per_unit <- function(time_unit) {
  c(secs = 1, mins = 60, hours = 3600, days = 86400, weeks = 604800)[[check_time_unit(time_unit)]]
}

#' @noRd
# Plot-label suffix for a unit, e.g. unit_lab("days", "per ") -> " (per day)",
# unit_lab("days", "") -> " (days)"; "" when the fit has no recorded unit.
unit_lab <- function(time_unit, prefix) {
  if (is.null(time_unit)) return("")
  paste0(" (", prefix, if (nzchar(prefix)) sub("s$", "", time_unit) else time_unit, ")")
}
