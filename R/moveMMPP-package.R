#' @rawNamespace useDynLib(moveMMPP, .registration=TRUE)
#' @details A typical analysis has four steps:
#'   \enumerate{
#'     \item \code{\link{process_data}}: prepare the sightings (animal, time, cell) and choose
#'       the time periods;
#'     \item \code{\link{make_design_data}}: describe the cells and their covariates
#'       (\code{cell_data}, plus \code{time_covs} for covariates that change over time);
#'     \item \code{\link{mmpp_control}} and \code{\link{mmpp_model}}: write the model formulas;
#'     \item \code{\link{fit_mmpp}}: fit the model, then use \code{summary()},
#'       \code{\link{get_lim_ud}}, \code{\link{predict_mmpp}} and \code{plot()}.
#'   }
#'   \code{\link{make_sim_dm}}, \code{\link{make_sim_par}} and \code{\link{sim_mmpp}} simulate
#'   data. See \code{vignette("moveMMPP-intro", package = "moveMMPP")} for a worked example.
#' @keywords internal
"_PACKAGE"

# The following block is used by usethis to automatically manage
# roxygen namespace tags. Modify with care!
## usethis namespace: start
## usethis namespace: end
NULL
