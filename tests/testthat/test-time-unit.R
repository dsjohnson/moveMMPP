# --- time units: sim_mmpp(time_unit =), recording in fit_mmpp(), checks in predict_mmpp() -------

tu_fixture <- function() {
  grid <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  set.seed(1)
  hab <- terra::setValues(grid, rnorm(16))
  names(hab) <- "hab"
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1, link = "log"),
    q_r = mmpp_model(~ 1, link = "log"),
    q_m = mmpp_model(~ hab, link = "log")
  )
  sp <- make_sim_par(make_sim_dm(make_design_data(cell_data = hab), mp),
                     list(beta_l = log(0.5), beta_q_r = log(0.2), beta_q_m = 0.3))
  list(hab = hab, mp = mp, sp = sp, t0 = as.POSIXct("2025-01-01", tz = "UTC"))
}

test_that("check_time_unit() canonicalises units and rejects variable-length ones", {
  expect_equal(moveMMPP:::check_time_unit("day"), "days")
  expect_equal(moveMMPP:::check_time_unit("Hours"), "hours")
  expect_equal(moveMMPP:::check_time_unit("minute"), "mins")
  expect_equal(moveMMPP:::secs_per_unit("weeks"), 604800)
  expect_error(moveMMPP:::check_time_unit("months"), "not a supported time unit")
  expect_error(moveMMPP:::check_time_unit(c("days", "hours")), "must be one of")
})

test_that("sim_mmpp(time_unit =) scales timestamps and records the unit", {
  fx <- tu_fixture()
  set.seed(3)
  d <- sim_mmpp(n = 2, max_time = 10, Q = fx$sp$Q, L = fx$sp$L, start_time = fx$t0)
  set.seed(3)
  h <- sim_mmpp(n = 2, max_time = 240, Q = fx$sp$Q / 24, L = fx$sp$L / 24, start_time = fx$t0,
                time_unit = "hours")
  # the same process expressed per day or per hour gives the same timestamps
  expect_equal(as.numeric(d$obs$timestamp), as.numeric(h$obs$timestamp))
  expect_equal(as.numeric(d$path$timestamp), as.numeric(h$path$timestamp))
  expect_equal(attr(d$obs, "time_unit"), "days")
  expect_equal(attr(h$obs, "time_unit"), "hours")
  expect_lte(max(as.numeric(difftime(h$obs$timestamp, fx$t0, units = "hours"))), 240)
  expect_error(sim_mmpp(n = 1, max_time = 1, Q = fx$sp$Q, L = fx$sp$L, time_unit = "months"),
               "not a supported time unit")
})

test_that("process_data() inherits the simulation unit and warns on an explicit mismatch", {
  fx <- tu_fixture()
  set.seed(4)
  h <- sim_mmpp(n = 3, max_time = 24 * 20, min_obs = 10, Q = fx$sp$Q, L = fx$sp$L,
                start_time = fx$t0, time_unit = "hours")
  expect_equal(attr(process_data(h$obs, "cell"), "time_unit"), "hours")
  expect_no_warning(process_data(h$obs, "cell", time_unit = "hour"))
  expect_warning(pd <- process_data(h$obs, "cell", time_unit = "days"),
                 "time_unit \"hours\".*per day, not per hour")
  expect_equal(attr(pd, "time_unit"), "days")
  # plain data: default is still days
  s <- data.frame(id = c(1, 1, 2, 2), timestamp = fx$t0 + c(0, 2, 1, 3) * 86400, cell = c(1, 2, 3, 4))
  p <- process_data(s, "cell")
  expect_equal(attr(p, "time_unit"), "days")
  expect_equal(max(p$time), 3)
  expect_error(process_data(s, "cell", time_unit = "years"), "not a supported time unit")
})

test_that("fit_mmpp() records the unit; predict_mmpp() and AIC() catch mismatches", {
  fx <- tu_fixture()
  set.seed(5)
  h <- sim_mmpp(n = 4, max_time = 24 * 20, min_obs = 15, Q = fx$sp$Q, L = fx$sp$L,
                start_time = fx$t0, time_unit = "hours")
  ph <- process_data(h$obs, "cell")
  pd <- suppressWarnings(process_data(h$obs, "cell", time_unit = "days"))
  fh <- fit_mmpp(ph, make_design_data(ph, fx$hab), fx$mp, fit = FALSE)
  fd <- fit_mmpp(pd, make_design_data(pd, fx$hab), fx$mp, fit = FALSE)
  expect_equal(fh$data_list$time_unit, "hours")
  expect_equal(fd$data_list$time_unit, "days")
  expect_output(print(fh), "Time unit    : hours \\(rates are per hour\\)")

  expect_error(predict_mmpp(fh, pd), "processed with time_unit = \"days\".*fitted to data.*\"hours\"")
  expect_s3_class(predict_mmpp(fh, ph), "mmpp_pred")

  expect_warning(AIC(fh, fd), "different time units")
  expect_no_warning(AIC(fh, fh))

  # data that never went through process_data() has no known unit
  expect_error(fit_mmpp(as.data.frame(h$obs), make_design_data(ph, fx$hab), fx$mp, fit = FALSE),
               "must first be processed with process_data")

  # fits made before time_unit was recorded still predict (unit of 'data' trusted)
  old <- fh
  old$data_list$time_unit <- NULL
  expect_s3_class(predict_mmpp(old, ph), "mmpp_pred")
})

test_that("the time unit only rescales the rates", {
  fx <- tu_fixture()
  set.seed(6)
  h <- sim_mmpp(n = 4, max_time = 24 * 20, min_obs = 15, Q = fx$sp$Q, L = fx$sp$L,
                start_time = fx$t0, time_unit = "hours")
  ph <- process_data(h$obs, "cell")
  pd <- suppressWarnings(process_data(h$obs, "cell", time_unit = "days"))
  fh <- suppressMessages(fit_mmpp(ph, make_design_data(ph, fx$hab), fx$mp, hessian = FALSE))
  fd <- suppressMessages(fit_mmpp(pd, make_design_data(pd, fx$hab), fx$mp, hessian = FALSE))
  # log-link intercepts shift by log(24); the movement preference coefficient is unchanged
  expect_equal(unname(fd$par[1:2]), unname(fh$par[1:2]) + log(24), tolerance = 1e-3)
  expect_equal(unname(fd$par[3]), unname(fh$par[3]), tolerance = 1e-3)
  expect_equal(as.matrix(get_Q(fd)), 24 * as.matrix(get_Q(fh)), tolerance = 1e-3)
})
