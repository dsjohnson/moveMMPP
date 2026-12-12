# --- time_covs: temporal and spatio-temporal covariates together ---------------------------
# time_covs used to be either a list of SpatRasters (each with one layer per period) or a data.frame,
# so a model could not mix a period-level (non-spatial) covariate and a spatio-temporal one. It now
# accepts any mix, as a single object or a named list. Covariates that do not change over time belong
# in cell_data, and time_covs rejects them with an error that says so.

make_tv_fixture <- function(np = 3L) {
  set.seed(4242)
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  nc <- terra::ncell(r)
  r_base <- c(terra::setValues(r, rnorm(nc)), terra::setValues(r, rnorm(nc)))
  names(r_base) <- c("hab1", "hab2")

  ddl0 <- make_design_data(cell_data = r_base)
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log")
  )
  sdm <- make_sim_dm(ddl0, mp)
  spar <- make_sim_par(sdm, list(beta_l = c(-0.5, 0.2), beta_q_r = c(-0.4, 0.2), beta_q_m = c(0.3)))
  sim <- sim_mmpp(
    n = 3, max_time = 30, min_obs = 15,
    Q = spar$Q, L = spar$L,
    period_breaks = c(10, 20),
    start_time = as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  )
  proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "10 days")

  # a static spatial covariate (1 layer), to be added to cell_data
  access <- terra::setValues(r, as.numeric(seq_len(nc) %% 3 == 0))
  names(access) <- "access"
  # a spatio-temporal covariate (np layers)
  sst <- do.call(c, lapply(seq_len(np), \(p) terra::setValues(r, rnorm(nc, mean = p))))
  names(sst) <- paste0("sst_", seq_len(np))

  list(r_base = r_base, proc = proc, np = np, access = access, sst = sst, nc = nc, r = r)
}

test_that("time_covs mixes temporal and spatio-temporal covariates, alongside static cell_data", {
  fx <- make_tv_fixture()
  np <- fx$np
  cells <- fx$proc$cell
  uc <- sort(unique(cells[!is.na(cells)]))

  # static covariate in cell_data + spatio-temporal SpatRaster (np layers) + temporal data.frame
  season <- data.frame(period = seq_len(np), season = c(0, 1, 2))
  ddl <- make_design_data(
    fx$proc, c(fx$r_base, fx$access), dynamic_q = TRUE,
    time_covs = list(sst = fx$sst, season = season)
  )

  # static covariate (cell_data): on every table, for the cell and (q_m) the origin cell
  expect_true(all(c("access") %in% names(ddl$lambda)))
  expect_true(all(c("access") %in% names(ddl$q_r)))
  expect_true(all(c("access", "from_access") %in% names(ddl$q_m)))
  # temporal covariate: on lambda always, on q_r/q_m because dynamic_q expanded them
  expect_true(all(c("season") %in% names(ddl$lambda)))
  expect_true(all(c("season") %in% names(ddl$q_r)))
  expect_true(all(c("season") %in% names(ddl$q_m)))
  # spatio-temporal covariate: same, plus the origin cell on the edge table
  expect_true(all(c("sst", "season") %in% names(ddl$lambda)))
  expect_true(all(c("sst") %in% names(ddl$q_r)))
  expect_true(all(c("sst", "from_sst") %in% names(ddl$q_m)))

  # values: static covariate is the raster value of the cell, in every period
  acc <- terra::values(fx$access, mat = TRUE)[, 1]
  i <- match(ddl$lambda$cell, seq_len(fx$nc))
  expect_equal(ddl$lambda$access, acc[i])
  expect_equal(ddl$q_r$access, acc[match(ddl$q_r$cell, seq_len(fx$nc))])

  # values: temporal covariate depends only on the period
  expect_equal(ddl$lambda$season, season$season[ddl$lambda$period])
  expect_equal(ddl$q_r$season, season$season[ddl$q_r$period])

  # values: spatio-temporal covariate is layer 'period' at the cell
  sst_mat <- terra::values(fx$sst, mat = TRUE)
  expect_equal(ddl$lambda$sst, sst_mat[cbind(i, ddl$lambda$period)])
  j <- match(ddl$q_r$cell, seq_len(fx$nc))
  expect_equal(ddl$q_r$sst, sst_mat[cbind(j, ddl$q_r$period)])

  # values: the origin-cell copy on the edge table
  jf <- match(ddl$q_m$from_cell, seq_len(fx$nc))
  expect_equal(ddl$q_m$from_access, acc[jf])
  expect_equal(ddl$q_m$from_sst, sst_mat[cbind(jf, ddl$q_m$period)])
  expect_equal(ddl$q_m$sst, sst_mat[cbind(match(ddl$q_m$cell, seq_len(fx$nc)), ddl$q_m$period)])

  # and the model fits with exact gradient using all three kinds at once
  # norm = FALSE so that the origin-cell covariate ('from_sst') is identified: with norm = TRUE the
  # movement rate is divided by its row sum and any origin-only covariate cancels out exactly
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + access + season, link = "log"),
    q_r = mmpp_model(~ 1 + hab1 + sst, link = "log"),
    q_m = mmpp_model(~ hab2 + sst + from_sst, link = "log"),
    norm = FALSE
  )
  f0 <- fit_mmpp(fx$proc, ddl, model_parameters = mp, fit = FALSE, drop = 0)
  expect_equal(f0$data_list$np_l, np)
  expect_equal(f0$data_list$np_q, np)
  par <- seq(-0.4, 0.4, length.out = length(unlist(f0$data_list$par_map)))
  vg <- mmpp_n2ll_grad(par, f0$data_list)
  expect_equal(attr(vg, "gradient"), numDeriv::grad(\(p) mmpp_ll(p, f0$data_list), par),
               tolerance = 1e-5)
  # and the origin-cell covariate really is in the likelihood (its gradient is not identically 0)
  g_from <- attr(vg, "gradient")[f0$data_list$par_map$beta_q_m[3]]
  expect_gt(abs(g_from), 1e-6)
})

test_that("an origin-cell covariate is dropped with a warning when the rate is row-normalised", {
  fx <- make_tv_fixture()
  np <- fx$np
  ddl <- make_design_data(
    fx$proc, fx$r_base, dynamic_q = TRUE,
    time_covs = list(sst = fx$sst, season = data.frame(period = seq_len(np), season = c(0, 1, 2)))
  )
  mk <- function(norm, link = "log", struc = "mult") mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + season, link = "log"),
    q_r = mmpp_model(~ 1 + hab1 + sst, link = "log"),
    q_m = mmpp_model(~ hab2 + sst + from_sst, link = link),
    struc = struc, norm = norm
  )

  # norm = TRUE, log link: 'from_sst' cancels exactly, so it is dropped and the user is told
  expect_warning(
    f1 <- fit_mmpp(fx$proc, ddl, model_parameters = mk(TRUE), fit = FALSE, drop = 0),
    "'from_sst' dropped"
  )
  expect_identical(colnames(f1$data_list$X_q_m), c("hab2", "sst"))
  expect_length(f1$data_list$par_map$beta_q_m, 2L)
  # and the reduced model still has an exact gradient
  par <- seq(-0.3, 0.3, length.out = length(unlist(f1$data_list$par_map)))
  expect_equal(attr(mmpp_n2ll_grad(par, f1$data_list), "gradient"),
               numDeriv::grad(\(p) mmpp_ll(p, f1$data_list), par), tolerance = 1e-5)
  # a start vector written for the full formula is shortened to match
  expect_warning(
    f1s <- fit_mmpp(fx$proc, ddl, model_parameters = mk(TRUE), fit = FALSE, drop = 0,
                    start = list(beta_q_m = c(0.1, 0.2, 0.3))),
    "dropped"
  )
  expect_equal(tail(f1s$start, 2), c(0.1, 0.2))

  # where the term is identified it is kept, silently
  for (mp in list(mk(FALSE), mk(TRUE, link = "soft_plus"), mk(TRUE, struc = "add"))) {
    expect_no_warning(f <- fit_mmpp(fx$proc, ddl, model_parameters = mp, fit = FALSE, drop = 0))
    expect_true("from_sst" %in% colnames(f$data_list$X_q_m))
  }
  # destination-cell terms are never dropped
  mp_dest <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2 + sst, link = "log")
  )
  expect_no_warning(fit_mmpp(fx$proc, ddl, model_parameters = mp_dest, fit = FALSE, drop = 0))
})

test_that("time_covs accepts data.frames keyed by period, or by cell and period", {
  fx <- make_tv_fixture()
  np <- fx$np
  cells <- fx$proc$cell
  uc <- sort(unique(cells[!is.na(cells)]))

  # a cell-keyed data.frame must cover every cell of 'cell_data' (q_r spans all of them)
  all_cells <- seq_len(fx$nc)
  df_per <- data.frame(period = seq_len(np), effort = c(0.1, 0.5, 0.9))
  df_both <- expand.grid(cell = all_cells, period = seq_len(np))
  df_both$front <- rnorm(nrow(df_both))

  ddl <- make_design_data(
    fx$proc, fx$r_base, dynamic_q = TRUE,
    time_covs = list(df_per, df_both)
  )
  expect_true(all(c("effort", "front") %in% names(ddl$lambda)))
  expect_true(all(c("effort", "front") %in% names(ddl$q_r)))
  expect_true(all(c("effort", "front", "from_front") %in% names(ddl$q_m)))
  expect_equal(ddl$lambda$effort, df_per$effort[ddl$lambda$period])
  key <- function(cell, period) paste(cell, period)
  expect_equal(ddl$lambda$front,
               df_both$front[match(key(ddl$lambda$cell, ddl$lambda$period), key(df_both$cell, df_both$period))])
  # a data.frame given on its own (not in a list) is one component
  expect_warning(ddl1 <- make_design_data(fx$proc, fx$r_base, time_covs = df_per), "left out of")
  expect_true("effort" %in% names(ddl1$lambda))
  expect_warning(ddl2 <- make_design_data(fx$proc, fx$r_base, time_covs = list(sst = fx$sst)),
                 "left out of")
  expect_true("sst" %in% names(ddl2$lambda))
  # a temporal covariate without dynamic_q reaches lambda only, and says so
  expect_warning(ddl3 <- make_design_data(fx$proc, fx$r_base, time_covs = df_per), "left out of")
  expect_true("effort" %in% names(ddl3$lambda))
  expect_false("effort" %in% names(ddl3$q_r))
  expect_silent(make_design_data(fx$proc, fx$r_base, dynamic_q = TRUE, time_covs = df_per))
})

test_that("time_covs works with sf cell_data (character cell ids)", {
  fx <- make_tv_fixture()
  np <- fx$np
  poly <- sf::st_sf(
    poly_id = paste0("P", seq_len(9)),
    cov1 = rnorm(9),
    geometry = sf::st_make_grid(
      sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 3, ymax = 3))), n = c(3, 3)
    )
  )
  t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  obs <- data.frame(
    id = c(1, 1, 1, 2, 2, 2),
    timestamp = t0 + c(0, 4, 12, 1, 7, 14) * 86400,
    poly_id = c("P1", "P2", "P5", "P9", "P6", "P5"),
    stringsAsFactors = FALSE
  )
  proc <- process_data(obs, cell_name = "poly_id", aug_timestamp = "7 days")
  np <- max(proc$period)
  tc <- list(
    trend = data.frame(period = seq_len(np), trend = seq_len(np) - 1),
    press = data.frame(cell = rep(paste0("P", seq_len(9)), times = np),
                       period = rep(seq_len(np), each = 9), press = rnorm(9 * np))
  )
  ddl <- make_design_data(proc, poly, dynamic_q = TRUE, time_covs = tc)
  expect_true(all(c("trend", "press") %in% names(ddl$q_r)))
  expect_true(all(c("trend", "press", "from_press") %in% names(ddl$q_m)))
  expect_equal(ddl$q_r$trend, tc$trend$trend[ddl$q_r$period])
})

test_that("time_covs rejects what it cannot align", {
  fx <- make_tv_fixture()
  np <- fx$np
  cells <- fx$proc$cell
  uc <- sort(unique(cells[!is.na(cells)]))

  # a raster without one layer per period
  bad <- do.call(c, lapply(seq_len(np + 1), \(p) terra::setValues(fx$r, rnorm(fx$nc))))
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = list(bad = bad)),
               "expected 3 \\(one per period\\)")
  # covariates that do not change over time belong in cell_data
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = fx$access),
               "has a single layer.*belongs in 'cell_data'")
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = data.frame(cell = seq_len(fx$nc), depth = 1)),
               "no 'period' column.*belongs in\\s+'cell_data'")
  # an unnamed multi-layer raster cannot be named
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = list(fx$sst)),
               "must be named")
  # geometry must match
  r2 <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 4, ymin = 0, ymax = 4, nlyrs = np)
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = list(v = terra::setValues(r2, 1))),
               "share geometry")
  # a data.frame with neither key
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = data.frame(v = 1:3)),
               "must contain a 'period' column")
  # a data.frame that does not cover every cell
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = expand.grid(cell = uc[-1], period = seq_len(np), depth = 1)),
               "does not cover every cellx x period")
  # a data.frame that does not cover every period
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = data.frame(period = 1, effort = 1)),
               "does not cover every period")
  # duplicated keys
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = data.frame(period = c(1, 1), effort = 1:2)),
               "duplicated")
  # a name already used by cell_data
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = data.frame(period = seq_len(np), hab1 = 1)),
               "already used")
  # the same name twice
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = list(data.frame(period = seq_len(np), v = 1),
                                                 data.frame(period = seq_len(np), v = 2))),
               "already used")
  # SpatRaster time_covs need SpatRaster cell_data
  poly <- sf::st_sf(
    id = seq_len(4),
    geometry = sf::st_make_grid(
      sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 2, ymax = 2))), n = c(2, 2)
    )
  )
  expect_error(moveMMPP:::prepare_time_covs(list(sst = fx$sst), poly,
                                            data.frame(cell = seq_len(4)), np = fx$np),
               "requires 'cell_data' to also be a SpatRaster")
  # cells not in cell_data
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = expand.grid(cell = c(uc, 9999), period = seq_len(np),
                                                        depth = 1)),
               "not a cell of 'cell_data'.*between 1 and 16")
})

test_that("time_covs is an error when there is only one period", {
  fx <- make_tv_fixture()
  # no sighting data: one period, so nothing can change over time
  expect_error(make_design_data(NULL, fx$r_base, time_covs = list(sst1 = fx$sst[[1]])),
               "only one period")
  expect_error(make_design_data(NULL, fx$r_base, time_covs = data.frame(period = 1, season = 2)),
               "only one period")
})

test_that("time_covs data.frames: masked cells and extra periods are ignored, gaps are explained", {
  fx <- make_tv_fixture()
  np <- fx$np
  # mask out cell 16 (no sightings there in the fixture unless it is sighted)
  sighted <- unique(fx$proc$cell[!is.na(fx$proc$cell)])
  drop <- setdiff(seq_len(fx$nc), sighted)[1]
  skip_if(is.na(drop))
  m <- terra::setValues(fx$r, 1)
  m[drop] <- NA
  front <- expand.grid(cell = seq_len(fx$nc), period = seq_len(np + 2))  # 2 extra periods
  front$front_dist <- front$cell + 100 * front$period
  ddl <- make_design_data(fx$proc, fx$r_base, rast_mask = m, dynamic_q = TRUE, time_covs = front)
  expect_false(drop %in% ddl$lambda$cell)
  expect_equal(ddl$q_r$front_dist, ddl$q_r$cell + 100 * ddl$q_r$period)
  expect_equal(ddl$lambda$front_dist, ddl$lambda$cell + 100 * ddl$lambda$period)
  expect_true(all(ddl$lambda$period <= np))

  # NA values are an error that names the cell and period
  front2 <- expand.grid(cell = seq_len(fx$nc), period = seq_len(np))
  front2$v <- 1
  front2$v[front2$cell == sighted[1] & front2$period == 2] <- NA
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = front2), "missing \\(NA\\)")
  # ... also in a period-only data.frame
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = data.frame(period = seq_len(np), effort = c(1, NA, 3))),
               "missing \\(NA\\)")
  # ... and in a raster cell that is part of the model
  sst <- fx$sst
  sst[[2]][sighted[1]] <- NA
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = list(sst = sst)),
               "rast_mask")
  # period given as dates rather than period numbers
  bad <- data.frame(period = as.POSIXct("2025-01-01", tz = "UTC") + (0:2) * 864000, effort = 1:3)
  expect_error(make_design_data(fx$proc, fx$r_base, time_covs = bad), "get_periods")
  # a name that make_design_data() adds itself
  expect_error(make_design_data(fx$proc, fx$r_base,
                                time_covs = data.frame(period = seq_len(np), timestamp = 1)),
               "Rename the column")
  # character covariates are allowed (treated as factors in formulas)
  ddl2 <- make_design_data(fx$proc, fx$r_base, dynamic_q = TRUE,
                           time_covs = data.frame(period = seq_len(np), season = c("a", "b", "a")))
  expect_equal(as.character(ddl2$lambda$season), c("a", "b", "a")[ddl2$lambda$period])
})

test_that("get_periods() reports the period dates and sighting counts", {
  t0 <- as.POSIXct("2025-01-01", tz = "UTC")
  s <- data.frame(id = c(1, 1, 1, 2, 2), timestamp = t0 + c(3, 40, 95, 10, 70) * 86400,
                  cell = c(1, 2, 6, 9, 5))
  proc <- process_data(s, cell_name = "cell", aug_timestamp = "1 month")
  gp <- get_periods(proc)
  expect_equal(gp$period, 1:4)
  expect_equal(format(gp$start, "%Y-%m-%d"), c("2025-01-01", "2025-02-01", "2025-03-01", "2025-04-01"))
  expect_equal(format(gp$end, "%Y-%m-%d"), c("2025-02-01", "2025-03-01", "2025-04-01", "2025-05-01"))
  expect_equal(gp$n_sightings, c(2L, 1L, 1L, 1L))
  # agrees with the period numbers used by make_design_data
  expect_equal(nrow(gp), max(proc$period))
  # no aug_timestamp: a single period
  gp1 <- get_periods(process_data(s, cell_name = "cell"))
  expect_equal(nrow(gp1), 1L)
  expect_equal(gp1$n_sightings, 5L)
})
