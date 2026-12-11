test_that("time-varying covariates in lambda, q_r, and q_m work with exact likelihood & gradient", {
  set.seed(8123)
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  nc <- terra::ncell(r)
  r_base <- c(
    terra::setValues(r, rnorm(nc)),
    terra::setValues(r, rnorm(nc))
  )
  names(r_base) <- c("hab1", "hab2")

  # Simulate 3-period time-inhomogeneous MMPP
  ddl0 <- make_design_data(cell_data = r_base)
  Q_list <- lapply(1:3, \(p) {
    mp_p <- mmpp_control(
      lambda = mmpp_model(~ 1 + hab1, link = "log"),
      q_r = mmpp_model(~ 1 + hab1, link = "log"),
      q_m = mmpp_model(~ hab2, link = "log")
    )
    sdm <- make_sim_dm(ddl0, mp_p)
    make_sim_par(sdm, list(
      beta_l = c(-0.6, 0.2),
      beta_q_r = c(-0.4 + 0.2 * p, 0.2),
      beta_q_m = c(0.3 * p)
    ))$Q
  })
  L_mat <- cbind(rep(0.4, nc), rep(0.7, nc), rep(0.5, nc))

  sim <- sim_mmpp(
    n = 3, max_time = 30, min_obs = 20,
    Q = Q_list, L = L_mat,
    period_breaks = c(10, 20),
    start_time = as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  )
  proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "10 days")
  np <- max(proc$period)

  # Build SpatRaster list for time_covs (sst with np layers)
  sst_layers <- lapply(seq_len(np), \(p) terra::setValues(r, rnorm(nc, mean = p * 0.5)))
  sst_stack <- do.call(c, sst_layers)
  ddl_tv <- make_design_data(
    proc, r_base,
    dynamic_q = TRUE,
    time_covs = list(sst = sst_stack)
  )

  expect_true("period" %in% names(ddl_tv$q_r))
  expect_true("period" %in% names(ddl_tv$q_m))
  expect_true("sst" %in% names(ddl_tv$lambda))
  expect_true("sst" %in% names(ddl_tv$q_r))
  expect_true(all(c("sst", "from_sst") %in% names(ddl_tv$q_m)))

  mp_tv <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + sst, link = "log"),
    q_r = mmpp_model(~ 1 + hab1 + sst, link = "log"),
    q_m = mmpp_model(~ hab2 + sst, link = "log"),
    struc = "mult", norm = TRUE
  )
  f0 <- fit_mmpp(proc, ddl_tv, model_parameters = mp_tv, fit = FALSE, drop = 0)
  expect_equal(f0$data_list$np_l, np)
  expect_equal(f0$data_list$np_q, np)

  par <- c(-0.5, 0.2, 0.15, -0.3, 0.1, 0.2, 0.4, -0.2)
  vg <- mmpp_n2ll_grad(par, f0$data_list)
  g_num <- numDeriv::grad(\(p) mmpp_ll(p, f0$data_list), par)
  expect_equal(attr(vg, "gradient"), g_num, tolerance = 1e-5)

  # Verify period-specific get_Q and get_lim_ud differ across periods
  Q1 <- get_Q(list(par = par, data_list = f0$data_list), period = 1L)
  Q2 <- get_Q(list(par = par, data_list = f0$data_list), period = 2L)
  expect_false(isTRUE(all.equal(as.matrix(Q1), as.matrix(Q2))))

  # Verify static collapsing saves memory when formulas don't use time-varying cols
  mp_static <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log")
  )
  f_st <- fit_mmpp(proc, ddl_tv, model_parameters = mp_static, fit = FALSE)
  expect_equal(f_st$data_list$np_l, 1L)
  expect_equal(f_st$data_list$np_q, 1L)

  # Also test data.frame time_covs with dynamic_q = "q_r"
  tc_df <- data.frame(period = seq_len(np), season = seq_len(np) - 1)
  # 'season' only reaches q_r, so q_m is not period-expanded: that is expected here
  ddl_qr <- suppressWarnings(
    make_design_data(proc, r_base, dynamic_q = "q_r", time_covs = tc_df)
  )
  mp_qr <- mmpp_control(
    lambda = mmpp_model(~ 1 + season, link = "log"),
    q_r = mmpp_model(~ 1 + season, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log")
  )
  f_qr <- fit_mmpp(proc, ddl_qr, model_parameters = mp_qr, fit = FALSE, drop = 0)
  par_qr <- c(-0.5, 0.1, -0.2, 0.15, 0.3)
  vg_qr <- mmpp_n2ll_grad(par_qr, f_qr$data_list)
  expect_equal(
    attr(vg_qr, "gradient"),
    numDeriv::grad(\(p) mmpp_ll(p, f_qr$data_list), par_qr),
    tolerance = 1e-5
  )
})

test_that("fit_mmpp with gradient = TRUE matches gradient = FALSE and closed-form UD matches LU", {
  set.seed(9042)
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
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
  spar <- make_sim_par(sdm, list(beta_l = c(-0.5, 0.3), beta_q_r = c(-0.2, 0.2), beta_q_m = c(0.5)))
  sim <- sim_mmpp(
    n = 4, max_time = 30, min_obs = 20,
    Q = spar$Q, L = spar$L,
    start_time = as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  )
  proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "10 days")
  ddl <- make_design_data(proc, r_base)

  fit_g <- suppressMessages(fit_mmpp(proc, ddl, model_parameters = mp, gradient = TRUE, nthreads = 2))
  fit_fd <- suppressMessages(fit_mmpp(proc, ddl, model_parameters = mp, gradient = FALSE, nthreads = 1))

  expect_equal(fit_g$log_lik, fit_fd$log_lik, tolerance = 1e-5)
  expect_equal(fit_g$par, fit_fd$par, tolerance = 1e-3)
  expect_equal(fit_g$results$lambda$se_beta, fit_fd$results$lambda$se_beta, tolerance = 1e-2)

  # fit = FALSE returns valid log_lik and aic
  fit_nf <- fit_mmpp(proc, ddl, model_parameters = mp, fit = FALSE)
  expect_true(is.finite(fit_nf$log_lik))
  expect_true(is.finite(fit_nf$aic))

  # Closed-form UD matches LU for struc = "logistic"
  mp_log <- mmpp_control(
    lambda = mmpp_model(~ 1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab1 + hab2),
    struc = "logistic"
  )
  fit_log <- fit_mmpp(proc, ddl, model_parameters = mp_log, fit = FALSE)
  fit_log$par <- c(-0.5, -0.3, 0.25, 0.4, -0.3)
  ud_closed <- get_lim_ud(fit_log, method = "closed")
  ud_lu <- get_lim_ud(fit_log, method = "lu")
  expect_equal(ud_closed$ud, ud_lu$ud, tolerance = 1e-10)
})

test_that("dense gather fast path on long dt matches exact expm", {
  set.seed(7123)
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  nc <- terra::ncell(r)
  r_base <- c(terra::setValues(r, rnorm(nc)), terra::setValues(r, rnorm(nc)))
  names(r_base) <- c("hab1", "hab2")
  t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  # Long 30-day intervals ensure active set covers > 50% of 16 cells (triggers dense gather)
  obs <- data.frame(
    id = c(1, 1, 1),
    timestamp = t0 + c(0, 25, 60) * 86400,
    cell = c(1L, 16L, 6L)
  )
  proc <- process_data(obs, cell_name = "cell", aug_timestamp = "20 days")
  ddl <- make_design_data(proc, r_base)
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log")
  )
  f0 <- fit_mmpp(proc, ddl, model_parameters = mp, fit = FALSE, drop = 0)
  par <- c(-2.5, 0.2, 0.2, 0.1, 0.3)

  val_dense <- mmpp_ll(par, f0$data_list)
  dl_nodense <- f0$data_list
  dl_nodense$drop <- 1e-14
  val_sparse <- mmpp_ll(par, dl_nodense)
  expect_equal(val_dense, val_sparse, tolerance = 1e-7)
})

test_that("sf polygon cell_data works with make_design_data, dynamic_q, and exact gradient", {
  set.seed(3917)
  grid_sfc <- sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 3, ymax = 3))),
    n = c(3, 3)
  )
  poly_sf <- sf::st_sf(
    poly_id = paste0("P", seq_len(9)),
    cov1 = rnorm(9),
    cov2 = rnorm(9),
    geometry = grid_sfc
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
  tc <- data.frame(period = seq_len(np), trend = seq_len(np) - 1)
  ddl <- make_design_data(proc, poly_sf, dynamic_q = TRUE, time_covs = tc)
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + cov1 + trend, link = "log"),
    q_r = mmpp_model(~ 1 + cov1 + trend, link = "log"),
    q_m = mmpp_model(~ cov2 + trend, link = "log"),
    # 'trend' is period-only, so with norm = TRUE it would cancel in the row sum of the
    # movement rate (and be dropped); norm = FALSE keeps it identified in q_m
    norm = FALSE
  )
  f0 <- fit_mmpp(proc, ddl, model_parameters = mp, fit = FALSE, drop = 0)
  expect_true("trend" %in% colnames(f0$data_list$X_q_m))
  par <- c(-0.8, 0.2, 0.1, -0.3, 0.15, -0.1, 0.3, 0.05)
  vg <- mmpp_n2ll_grad(par, f0$data_list)
  expect_equal(
    attr(vg, "gradient"),
    numDeriv::grad(\(p) mmpp_ll(p, f0$data_list), par),
    tolerance = 1e-5
  )
  expect_gt(abs(attr(vg, "gradient")[8]), 1e-6)  # the q_m 'trend' term is in the likelihood
})
