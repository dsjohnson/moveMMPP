make_cap_fixture <- function() {
  set.seed(2183)
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  nc <- terra::ncell(r)
  r <- c(terra::setValues(r, rnorm(nc)), terra::setValues(r, rnorm(nc)))
  names(r) <- c("hab1", "hab2")
  set.seed(2184)
  ddl0 <- make_design_data(cell_data = r)
  mp0 <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log"),
    struc = "mult", norm = TRUE
  )
  sdm <- make_sim_dm(ddl0, mp0)
  spar <- make_sim_par(sdm, list(beta_l = c(-0.8, 0.4), beta_q_r = c(-0.3, 0.2), beta_q_m = 0.6))
  sim <- sim_mmpp(n = 3, max_time = 20, min_obs = 12, Q = spar$Q, L = spar$L,
                  start_time = as.POSIXct("2025-01-01 00:00:00", tz = "UTC"))
  proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "7 days")
  ddl <- make_design_data(proc, r)
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log"),
    struc = "mult", norm = TRUE
  )
  list(proc = proc, ddl = ddl, mp = mp)
}

test_that("max_unif stops evaluations with absurd rates instead of hanging", {
  fx <- make_cap_fixture()
  f0 <- suppressMessages(fit_mmpp(fx$proc, fx$ddl, model_parameters = fx$mp, fit = FALSE, hessian = FALSE))
  dl <- f0$data_list
  expect_equal(dl$max_unif, 1e6)
  bad <- c(-0.5, 0.2, 15, 0.2, 0.3) # q_r intercept e^15: alpha * dt ~ 2e7

  t0 <- Sys.time()
  expect_error(mmpp_ll(bad, dl), "^mmpp_unif_cap")
  expect_error(mmpp_n2ll_grad(bad, dl), "^mmpp_unif_cap")
  f_bad <- f0
  f_bad$par <- bad
  expect_error(predict_mmpp(f_bad, fx$proc), "^mmpp_unif_cap")
  expect_error(
    suppressMessages(fit_mmpp(fx$proc, fx$ddl, model_parameters = fx$mp, hessian = FALSE,
                              start = list(beta_l = bad[1:2], beta_q_r = bad[3:4], beta_q_m = bad[5]))),
    "starting values imply more than max_unif"
  )
  expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 20)

  # data_list objects created before max_unif existed get the default cap
  dl_old <- dl
  dl_old$max_unif <- NULL
  expect_error(mmpp_ll(bad, dl_old), "^mmpp_unif_cap")

  # Values below the cap are unaffected; max_unif = 0 disables it
  ok <- c(-0.5, 0.2, 0, 0.2, 0.3)
  dl_off <- dl
  dl_off$max_unif <- 0
  expect_identical(mmpp_ll(ok, dl), mmpp_ll(ok, dl_off))
  expect_identical(mmpp_n2ll_grad(ok, dl), mmpp_n2ll_grad(ok, dl_off))
})

test_that("max_unif does not change sensible fits and warns when it binds", {
  fx <- make_cap_fixture()
  f1 <- suppressMessages(fit_mmpp(fx$proc, fx$ddl, model_parameters = fx$mp, hessian = FALSE))
  f2 <- suppressMessages(fit_mmpp(fx$proc, fx$ddl, model_parameters = fx$mp, hessian = FALSE, max_unif = 0))
  expect_identical(f1$par, f2$par)
  expect_identical(f1$opt$value, f2$opt$value)

  a_hat <- moveMMPP:::mmpp_unif_rate(f1$par, f1$data_list) * max(f1$data_list$dt)
  expect_lt(a_hat, 1e3)
  st <- list(beta_l = c(-0.5, 0), beta_q_r = c(log(0.1), 0), beta_q_m = 0)
  expect_warning(
    suppressMessages(fit_mmpp(fx$proc, fx$ddl, model_parameters = fx$mp, hessian = FALSE,
                              start = st, max_unif = a_hat / 3)),
    "limited by max_unif"
  )
})
