test_that("S3 extractor, print, summary, and plot methods work on mmpp objects", {
  set.seed(5193)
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
  t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  sim <- sim_mmpp(n = 3, max_time = 25, min_obs = 15, Q = spar$Q, L = spar$L, start_time = t0)
  proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "10 days")
  ddl <- make_design_data(proc, r_base)

  expect_s3_class(ddl, "mmpp_ddl")
  expect_s3_class(mp, "mmpp_cont")
  expect_s3_class(mp$lambda, "mmpp_mod")

  fit <- suppressMessages(fit_mmpp(proc, ddl, model_parameters = mp, hessian = TRUE, nthreads = 2))
  expect_s3_class(fit, "mmpp_fit")

  # Extractors
  cf <- stats::coef(fit)
  expect_named(cf, c("lambda:(Intercept)", "lambda:hab1", "q_r:(Intercept)", "q_r:hab1", "q_m:hab2"))
  V <- stats::vcov(fit)
  expect_equal(dim(V), c(5L, 5L))
  expect_identical(rownames(V), names(cf))

  ll <- stats::logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), fit$log_lik)
  expect_equal(attr(ll, "df"), 5L)
  expect_equal(stats::nobs(fit), sum(!is.na(fit$data_list$cell)))
  expect_equal(stats::AIC(fit), fit$aic)

  ci <- stats::confint(fit)
  expect_equal(dim(ci), c(5L, 2L))
  expect_true(all(ci[, 1] < cf & cf < ci[, 2]))

  # Multi-model AIC table
  fit2 <- suppressMessages(fit_mmpp(
    proc, ddl,
    model_parameters = mmpp_control(
      lambda = mmpp_model(~ 1, link = "log"),
      q_r = mmpp_model(~ 1, link = "log"),
      q_m = mmpp_model(~ 1, link = "log")
    ),
    hessian = FALSE
  ))
  aic_tab <- stats::AIC(fit, fit2)
  expect_s3_class(aic_tab, "data.frame")
  expect_equal(nrow(aic_tab), 2L)

  # Print & summary output
  s <- summary(fit)
  expect_s3_class(s, "summary.mmpp_fit")
  expect_output(print(s), "Summary of MMPP movement model fit")
  expect_output(print(fit), "MMPP movement model fit")
  expect_output(print(ddl), "MMPP design data")
  expect_output(print(mp), "MMPP model specification")
  expect_output(print(mp$lambda), "MMPP model component")

  # UD & pred print/plot
  ud <- get_lim_ud(fit, hpd = c(0.5, 0.95))
  expect_s3_class(ud, "mmpp_ud")
  expect_output(print(ud), "MMPP limiting utilization distribution")

  aux <- seq(t0 + 2 * 86400, t0 + 20 * 86400, by = "3 days")
  pred <- predict_mmpp(fit, proc, aux_timestamp = aux, nthreads = 2)
  expect_s3_class(pred, "mmpp_pred")
  expect_output(print(pred), "MMPP movement path prediction")

  # Plot methods produce valid ggplot objects
  expect_s3_class(plot(fit, what = "ud"), "ggplot")
  expect_s3_class(plot(fit, what = "detection", trans = "log"), "ggplot")
  expect_s3_class(plot(fit, what = "residence"), "ggplot")
  expect_s3_class(plot(fit, what = "rate"), "ggplot")
  expect_s3_class(plot(ud), "ggplot")
  expect_s3_class(plot(ud, col = "hpd_95"), "ggplot")
  expect_s3_class(plot(ddl), "ggplot")
  expect_s3_class(plot(pred), "ggplot")
  expect_s3_class(plot(pred, bg = ud, facet = TRUE, summary = "mode"), "ggplot")
  expect_s3_class(plot(pred, bg = r_base, bg_col = "hab1", prob = "mean"), "ggplot")
})
