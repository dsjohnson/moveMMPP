test_that("predict_mmpp matches brute-force expm forward-backward smoothing", {
  set.seed(4729)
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
  spar <- make_sim_par(sdm, list(beta_l = c(-0.6, 0.3), beta_q_r = c(-0.2, 0.2), beta_q_m = c(0.4)))
  t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  sim <- sim_mmpp(n = 2, max_time = 20, min_obs = 10, Q = spar$Q, L = spar$L, start_time = t0)
  proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "7 days")
  ddl <- make_design_data(proc, r_base)

  fit <- fit_mmpp(proc, ddl, model_parameters = mp, fit = FALSE)
  fit$par <- c(-0.6, 0.3, -0.2, 0.2, 0.4)

  aux <- seq(t0 + 2 * 86400, t0 + 18 * 86400, by = "3 days")
  pred1 <- predict_mmpp(fit, proc, aux_timestamp = aux, trunc_tol = 0, nthreads = 1)
  pred2 <- predict_mmpp(fit, proc, aux_timestamp = aux, trunc_tol = 0, nthreads = 2)

  # Thread determinism
  expect_identical(as.matrix(pred1$local_state_prob), as.matrix(pred2$local_state_prob))

  # Row sums = 1
  P <- as.matrix(pred1$local_state_prob)
  expect_equal(rowSums(P), rep(1, nrow(P)), tolerance = 1e-10)

  # Sighting rows have exact mass 1 at observed cell
  obs_rows <- which(!is.na(pred1$times$cellx))
  for (i in obs_rows) {
    expect_equal(P[i, pred1$times$cellx[i]], 1.0, tolerance = 1e-12)
  }

  # Compare interior auxiliary rows against brute-force expm forward-backward
  Q <- as.matrix(get_Q(fit))
  lp <- moveMMPP:::extract_linpreds(fit$par, fit$data_list)
  L_vec <- as.numeric(moveMMPP:::load_L(
    fit$data_list$period_l, fit$data_list$cell_l, fit$data_list$fix_l,
    lp$Xb_l, fit$data_list$ns, fit$data_list$np_l,
    moveMMPP:::link_code(fit$data_list$link_l), fit$data_list$a_l
  )[, 1])
  G <- Q - diag(L_vec)

  times <- pred1$times
  for (id_val in unique(times$id)) {
    sub_idx <- which(times$id == id_val)
    sub <- times[sub_idx, ]
    obs_pos <- which(!is.na(sub$cellx))
    for (m in seq_len(length(obs_pos) - 1L)) {
      a <- obs_pos[m]
      b <- obs_pos[m + 1L]
      if (b - a <= 1L) next
      ca <- sub$cellx[a]
      cb <- sub$cellx[b]
      t_a <- as.numeric(sub$timestamp[a])
      t_b <- as.numeric(sub$timestamp[b])
      for (k in (a + 1L):(b - 1L)) {
        t_k <- as.numeric(sub$timestamp[k])
        dt1 <- (t_k - t_a) / 86400
        dt2 <- (t_b - t_k) / 86400
        ea <- numeric(nc); ea[ca] <- 1
        eb <- numeric(nc); eb[cb] <- 1
        fwd <- as.numeric(ea %*% as.matrix(Matrix::expm(G * dt1)))
        bwd <- as.numeric(as.matrix(Matrix::expm(G * dt2)) %*% eb)
        gamma_ex <- fwd * bwd
        gamma_ex <- gamma_ex / sum(gamma_ex)
        expect_equal(as.numeric(P[sub_idx[k], ]), gamma_ex, tolerance = 1e-6)
      }
    }
  }
})
