#!/usr/bin/env Rscript
###############################################################################
## Benchmark: Time-Varying Q & L Models on a Multi-Year Sightings Dataset
##
## Simulates a 3-year quarterly (12-period) community-sightings dataset on a
## 50x50 (2,500-cell) and 100x100 (10,000-cell) habitat grid with:
##   - Time-varying detection rate lambda (effort/season + spatial accessibility)
##   - Time-varying residency rate q_r (seasonal SST anomaly + habitat)
##   - Time-varying directional movement q_m (seasonal SST gradient + habitat)
##   - 30 individuals, ~1,000 sightings across 3 years
##
## Compares:
##   1. Static-Q / TV-L vs TV-Q_r / TV-L vs full TV-Q (q_r + q_m) / TV-L
##   2. Likelihood, analytic gradient, full fit_mmpp() (1 vs 4 threads), and
##      predict_mmpp() timings + peak OS RSS + R heap + parameter recovery.
###############################################################################

suppressPackageStartupMessages({
  library(moveMMPP)
  library(terra)
  library(Matrix)
})

run_tv_bench <- function(nx, n_ind = 30L, n_years = 3L, seed = 6219L) {
  set.seed(seed)
  np <- n_years * 4L # quarterly periods (12 periods over 3 years)
  max_time <- 365 * n_years

  r <- terra::rast(nrows = nx, ncols = nx, xmin = 0, xmax = nx, ymin = 0, ymax = nx)
  nc <- terra::ncell(r)
  xy <- terra::xyFromCell(r, seq_len(nc))
  cx <- (xy[, 1] - nx / 2) / (nx / 4)
  cy <- (xy[, 2] - nx / 2) / (nx / 4)

  # Static spatial covariates: coastal accessibility (hab1) and foraging quality (hab2)
  hab1 <- exp(-0.35 * (cx^2 + cy^2)) + 0.2 * rnorm(nc)
  hab2 <- sin(cx) * cos(cy) + 0.2 * rnorm(nc)
  r_base <- c(terra::setValues(r, hab1), terra::setValues(r, hab2))
  names(r_base) <- c("hab1", "hab2")

  # Time-varying quarterly covariates: seasonal SST shift (north-south oscillation) & effort trend
  season_sin <- sin(2 * pi * (seq_len(np) - 1) / 4)
  year_trend <- seq(0, 1, length.out = np)
  sst_stack <- do.call(c, lapply(seq_len(np), \(p) {
    val <- 0.8 * season_sin[p] * (cy / max(abs(cy))) + 0.15 * rnorm(nc)
    terra::setValues(r, val)
  }))
  eff_stack <- do.call(c, lapply(seq_len(np), \(p) {
    val <- 0.5 * year_trend[p] + 0.3 * season_sin[p] + 0.2 * hab1
    terra::setValues(r, val)
  }))

  # True parameters for time-inhomogeneous simulation
  true_beta_l   <- c(-4.0, 0.5, 0.8)   # ~ 1 + hab1 + effort
  true_beta_q_r <- c(-2.2, 0.3, 0.4)   # ~ 1 + hab1 + sst
  true_beta_q_m <- c(0.6, 0.5)         # ~ hab2 + sst

  # Build period-specific Q_list and L_mat for simulation
  ddl_base <- make_design_data(cell_data = r_base)
  from_to <- t(as.matrix(ddl_base$q_m[, c("from_cellx", "cellx")])) - 1L
  to_idx <- ddl_base$q_m$cellx

  sst_mat <- terra::values(sst_stack, mat = TRUE)
  eff_mat <- terra::values(eff_stack, mat = TRUE)

  Q_list <- lapply(seq_len(np), \(p) {
    Xb_r <- true_beta_q_r[1] + true_beta_q_r[2] * hab1 + true_beta_q_r[3] * sst_mat[, p]
    Xb_m <- true_beta_q_m[1] * hab2[to_idx] + true_beta_q_m[2] * sst_mat[to_idx, p]
    moveMMPP:::build_Q_sparse(from_to, Xb_r, Xb_m, nc, link_r = 2L, link_m = 2L, norm = TRUE)
  })
  L_mat <- sapply(seq_len(np), \(p) {
    exp(true_beta_l[1] + true_beta_l[2] * hab1 + true_beta_l[3] * eff_mat[, p])
  })

  # Simulate 30 individuals over 3 years
  t0 <- as.POSIXct("2022-01-01 00:00:00", tz = "UTC")
  breaks <- seq(0, max_time, length.out = np + 1L)[-c(1L, np + 1L)]
  center_cells <- which(abs(cx) < 1.2 & abs(cy) < 1.2)
  obs_list <- lapply(seq_len(n_ind), \(k) {
    s <- sim_mmpp(
      n = 1, max_time = max_time, min_obs = 40,
      Q = Q_list, L = L_mat,
      start_loc = sample(center_cells, 1L),
      period_breaks = breaks,
      start_time = t0
    )
    if (is.null(s$obs) || nrow(s$obs) < 2L) return(NULL)
    s$obs$id <- k
    s$obs
  })
  obs <- do.call(rbind, Filter(Negate(is.null), obs_list))
  rownames(obs) <- NULL

  # Period boundaries matching simulation
  aug_ts <- t0 + seq(0, max_time, length.out = np + 1L) * 86400
  proc <- process_data(obs, cell_name = "cell", aug_timestamp = aug_ts)
  np_obs <- max(proc$period)
  if (np_obs < np) {
    sst_stack <- sst_stack[[seq_len(np_obs)]]
    eff_stack <- eff_stack[[seq_len(np_obs)]]
  }

  t_ddl0 <- proc.time()[3]
  ddl_tv <- make_design_data(
    proc, r_base,
    dynamic_q = TRUE,
    time_covs = list(sst = sst_stack, effort = eff_stack)
  )
  t_ddl <- proc.time()[3] - t_ddl0

  mp_full <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + effort, link = "log"),
    q_r = mmpp_model(~ 1 + hab1 + sst, link = "log"),
    q_m = mmpp_model(~ hab2 + sst, link = "log"),
    struc = "mult", norm = TRUE
  )
  mp_qr_only <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + effort, link = "log"),
    q_r = mmpp_model(~ 1 + hab1 + sst, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log"),
    struc = "mult", norm = TRUE
  )
  mp_static_q <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + effort, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log"),
    struc = "mult", norm = TRUE
  )

  # Single-eval benchmarks (1 thr vs 4 thr) for full TV Q + L
  f0 <- fit_mmpp(proc, ddl_tv, model_parameters = mp_full, fit = FALSE, nthreads = 1L)
  dl <- f0$data_list
  par_true <- c(true_beta_l, true_beta_q_r, true_beta_q_m)

  dl$nthreads <- 1L
  invisible(mmpp_ll(par_true, dl))
  t_ll_1 <- median(replicate(3, { t1 <- proc.time()[3]; mmpp_ll(par_true, dl); proc.time()[3] - t1 }))
  t_gr_1 <- median(replicate(3, { t1 <- proc.time()[3]; mmpp_n2ll_grad(par_true, dl); proc.time()[3] - t1 }))

  dl$nthreads <- 4L
  invisible(mmpp_ll(par_true, dl))
  t_ll_4 <- median(replicate(3, { t1 <- proc.time()[3]; mmpp_ll(par_true, dl); proc.time()[3] - t1 }))
  t_gr_4 <- median(replicate(3, { t1 <- proc.time()[3]; mmpp_n2ll_grad(par_true, dl); proc.time()[3] - t1 }))

  # Empirical starting intercepts based on mean inter-sighting interval (days)
  mean_dt <- mean(proc$delta[!is.na(proc$cell) & !is.na(proc$delta)], na.rm = TRUE)
  l0 <- log(max(1 / mean_dt, 1e-3))

  # Full model fits (4 threads, exact gradient + Hessian)
  t_f1 <- proc.time()[3]
  fit_st <- suppressMessages(fit_mmpp(
    proc, ddl_tv, model_parameters = mp_static_q,
    start = list(beta_l = c(l0, 0, 0), beta_q_r = c(-1.5, 0), beta_q_m = 0),
    hessian = TRUE, nthreads = 4L
  ))
  t_fit_st <- proc.time()[3] - t_f1

  t_f2 <- proc.time()[3]
  fit_qr <- suppressMessages(fit_mmpp(
    proc, ddl_tv, model_parameters = mp_qr_only,
    start = list(beta_l = c(l0, 0, 0), beta_q_r = c(-1.5, 0, 0), beta_q_m = 0),
    hessian = TRUE, nthreads = 4L
  ))
  t_fit_qr <- proc.time()[3] - t_f2

  t_f3 <- proc.time()[3]
  fit_full <- suppressMessages(fit_mmpp(
    proc, ddl_tv, model_parameters = mp_full,
    start = list(beta_l = c(l0, 0, 0), beta_q_r = c(-1.5, 0, 0), beta_q_m = c(0, 0)),
    hessian = TRUE, nthreads = 4L
  ))
  t_fit_full <- proc.time()[3] - t_f3

  # Sparse path reconstruction on full TV Q + L model (monthly auxiliary times)
  aux_ts <- seq(t0 + 15 * 86400, t0 + (max_time - 15) * 86400, by = "30 days")
  t_p0 <- proc.time()[3]
  pred <- predict_mmpp(fit_full, proc, aux_timestamp = aux_ts, nthreads = 4L)
  t_pred <- proc.time()[3] - t_p0

  aic_tab <- stats::AIC(fit_st, fit_qr, fit_full)
  cat(sprintf("\n=== Multi-Year TV Benchmark: %dx%d (%d cells), %d IDs, %d sightings (%d total rows), %d periods ===\n",
              nx, nx, nc, length(unique(obs$id)), nrow(obs), nrow(proc), np_obs))
  cat(sprintf("  make_design_data (dynamic_q=TRUE): %.3fs | data_list size: %.1f MB\n",
              t_ddl, as.numeric(object.size(fit_full$data_list)) / 1024^2))
  cat(sprintf("  Full TV Q+L eval: ll(1t)=%.4fs, ll(4t)=%.4fs | grad(1t)=%.4fs, grad(4t)=%.4fs\n",
              t_ll_1, t_ll_4, t_gr_1, t_gr_4))
  cat(sprintf("  Full fit_mmpp (4t): static-Q=%.2fs (np_q=%d) | TV-q_r=%.2fs (np_q=%d) | full TV-Q+L=%.2fs (np_q=%d, conv=%d)\n",
              t_fit_st, fit_st$data_list$np_q,
              t_fit_qr, fit_qr$data_list$np_q,
              t_fit_full, fit_full$data_list$np_q, fit_full$opt$convergence))
  cat(sprintf("  predict_mmpp (4t, %d rows): %.3fs | sparsity: %.2f%% non-zero\n",
              nrow(pred$times), t_pred,
              100 * length(pred$local_state_prob@x) / (as.numeric(nrow(pred$times)) * nc)))
  cat("  Model comparison (AIC):\n")
  print(aic_tab)
  cat("  Parameter recovery (full TV Q + L):\n")
  rec <- data.frame(
    param = names(stats::coef(fit_full)),
    true = par_true,
    est = as.numeric(stats::coef(fit_full)),
    se = sqrt(diag(stats::vcov(fit_full)))
  )
  rec$z_err <- (rec$est - rec$true) / rec$se
  print(rec, digits = 3, row.names = FALSE)
  flush.console()
}

run_tv_bench(50L, n_ind = 30L, n_years = 3L, seed = 6219L)
run_tv_bench(100L, n_ind = 30L, n_years = 3L, seed = 7321L)
