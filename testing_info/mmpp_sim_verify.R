#!/usr/bin/env Rscript
###############################################################################
## Monte Carlo Simulation Verification Suite for moveMMPP (devel)
##
## Verifies statistical & numerical correctness of moveMMPP across repeated
## simulated datasets (default NSIMS = 20; set NSIMS=100 for larger MC study):
##
##   Scenario 1: Masked coastal/ocean habitat (fix = 0 at sea), static Q + TV L
##               (struc = "mult", norm = TRUE, log links)
##               -> checks bias, RMSE, SE calibration (mean SE / emp SD),
##                  95% CI coverage, and limiting UD recovery
##
##   Scenario 2: Full time-varying Q (q_r + q_m) + time-varying L (4 quarters)
##               -> checks bias, SE calibration, 95% CI coverage, and AIC
##                  selection rate over misspecified static-Q model
##
##   Scenario 3: Reversible struc = "logistic" (logit residency link)
##               -> checks parameter recovery, 95% CI coverage, closed-form vs
##                  LU UD agreement, and UD correlation with true UD
##
##   Scenario 4: Path reconstruction calibration (predict_mmpp)
##               -> evaluates smoothed posterior distributions at true hidden
##                  animal locations between sightings (credible-set coverage
##                  and mean distance error vs linear interpolation)
##
## Usage:
##   Rscript testing_info/mmpp_sim_verify.R
##   NSIMS=50 MMPP_THREADS=4 Rscript testing_info/mmpp_sim_verify.R
###############################################################################

suppressPackageStartupMessages({
  library(moveMMPP)
  library(terra)
  library(Matrix)
})

nsims <- as.integer(Sys.getenv("NSIMS", "20"))
nthreads <- as.integer(Sys.getenv("MMPP_THREADS", "4"))

cat("=========================================================================\n")
cat(sprintf("moveMMPP %s — Monte Carlo Verification (nsims = %d, nthreads = %d)\n",
            as.character(packageVersion("moveMMPP")), nsims, nthreads))
cat("=========================================================================\n\n")

summarize_mc <- function(est_mat, se_mat, true_vec, label) {
  ok <- apply(est_mat, 1, \(x) all(is.finite(x))) & apply(se_mat, 1, \(x) all(is.finite(x) & x > 0))
  E <- est_mat[ok, , drop = FALSE]
  S <- se_mat[ok, , drop = FALSE]
  n_ok <- nrow(E)
  bias <- colMeans(E) - true_vec
  emp_sd <- apply(E, 2, sd)
  mean_se <- colMeans(S)
  rmse <- sqrt(colMeans(sweep(E, 2, true_vec)^2))
  lo <- E - 1.96 * S
  hi <- E + 1.96 * S
  cov95 <- colMeans(sweep(lo, 2, true_vec, "<=") & sweep(hi, 2, true_vec, ">="))

  tab <- data.frame(
    parameter = colnames(E),
    true = true_vec,
    mean_est = colMeans(E),
    bias = bias,
    rmse = rmse,
    emp_sd = emp_sd,
    mean_se = mean_se,
    se_ratio = mean_se / emp_sd,
    cov95 = cov95,
    stringsAsFactors = FALSE
  )
  cat(sprintf("--- %s (%d/%d converged) ---\n", label, n_ok, nrow(est_mat)))
  print(tab, digits = 3, row.names = FALSE)
  cat(sprintf("  Mean 95%% CI coverage: %.1f%% | Mean SE/SD ratio: %.2f\n\n",
              100 * mean(cov95), mean(tab$se_ratio)))
  tab
}

## ---------------------------------------------------------------------------
## Shared 15 x 15 masked island landscape (fast & realistic)
## ---------------------------------------------------------------------------
set.seed(4109)
nx <- 15L
r <- terra::rast(nrows = nx, ncols = nx, xmin = 0, xmax = nx, ymin = 0, ymax = nx)
nc <- terra::ncell(r)
xy <- terra::xyFromCell(r, seq_len(nc))
cx <- (xy[, 1] - nx / 2) / (nx / 4)
cy <- (xy[, 2] - nx / 2) / (nx / 4)

# Central island interior masked out as land barrier
dist_isl <- sqrt((xy[, 1] - 7.5)^2 + (xy[, 2] - 7.5)^2) - 2.3
mask_vals <- ifelse(dist_isl < 0, NA_real_, 1)
is_coast <- !is.na(mask_vals) & dist_isl < 2.2
hab1 <- exp(-0.35 * (cx^2 + cy^2)) + 0.25 * rnorm(nc)
hab2 <- sin(cx) * cos(cy) + 0.25 * rnorm(nc)

r_mask <- terra::setValues(r, mask_vals)
r_cov <- c(
  terra::setValues(r, hab1),
  terra::setValues(r, hab2),
  terra::setValues(r, as.numeric(is_coast))
)
names(r_cov) <- c("hab1", "hab2", "is_coast")

ddl_base <- make_design_data(cell_data = r_cov, rast_mask = r_mask)
ns <- nrow(ddl_base$q_r)
valid_cells <- ddl_base$q_r$cell
from_to <- t(as.matrix(ddl_base$q_m[, c("from_cellx", "cellx")])) - 1L
to_idx <- ddl_base$q_m$cellx
from_idx <- ddl_base$q_m$from_cellx
coast_idx <- which(ddl_base$q_r$is_coast == 1)

## ===========================================================================
## SCENARIO 1: Static Q + Time-Varying L with fix = 0 unobservable ocean cells
## ===========================================================================
cat("Running Scenario 1: Masked habitat (fix=0 ocean), static Q + TV L ...\n")
t_s1 <- proc.time()[3]

np1 <- 4L
max_t1 <- 120
true1 <- c(-1.4, 0.6, 0.25, -0.7, 0.35, 0.8) # bl(3), bqr(2), bqm(1)
Q1_true <- moveMMPP:::build_Q_sparse(
  from_to,
  true1[4] + true1[5] * ddl_base$q_r$hab1,
  true1[6] * ddl_base$q_r$hab2[to_idx],
  ns, link_r = 2L, link_m = 2L, norm = TRUE
)
ud1_true <- get_lim_ud(Q = Q1_true)
L1_true <- sapply(seq_len(np1), \(p) {
  lam <- exp(true1[1] + true1[2] * ddl_base$q_r$hab1 + true1[3] * p)
  ifelse(ddl_base$q_r$is_coast == 1, lam, 0)
})

mp1 <- mmpp_control(
  lambda = mmpp_model(~ 1 + hab1 + period, link = "log"),
  q_r = mmpp_model(~ 1 + hab1, link = "log"),
  q_m = mmpp_model(~ hab2, link = "log"),
  struc = "mult", norm = TRUE
)

est1 <- matrix(NA_real_, nsims, length(true1))
se1  <- matrix(NA_real_, nsims, length(true1))
ud1_cor <- numeric(nsims)
ud1_l1  <- numeric(nsims)
t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
breaks1 <- seq(0, max_t1, length.out = np1 + 1L)[-c(1L, np1 + 1L)]
aug1 <- t0 + seq(0, max_t1, length.out = np1 + 1L) * 86400

# Use exact stopping time (min_obs = 25 sightings per animal, matching T = t_M
# in the MMPP likelihood without dropping a long unobservable (t_M, T] tail)
for (s in seq_len(nsims)) {
  set.seed(10000L + s)
  obs <- do.call(rbind, Filter(Negate(is.null), lapply(seq_len(18L), \(k) {
    sim <- sim_mmpp(1, max_time = max_t1 * 4, min_obs = 25, Q = Q1_true, L = L1_true,
                    start_loc = sample(coast_idx, 1L), period_breaks = breaks1 * 4, start_time = t0)
    if (is.null(sim$obs) || nrow(sim$obs) < 25L) return(NULL)
    o <- sim$obs[seq_len(25L), , drop = FALSE]
    o$cell <- valid_cells[o$cell]
    o$id <- k
    o
  })))
  aug1_long <- t0 + seq(0, max_t1 * 4, length.out = np1 + 1L) * 86400
  proc <- process_data(obs, cell_name = "cell", aug_timestamp = aug1_long)
  ddl <- make_design_data(proc, r_cov, rast_mask = r_mask)
  ddl$lambda$fix <- ifelse(ddl$lambda$is_coast == 1, NA_real_, 0.0)
  fit <- suppressMessages(fit_mmpp(
    proc, ddl, model_parameters = mp1,
    start = list(beta_l = c(-1.4, 0.3, 0.1), beta_q_r = c(-0.7, 0), beta_q_m = 0.5),
    hessian = TRUE, nthreads = nthreads
  ))
  if (fit$opt$convergence == 0 && !is.null(fit$vcov)) {
    est1[s, ] <- coef(fit)
    se1[s, ] <- sqrt(diag(vcov(fit)))
    colnames(est1) <- names(coef(fit))
    ud_hat <- get_lim_ud(fit)$ud
    ud1_cor[s] <- cor(ud_hat, ud1_true)
    ud1_l1[s] <- sum(abs(ud_hat - ud1_true))
  }
}
tab1 <- summarize_mc(est1, se1, true1, sprintf("Scenario 1: Static Q + TV L, fix=0 ocean (%.1fs)", proc.time()[3] - t_s1))
cat(sprintf("  UD recovery vs truth: mean cor = %.4f | mean L1 error = %.4f\n\n",
            mean(ud1_cor, na.rm = TRUE), mean(ud1_l1, na.rm = TRUE)))

## ===========================================================================
## SCENARIO 2: Full Time-Varying Q (q_r + q_m) + Time-Varying L (4 quarters)
## ===========================================================================
cat("Running Scenario 2: Full Time-Varying Q + L (4 periods) + AIC selection ...\n")
t_s2 <- proc.time()[3]

set.seed(5117)
np2 <- 4L
max_t2 <- 160
season_sin <- sin(2 * pi * (seq_len(np2) - 1) / np2)
x_std <- (xy[, 1] - nx / 2) / (nx / 2)
sst_stack <- do.call(c, lapply(seq_len(np2), \(p) {
  terra::setValues(r, 0.9 * season_sin[p] * x_std + 0.2 * rnorm(nc))
}))
eff_stack <- do.call(c, lapply(seq_len(np2), \(p) {
  terra::setValues(r, 0.5 * season_sin[p] + 0.4 * (p - 1) / (np2 - 1) + 0.2 * hab1)
}))
sst_mat <- terra::values(sst_stack, mat = TRUE)[valid_cells, , drop = FALSE]
eff_mat <- terra::values(eff_stack, mat = TRUE)[valid_cells, , drop = FALSE]

true2 <- c(-1.8, 0.5, 0.7, -0.9, 0.3, 0.6, 0.7, 0.8) # bl(3), bqr(3), bqm(2)
Q2_list <- lapply(seq_len(np2), \(p) {
  moveMMPP:::build_Q_sparse(
    from_to,
    true2[4] + true2[5] * ddl_base$q_r$hab1 + true2[6] * sst_mat[, p],
    true2[7] * ddl_base$q_r$hab2[to_idx] + true2[8] * sst_mat[to_idx, p],
    ns, link_r = 2L, link_m = 2L, norm = TRUE
  )
})
L2_mat <- sapply(seq_len(np2), \(p) {
  exp(true2[1] + true2[2] * ddl_base$q_r$hab1 + true2[3] * eff_mat[, p])
})

mp2_tv <- mmpp_control(
  lambda = mmpp_model(~ 1 + hab1 + effort, link = "log"),
  q_r = mmpp_model(~ 1 + hab1 + sst, link = "log"),
  q_m = mmpp_model(~ hab2 + sst, link = "log"),
  struc = "mult", norm = TRUE
)
mp2_st <- mmpp_control(
  lambda = mmpp_model(~ 1 + hab1 + effort, link = "log"),
  q_r = mmpp_model(~ 1 + hab1, link = "log"),
  q_m = mmpp_model(~ hab2, link = "log"),
  struc = "mult", norm = TRUE
)

est2 <- matrix(NA_real_, nsims, length(true2))
se2  <- matrix(NA_real_, nsims, length(true2))
aic_wins <- logical(nsims)
breaks2 <- seq(0, max_t2, length.out = np2 + 1L)[-c(1L, np2 + 1L)]
aug2 <- t0 + seq(0, max_t2, length.out = np2 + 1L) * 86400

for (s in seq_len(nsims)) {
  set.seed(20000L + s)
  obs <- do.call(rbind, Filter(Negate(is.null), lapply(seq_len(18L), \(k) {
    sim <- sim_mmpp(1, max_t2, min_obs = 40, Q = Q2_list, L = L2_mat,
                    period_breaks = breaks2, start_time = t0)
    if (is.null(sim$obs) || nrow(sim$obs) < 2L) return(NULL)
    sim$obs$cell <- valid_cells[sim$obs$cell]
    sim$obs$id <- k
    sim$obs
  })))
  proc <- process_data(obs, cell_name = "cell", aug_timestamp = aug2)
  np_o <- max(proc$period)
  ddl <- make_design_data(
    proc, r_cov, rast_mask = r_mask, dynamic_q = TRUE,
    time_covs = list(sst = sst_stack[[seq_len(np_o)]], effort = eff_stack[[seq_len(np_o)]])
  )
  fit_tv <- suppressMessages(fit_mmpp(
    proc, ddl, model_parameters = mp2_tv,
    start = list(beta_l = c(-1.5, 0.3, 0.3), beta_q_r = c(-0.9, 0, 0), beta_q_m = c(0.4, 0)),
    hessian = TRUE, nthreads = nthreads
  ))
  fit_st <- suppressMessages(fit_mmpp(
    proc, ddl, model_parameters = mp2_st,
    start = list(beta_l = c(-1.5, 0.3, 0.3), beta_q_r = c(-0.9, 0), beta_q_m = 0.4),
    hessian = FALSE, nthreads = nthreads
  ))
  if (fit_tv$opt$convergence == 0 && !is.null(fit_tv$vcov)) {
    est2[s, ] <- coef(fit_tv)
    se2[s, ] <- sqrt(diag(vcov(fit_tv)))
    colnames(est2) <- names(coef(fit_tv))
    aic_wins[s] <- AIC(fit_tv) < AIC(fit_st)
  }
}
tab2 <- summarize_mc(est2, se2, true2, sprintf("Scenario 2: Full Time-Varying Q + L (%.1fs)", proc.time()[3] - t_s2))
cat(sprintf("  AIC selected true TV-Q+L over static-Q: %d/%d (%.1f%%)\n\n",
            sum(aic_wins, na.rm = TRUE), sum(!is.na(est2[, 1])), 100 * mean(aic_wins[is.finite(est2[, 1])])))

## ===========================================================================
## SCENARIO 3: Reversible struc = "logistic" (logit residency link) + closed UD
## ===========================================================================
cat("Running Scenario 3: Reversible struc = 'logistic' (logit link + closed UD) ...\n")
t_s3 <- proc.time()[3]

true3 <- c(-1.5, 0.5, -0.4, 0.5, 0.9, -0.7) # bl(2), bqr(2), bqm(2: hab1, hab2)
U_cap <- 2.0
pot_true <- true3[5] * ddl_base$q_r$hab1 + true3[6] * ddl_base$q_r$hab2
Q3_true <- moveMMPP:::build_Q_sparse(
  from_to,
  true3[3] + true3[4] * ddl_base$q_r$hab1,
  pot_true[to_idx] - pot_true[from_idx],
  ns, link_r = 3L, link_m = 4L, norm = FALSE, l_r = 0, u_r = U_cap
)
ud3_true <- get_lim_ud(Q = Q3_true)
L3_true <- exp(true3[1] + true3[2] * ddl_base$q_r$hab1)

mp3 <- mmpp_control(
  lambda = mmpp_model(~ 1 + hab1, link = "log"),
  q_r = mmpp_model(~ 1 + hab1, link = "logit", L = 0, U = U_cap),
  q_m = mmpp_model(~ hab1 + hab2),
  struc = "logistic"
)

est3 <- matrix(NA_real_, nsims, length(true3))
se3  <- matrix(NA_real_, nsims, length(true3))
ud3_cor <- numeric(nsims)
ud3_cl_err <- numeric(nsims)

for (s in seq_len(nsims)) {
  set.seed(30000L + s)
  obs <- do.call(rbind, Filter(Negate(is.null), lapply(seq_len(16L), \(k) {
    sim <- sim_mmpp(1, 100, min_obs = 35, Q = Q3_true, L = L3_true, start_time = t0)
    if (is.null(sim$obs) || nrow(sim$obs) < 2L) return(NULL)
    sim$obs$cell <- valid_cells[sim$obs$cell]
    sim$obs$id <- k
    sim$obs
  })))
  proc <- process_data(obs, cell_name = "cell", aug_timestamp = "25 days")
  ddl <- make_design_data(proc, r_cov, rast_mask = r_mask)
  fit <- suppressMessages(fit_mmpp(
    proc, ddl, model_parameters = mp3,
    start = list(beta_l = c(-1.5, 0.2), beta_q_r = c(0, 0), beta_q_m = c(0.3, -0.3)),
    hessian = TRUE, nthreads = nthreads
  ))
  if (fit$opt$convergence == 0 && !is.null(fit$vcov)) {
    est3[s, ] <- coef(fit)
    se3[s, ] <- sqrt(diag(vcov(fit)))
    colnames(est3) <- names(coef(fit))
    ud_cl <- get_lim_ud(fit, method = "closed")$ud
    ud_lu <- get_lim_ud(fit, method = "lu")$ud
    ud3_cl_err[s] <- max(abs(ud_cl - ud_lu))
    ud3_cor[s] <- cor(ud_cl, ud3_true)
  }
}
tab3 <- summarize_mc(est3, se3, true3, sprintf("Scenario 3: Logistic Form + Logit Link (%.1fs)", proc.time()[3] - t_s3))
cat(sprintf("  UD recovery: mean cor = %.4f | max |closed - LU| = %.2e\n\n",
            mean(ud3_cor, na.rm = TRUE), max(ud3_cl_err, na.rm = TRUE)))

## ===========================================================================
## SCENARIO 4: Path Reconstruction Calibration (predict_mmpp vs true path)
## ===========================================================================
cat("Running Scenario 4: Path reconstruction calibration (predict_mmpp) ...\n")
set.seed(40001L)
sims4 <- lapply(seq_len(12L), \(k) {
  s <- sim_mmpp(1, max_time = 60, min_obs = 25, Q = Q3_true, L = L3_true, start_time = t0)
  s$obs$cell <- valid_cells[s$obs$cell]
  s$obs$id <- k
  s$path$id <- k
  s
})
obs4 <- do.call(rbind, lapply(sims4, `[[`, "obs"))
proc4 <- process_data(obs4, cell_name = "cell", aug_timestamp = "15 days")
ddl4 <- make_design_data(proc4, r_cov, rast_mask = r_mask)
fit4 <- suppressMessages(fit_mmpp(proc4, ddl4, model_parameters = mp3, hessian = FALSE, nthreads = nthreads))

# Evaluate posterior state probabilities at 2-day auxiliary intervals between sightings
aux4 <- seq(t0 + 2 * 86400, t0 + 58 * 86400, by = "2 days")
pred4 <- predict_mmpp(fit4, proc4, aux_timestamp = aux4, trunc_tol = 0, nthreads = nthreads)
P4 <- as.matrix(pred4$local_state_prob)
coords4 <- pred4$cells

in_ci95 <- logical(0)
in_ci50 <- logical(0)
err_mmpp <- numeric(0)
err_lin  <- numeric(0)

for (k in seq_len(12L)) {
  pk <- sims4[[k]]$path
  ok <- sims4[[k]]$obs
  sub_idx <- which(pred4$times$id == k & pred4$times$type == "p")
  if (!length(sub_idx)) next
  ts_p <- as.numeric(pred4$times$timestamp[sub_idx])
  ts_path <- as.numeric(pk$timestamp)
  ts_obs <- as.numeric(ok$timestamp)
  obs_cx <- match(ok$cell, valid_cells)

  for (m in seq_along(sub_idx)) {
    row_i <- sub_idx[m]
    t_cur <- ts_p[m]
    # True cellx at time t_cur (step function from CTMC path)
    step_i <- max(1L, findInterval(t_cur, ts_path))
    true_cx <- pk$loc[step_i]
    prob_vec <- P4[row_i, ]

    # Highest-posterior-density credible set coverage
    ord <- order(prob_vec, decreasing = TRUE)
    cs <- cumsum(prob_vec[ord])
    k95 <- which(cs >= 0.95)[1L]; if (is.na(k95)) k95 <- length(ord)
    k50 <- which(cs >= 0.50)[1L]; if (is.na(k50)) k50 <- length(ord)
    in_ci95 <- c(in_ci95, true_cx %in% ord[seq_len(k95)])
    in_ci50 <- c(in_ci50, true_cx %in% ord[seq_len(k50)])

    # Posterior mean coordinate error vs naive linear interpolation between adjacent sightings
    x_hat <- sum(prob_vec * coords4$x)
    y_hat <- sum(prob_vec * coords4$y)
    tx <- coords4$x[true_cx]
    ty <- coords4$y[true_cx]
    err_mmpp <- c(err_mmpp, sqrt((x_hat - tx)^2 + (y_hat - ty)^2))

    j_obs <- findInterval(t_cur, ts_obs)
    if (j_obs >= 1L && j_obs < length(ts_obs)) {
      w <- (t_cur - ts_obs[j_obs]) / (ts_obs[j_obs + 1L] - ts_obs[j_obs])
      xl <- (1 - w) * coords4$x[obs_cx[j_obs]] + w * coords4$x[obs_cx[j_obs + 1L]]
      yl <- (1 - w) * coords4$y[obs_cx[j_obs]] + w * coords4$y[obs_cx[j_obs + 1L]]
      err_lin <- c(err_lin, sqrt((xl - tx)^2 + (yl - ty)^2))
    }
  }
}

cat(sprintf("  Evaluated %d hidden auxiliary locations across 12 tracks:\n", length(in_ci95)))
cat(sprintf("  50%% HPD credible-set coverage : %.1f%% (nominal 50%%)\n", 100 * mean(in_ci50)))
cat(sprintf("  95%% HPD credible-set coverage : %.1f%% (nominal 95%%)\n", 100 * mean(in_ci95)))
cat(sprintf("  Mean Euclidean error          : MMPP = %.3f vs linear interp = %.3f (%.1f%% reduction)\n\n",
            mean(err_mmpp), mean(err_lin), 100 * (1 - mean(err_mmpp) / mean(err_lin))))

## ===========================================================================
## Automated Verification Assertions
## ===========================================================================
checks <- c(
  s1_cov  = mean(tab1$cov95) >= 0.85,
  s1_ud   = mean(ud1_cor, na.rm = TRUE) >= 0.90,
  s2_cov  = mean(tab2$cov95) >= 0.85,
  s2_aic  = mean(aic_wins[is.finite(est2[, 1])]) >= 0.85,
  s3_cov  = mean(tab3$cov95) >= 0.85,
  s3_ud   = mean(ud3_cor, na.rm = TRUE) >= 0.90 && max(ud3_cl_err, na.rm = TRUE) < 1e-12,
  s4_pred = mean(in_ci95) >= 0.90 && mean(err_mmpp) < mean(err_lin)
)
cat("=== VERIFICATION CHECKS ===\n")
for (nm in names(checks)) {
  cat(sprintf("  %-10s : %s\n", nm, if (checks[[nm]]) "PASS" else "FAIL"))
}
if (!all(checks)) stop("One or more verification checks failed!")
cat("\nALL VERIFICATION CHECKS PASSED.\n")
