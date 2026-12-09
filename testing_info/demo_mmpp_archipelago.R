#!/usr/bin/env Rscript
###############################################################################
## End-to-End Simulation & Workflow Demo for moveMMPP (devel, v0.0.1.9000)
##
## Demonstrates on a realistic masked island-chain ("archipelago") landscape:
##   1. Masked SpatRaster habitat (land barriers = NA, coastal haul-out cells
##      with heterogeneous human population & seasonal effort, open-ocean
##      transit cells with fix = 0 detection rate, and seasonal SST shifts)
##   2. Multi-year (2-year, 8-quarter) time-inhomogeneous MMPP simulation
##   3. process_data() & make_design_data(dynamic_q = TRUE, time_covs = ...)
##   4. Model fitting with exact analytic gradients & OpenMP (nthreads = 4):
##        - fit_st    : static Q, time-varying L (automatic np_q = 1 collapse)
##        - fit_tv    : full time-varying Q (q_r + q_m) and time-varying L
##        - fit_logis : reversible struc = "logistic" (closed-form UD)
##   5. Analytic vs finite-difference gradient check on the full TV model
##   6. S3 model comparison & inference: AIC(), summary(), coef(), confint()
##   7. Period-specific get_Q(), get_lim_ud(hpd = ...), sparse predict_mmpp()
##   8. ggplot2 visualizations saved to a PDF (set DEMO_PDF env var or default
##      tempdir()/mmpp_archipelago_demo.pdf)
###############################################################################

suppressPackageStartupMessages({
  library(moveMMPP)
  library(terra)
  library(Matrix)
  library(ggplot2)
})

nthreads <- as.integer(Sys.getenv("MMPP_THREADS", "4"))
out_pdf <- Sys.getenv("DEMO_PDF", file.path("testing_info", "mmpp_archipelago_demo.pdf"))

cat("======================================================================\n")
cat(sprintf("moveMMPP %s — Archipelago Simulation & Workflow Demo (nthreads = %d)\n",
            as.character(packageVersion("moveMMPP")), nthreads))
cat("======================================================================\n\n")

## ---------------------------------------------------------------------------
## 1. Build masked archipelago habitat & quarterly time-varying covariates
## ---------------------------------------------------------------------------
set.seed(8471)
nx <- 60L
ny <- 30L
np <- 8L          # 8 quarterly periods (2 years)
max_time <- 720   # days

r <- terra::rast(nrows = ny, ncols = nx, xmin = 0, xmax = nx, ymin = 0, ymax = ny)
nc <- terra::ncell(r)
xy <- terra::xyFromCell(r, seq_len(nc))
x <- xy[, 1]
y <- xy[, 2]

# Four islands: interior (dist_isl < 0) is masked out as land barrier
islands <- list(
  c(11, 17, 4.0),
  c(25, 14, 5.0),
  c(39, 16, 3.8),
  c(51, 13, 4.5)
)
dist_isl <- rep(Inf, nc)
for (isl in islands) {
  d <- sqrt((x - isl[1])^2 + (y - isl[2])^2) - isl[3]
  dist_isl <- pmin(dist_isl, d)
}

mask_vals <- ifelse(dist_isl < 0, NA_real_, 1)
is_coast <- !is.na(mask_vals) & dist_isl < 1.5
# Strong human-population gradient peaking near island 2
human_pop <- ifelse(
  is_coast,
  exp(-((x - 25)^2 + (y - 14)^2) / 90) * 2.5 - 0.8 + 0.25 * rnorm(nc),
  0
)
# Nearshore shelf preference
shelf <- exp(-pmax(dist_isl, 0) / 3.5)

r_mask <- terra::setValues(r, mask_vals)
r_cov <- c(
  terra::setValues(r, human_pop),
  terra::setValues(r, shelf),
  terra::setValues(r, as.numeric(is_coast))
)
names(r_cov) <- c("human_pop", "shelf", "is_coast")

# Quarterly time-varying covariates:
#   - sst: east-west seasonal thermal shift affecting residency (q_r) & direction (q_m)
#   - effort: growing + seasonal community observer effort affecting detection (lambda)
season_sin <- sin(2 * pi * (seq_len(np) - 1) / 4)
trend <- seq(0, 1, length.out = np)
x_std <- (x - nx / 2) / (nx / 2)

sst_stack <- do.call(c, lapply(seq_len(np), \(p) {
  terra::setValues(r, 0.9 * season_sin[p] * x_std + 0.15 * rnorm(nc))
}))
eff_stack <- do.call(c, lapply(seq_len(np), \(p) {
  terra::setValues(r, 0.6 * trend[p] + 0.35 * season_sin[p] + 0.2 * human_pop)
}))

## ---------------------------------------------------------------------------
## 2. Simulate time-inhomogeneous sightings for 35 individuals (fix = 0 at sea)
## ---------------------------------------------------------------------------
ddl0 <- make_design_data(cell_data = r_cov, rast_mask = r_mask)
ns <- nrow(ddl0$q_r)
from_to <- t(as.matrix(ddl0$q_m[, c("from_cellx", "cellx")])) - 1L
to_idx <- ddl0$q_m$cellx
valid_cells <- ddl0$q_r$cell

sst_mat <- terra::values(sst_stack, mat = TRUE)[valid_cells, , drop = FALSE]
eff_mat <- terra::values(eff_stack, mat = TRUE)[valid_cells, , drop = FALSE]

true_par <- list(
  beta_l   = c(-2.3, 0.8, 0.7),   # ~ 1 + human_pop + effort (coast only; 0 at sea)
  beta_q_r = c(-1.1, -0.5, 0.45), # ~ 1 + shelf + sst
  beta_q_m = c(1.2, 0.65)         # ~ shelf + sst
)

Q_list <- lapply(seq_len(np), \(p) {
  Xb_r <- true_par$beta_q_r[1] + true_par$beta_q_r[2] * ddl0$q_r$shelf + true_par$beta_q_r[3] * sst_mat[, p]
  Xb_m <- true_par$beta_q_m[1] * ddl0$q_r$shelf[to_idx] + true_par$beta_q_m[2] * sst_mat[to_idx, p]
  moveMMPP:::build_Q_sparse(from_to, Xb_r, Xb_m, ns, link_r = 2L, link_m = 2L, norm = TRUE)
})

L_mat <- sapply(seq_len(np), \(p) {
  lam <- exp(true_par$beta_l[1] + true_par$beta_l[2] * ddl0$q_r$human_pop + true_par$beta_l[3] * eff_mat[, p])
  ifelse(ddl0$q_r$is_coast == 1, lam, 0)
})

t0 <- as.POSIXct("2024-01-01 00:00:00", tz = "UTC")
breaks <- seq(0, max_time, length.out = np + 1L)[-c(1L, np + 1L)]
coast_idx <- which(ddl0$q_r$is_coast == 1)

obs_list <- lapply(seq_len(35L), \(k) {
  cap <- sample(c(12L, 20L, 30L, 45L), 1L)
  s <- sim_mmpp(
    n = 1, max_time = max_time, min_obs = cap,
    Q = Q_list, L = L_mat,
    start_loc = sample(coast_idx, 1L),
    period_breaks = breaks,
    start_time = t0
  )
  if (is.null(s$obs) || nrow(s$obs) < 2L) return(NULL)
  s$obs$cell <- valid_cells[s$obs$cell]
  s$obs$id <- k
  s$obs
})
obs <- do.call(rbind, Filter(Negate(is.null), obs_list))
rownames(obs) <- NULL

cat(sprintf("1. Simulated archipelago: %d admissible cells (%d coastal, %d ocean fix=0)\n",
            ns, length(coast_idx), ns - length(coast_idx)))
cat(sprintf("   %d sightings across %d individuals (median %.0f, range %d-%d per ID)\n\n",
            nrow(obs), length(unique(obs$id)),
            median(table(obs$id)), min(table(obs$id)), max(table(obs$id))))

## ---------------------------------------------------------------------------
## 3. Process sightings & build time-varying design data
## ---------------------------------------------------------------------------
aug_ts <- t0 + seq(0, max_time, length.out = np + 1L) * 86400
proc <- process_data(obs, cell_name = "cell", aug_timestamp = aug_ts)
np_obs <- max(proc$period)

ddl <- make_design_data(
  proc, r_cov,
  rast_mask = r_mask,
  dynamic_q = TRUE,
  time_covs = list(
    sst = sst_stack[[seq_len(np_obs)]],
    effort = eff_stack[[seq_len(np_obs)]]
  )
)
# Open-ocean cells cannot be observed by community scientists
ddl$lambda$fix <- ifelse(ddl$lambda$is_coast == 1, NA_real_, 0.0)
print(ddl)
cat("\n")

## ---------------------------------------------------------------------------
## 4. Fit candidate models with exact analytic gradients & OpenMP
## ---------------------------------------------------------------------------
mp_st <- mmpp_control(
  lambda = mmpp_model(~ 1 + human_pop + effort, link = "log"),
  q_r = mmpp_model(~ 1 + shelf, link = "log"),
  q_m = mmpp_model(~ shelf, link = "log"),
  struc = "mult", norm = TRUE
)

mp_tv <- mmpp_control(
  lambda = mmpp_model(~ 1 + human_pop + effort, link = "log"),
  q_r = mmpp_model(~ 1 + shelf + sst, link = "log"),
  q_m = mmpp_model(~ shelf + sst, link = "log"),
  struc = "mult", norm = TRUE
)

mp_logis <- mmpp_control(
  lambda = mmpp_model(~ 1 + human_pop + effort, link = "log"),
  q_r = mmpp_model(~ 1 + shelf + sst, link = "log"),
  q_m = mmpp_model(~ shelf + sst),
  struc = "logistic"
)

mean_dt <- mean(proc$delta[!is.na(proc$cell) & !is.na(proc$delta)], na.rm = TRUE)
l0 <- log(max(1 / mean_dt, 1e-3))

cat("2. Fitting models (analytic gradients, nthreads =", nthreads, ")...\n")

t1 <- proc.time()[3]
fit_st <- suppressMessages(fit_mmpp(
  proc, ddl, model_parameters = mp_st,
  start = list(beta_l = c(l0, 0.5, 0.2), beta_q_r = c(-1.0, 0), beta_q_m = 0.5),
  hessian = TRUE, nthreads = nthreads
))
t_st <- proc.time()[3] - t1
cat(sprintf("   fit_st    (static Q, TV L; np_q = %d) : %.2f s (conv = %d)\n",
            fit_st$data_list$np_q, t_st, fit_st$opt$convergence))

t1 <- proc.time()[3]
fit_tv <- suppressMessages(fit_mmpp(
  proc, ddl, model_parameters = mp_tv,
  start = list(beta_l = c(l0, 0.5, 0.2), beta_q_r = c(-1.0, 0, 0), beta_q_m = c(0.5, 0)),
  hessian = TRUE, nthreads = nthreads
))
t_tv <- proc.time()[3] - t1
cat(sprintf("   fit_tv    (TV Q + TV L;    np_q = %d) : %.2f s (conv = %d)\n",
            fit_tv$data_list$np_q, t_tv, fit_tv$opt$convergence))

t1 <- proc.time()[3]
fit_logis <- suppressMessages(fit_mmpp(
  proc, ddl, model_parameters = mp_logis,
  start = list(beta_l = c(l0, 0.5, 0.2), beta_q_r = c(-1.0, 0, 0), beta_q_m = c(0.5, 0)),
  hessian = TRUE, nthreads = nthreads
))
t_logis <- proc.time()[3] - t1
cat(sprintf("   fit_logis (logistic TV Q;  np_q = %d) : %.2f s (conv = %d)\n\n",
            fit_logis$data_list$np_q, t_logis, fit_logis$opt$convergence))

## ---------------------------------------------------------------------------
## 5. Verify exact analytic gradient vs numDeriv::grad at MLE
## ---------------------------------------------------------------------------
dl_check <- fit_tv$data_list
dl_check$drop <- 0
vg <- mmpp_n2ll_grad(fit_tv$par, dl_check)
g_ana <- attr(vg, "gradient")
g_num <- numDeriv::grad(\(p) mmpp_ll(p, dl_check), fit_tv$par)
cat(sprintf("3. Gradient check at MLE: max |analytic - finite_diff| = %.2e\n\n",
            max(abs(g_ana - g_num))))

## ---------------------------------------------------------------------------
## 6. Model selection, summary, and parameter recovery
## ---------------------------------------------------------------------------
cat("4. AIC model comparison:\n")
print(AIC(fit_st, fit_tv, fit_logis))

cat("\n5. Summary of full time-varying Q + L model:\n")
print(summary(fit_tv))

cat("\n6. Parameter recovery (true vs MLE & 95% CI):\n")
par_true <- unlist(true_par, use.names = FALSE)
ci <- confint(fit_tv)
rec <- data.frame(
  parameter = names(coef(fit_tv)),
  true = par_true,
  est = as.numeric(coef(fit_tv)),
  se = sqrt(diag(vcov(fit_tv))),
  lo95 = ci[, 1],
  hi95 = ci[, 2],
  covered = par_true >= ci[, 1] & par_true <= ci[, 2]
)
print(rec, digits = 3, row.names = FALSE)

## ---------------------------------------------------------------------------
## 7. Period-specific UDs (incl. closed-form logistic check) & path prediction
## ---------------------------------------------------------------------------
ud_p2 <- get_lim_ud(fit_tv, period = 2L, hpd = c(0.5, 0.95))
ud_p4 <- get_lim_ud(fit_tv, period = 4L, hpd = c(0.5, 0.95))

# Verify closed-form vs LU UD on logistic model
t_lu <- proc.time()[3]
ud_log_lu <- get_lim_ud(fit_logis, period = 2L, method = "lu")
t_lu <- proc.time()[3] - t_lu

t_cl <- proc.time()[3]
ud_log_cl <- get_lim_ud(fit_logis, period = 2L, method = "closed")
t_cl <- proc.time()[3] - t_cl

cat(sprintf("\n7. Logistic UD check (period 2): max |closed - lu| = %.2e (LU %.4fs vs closed %.4fs)\n",
            max(abs(ud_log_cl$ud - ud_log_lu$ud)), t_lu, t_cl))

# Sparse forward-backward path reconstruction at 15-day intervals
aux_ts <- seq(t0 + 15 * 86400, t0 + (max_time - 15) * 86400, by = "15 days")
t_p <- proc.time()[3]
pred <- predict_mmpp(fit_tv, proc, aux_timestamp = aux_ts, nthreads = nthreads)
t_p <- proc.time()[3] - t_p
cat(sprintf("8. predict_mmpp() (%d rows, %d threads): %.3f s\n", nrow(pred$times), nthreads, t_p))
print(pred)

## ---------------------------------------------------------------------------
## 8. Generate S3 diagnostic & spatial plots
## ---------------------------------------------------------------------------
cat(sprintf("\n9. Writing plots to %s ...\n", out_pdf))
grDevices::pdf(out_pdf, width = 8.5, height = 5)
print(plot(ddl, col = "shelf", period = 1) + ggtitle("Archipelago Habitat (shelf) & Observed Coastal Cells"))
print(plot(fit_tv, what = "ud", period = 2, trans = "sqrt") + ggtitle("Limiting UD - Period 2 (positive SST gradient)"))
print(plot(fit_tv, what = "ud", period = 4, trans = "sqrt") + ggtitle("Limiting UD - Period 4 (negative SST gradient)"))
print(plot(fit_tv, what = "detection", period = 1, trans = "log") + ggtitle("Coastal Detection Rate (log) - Period 1"))
print(plot(fit_tv, what = "detection", period = 8, trans = "log") + ggtitle("Coastal Detection Rate (log) - Period 8"))
print(plot(fit_tv, what = "residence", period = 2, trans = "log") + ggtitle("Expected Cell Residence Time (log) - Period 2"))

# Pick 2 individuals with >= 15 sightings for path reconstruction plots
top_ids <- names(sort(table(obs$id), decreasing = TRUE))[1:2]
print(plot(pred, id = top_ids, facet = TRUE, bg = ud_p2, bg_trans = "sqrt", zoom = FALSE) +
        ggtitle("Reconstructed Movement Paths Over Limiting UD (2 individuals)"))
print(plot(pred, id = top_ids[1], prob = "max", summary = "mode") +
        ggtitle(paste("Uncertainty Corridor & Modal Path - Individual", top_ids[1])))
grDevices::dev.off()
cat("Done.\n")
