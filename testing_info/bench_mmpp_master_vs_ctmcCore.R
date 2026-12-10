#!/usr/bin/env Rscript
###############################################################################
## Benchmark: moveMMPP 'master' (baseline) vs optimized 'ctmcCore'
##
## Installs both versions into isolated libraries under BENCH_WORK (default:
## tempdir()/mmpp_bench) and runs each mode in its own fresh R subprocess
## (measuring wall time as median of 3 reps after warm-up, R heap peak via
## gc(), and OS peak RSS via /usr/bin/time -l on macOS).
##
## Checks:
##   - -2 log L agreement across 3 parameter vectors (rel tol 1e-8):
##       master vs ctmcCore (drop = 0, drop = 1e-8, 1 & 4 threads, grad)
##   - get_Q() and get_lim_ud() exact agreement (abs tol 1e-10)
##   - Full fit_mmpp() MLE agreement (-2ll, par, sqrt(diag(vcov)))
##   - Speed-up & memory reduction across 400, 2,500, 10,000, 40,000 cells
##
## Additional checks (ported from walk's bench_walk_master_vs_ctmcCore.R), each with a
## tolerance (TOL below) and a PASS/FAIL line at the end:
##   - -2ll ACCURACY: master and ctmcCore at eq_prec = 1e-8 against a tight-eq_prec
##     reference (REF_EQ_PREC); the master and ctmcCore references must agree with each other
##   - predict_mmpp() (sightings + daily aux times, ctmcCore only; master has no predictor):
##       accuracy against a tight-eq_prec reference, rows sum to 1,
##       threads (1 vs 4) and drop (0 vs 1e-8) invariance, one joint call = per-individual calls
##   - -2ll thread invariance (1 vs 4 threads) and by_id: sum of per-individual = total
##   - analytic gradient (mmpp_n2ll_grad) vs central finite differences (grids <= FD_MAX_CELLS)
##   - get_lim_ud() for struc = "logistic": closed form vs LU
##   - predict_mmpp() timing (1 and 4 threads)
## The accuracy checks are the ones that catch truncation regressions such as the
## poisson_window issue fixed in ctmcCore 0.1.1: master-vs-ctmcCore agreement alone cannot,
## because master has its own truncation error of similar size.
###############################################################################

suppressPackageStartupMessages({
  library(terra)
  library(Matrix)
})

repo_root <- normalizePath(".", mustWork = TRUE)
work_dir <- Sys.getenv("BENCH_WORK", file.path(tempdir(), "mmpp_bench"))
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- Sys.getenv("BENCH_OUT", file.path(repo_root, "testing_info"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
t_bench_start <- Sys.time()

REF_EQ_PREC <- as.numeric(Sys.getenv("BENCH_REF_EQ_PREC", "1e-12"))  # tight reference for accuracy checks
FD_MAX_CELLS <- as.integer(Sys.getenv("BENCH_FD_MAX_CELLS", "2500"))  # finite-difference gradient check up to this many cells
TOL <- list(
  ll_rel   = 1e-8,   # -2ll master vs ctmcCore (relative)
  ll_acc   = 1e-8,   # -2ll error vs tight reference (relative)
  ref      = 1e-9,   # master vs ctmcCore tight references must agree (relative)
  q        = 1e-10,  # get_Q diagonal (absolute)
  ud       = 1e-10,  # get_lim_ud (absolute), incl. logistic closed vs LU
  pred_acc = 1e-6,   # predict_mmpp error vs tight reference (absolute probability)
  pred_inv = 1e-10,  # predict_mmpp threads / joint-vs-per-individual (absolute)
  pred_drop = 1e-6,  # predict_mmpp drop = 1e-8 vs drop = 0 (absolute)
  rowsum   = 1e-10,  # predict_mmpp rows sum to 1
  inv      = 1e-10,  # -2ll thread invariance and by_id sum (absolute)
  grad_fd  = 1e-5    # analytic vs finite-difference gradient (relative to max(1, |grad|))
)

run_cmd <- function(cmd, args, wd = NULL, env = character()) {
  old <- if (!is.null(wd)) setwd(wd)
  on.exit(if (!is.null(old)) setwd(old))
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE, env = env))
  st <- attr(out, "status")
  if (!is.null(st) && st != 0) {
    cat(out, sep = "\n")
    stop(cmd, " failed with status ", st)
  }
  out
}

master_sha <- run_cmd("git", c("rev-parse", "--short", "master"), wd = repo_root)[1]
ctmcCore_sha <- run_cmd("git", c("rev-parse", "--short", "HEAD"), wd = repo_root)[1]
cat(sprintf("== Building moveMMPP master (%s) and ctmcCore (%s)\n", master_sha, ctmcCore_sha))

# 1. Install master via detached git worktree
src_master <- file.path(work_dir, "src_master")
if (dir.exists(src_master)) {
  try(run_cmd("git", c("worktree", "remove", "--force", src_master), wd = repo_root), silent = TRUE)
  unlink(src_master, recursive = TRUE)
}
run_cmd("git", c("worktree", "prune"), wd = repo_root)
run_cmd("git", c("worktree", "add", "--force", "--detach", src_master, "master"), wd = repo_root)
unlink(list.files(file.path(src_master, "src"), "\\.(o|so|dll)$", full.names = TRUE))

lib_master <- file.path(work_dir, "lib_master")
lib_ctmcCore <- file.path(work_dir, "lib_ctmcCore")
unlink(c(lib_master, lib_ctmcCore), recursive = TRUE)
dir.create(lib_master, recursive = TRUE)
dir.create(lib_ctmcCore, recursive = TRUE)

install_pkg <- function(src, lib) {
  run_cmd(
    file.path(R.home("bin"), "R"),
    c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "-l", shQuote(lib), shQuote(src)),
    env = paste0("R_LIBS=", paste(c(lib, .libPaths()), collapse = .Platform$path.sep))
  )
}

install_pkg(src_master, lib_master)

src_ctmcCore <- file.path(work_dir, "src_ctmcCore")
unlink(src_ctmcCore, recursive = TRUE)
dir.create(src_ctmcCore, recursive = TRUE)
items <- setdiff(list.files(repo_root, all.files = FALSE), c("testing_info", "moveMMPP.Rproj"))
for (it in items) {
  file.copy(file.path(repo_root, it), src_ctmcCore, recursive = TRUE)
}
unlink(list.files(file.path(src_ctmcCore, "src"), "\\.(o|so|dll)$", full.names = TRUE))
install_pkg(src_ctmcCore, lib_ctmcCore)
cat("Installed both versions cleanly.\n\n")

# Run an R snippet in a clean child process, recording wall time, R heap peak, and OS peak RSS
run_isolated <- function(lib, script_body, in_obj) {
  data_rds <- tempfile("in_", tmpdir = work_dir, fileext = ".rds")
  res_rds <- tempfile("out_", tmpdir = work_dir, fileext = ".rds")
  script_f <- tempfile("child_", tmpdir = work_dir, fileext = ".R")
  saveRDS(in_obj, data_rds)
  full_code <- paste0(
    ".libPaths(c(", deparse(lib), ", .libPaths()))\n",
    "suppressPackageStartupMessages({ library(moveMMPP); library(terra); library(Matrix) })\n",
    "IN <- readRDS(", deparse(data_rds), ")\n",
    "gc(reset = TRUE)\n",
    script_body, "\n",
    "g <- gc()\n",
    "OUT$r_heap_peak_mb <- sum(g[, 'max used'] * c(if (.Machine$sizeof.pointer == 8) 56 else 28, 8)) / 1024^2\n",
    "saveRDS(OUT, ", deparse(res_rds), ")\n"
  )
  writeLines(full_code, script_f)
  time_out <- suppressWarnings(system2(
    "/usr/bin/time",
    c("-l", file.path(R.home("bin"), "Rscript"), "--vanilla", shQuote(script_f)),
    stdout = TRUE, stderr = TRUE
  ))
  st <- attr(time_out, "status")
  if (!is.null(st) && st != 0) {
    cat(time_out, sep = "\n")
    stop("Isolated run failed")
  }
  rss_line <- grep("maximum resident set size", time_out, value = TRUE)
  rss_mb <- if (length(rss_line)) {
    as.numeric(sub("^[[:space:]]*([0-9]+).*", "\\1", rss_line[1])) / 1024^2
  } else {
    NA_real_
  }
  fp_line <- grep("peak memory footprint", time_out, value = TRUE)
  fp_mb <- if (length(fp_line)) {
    as.numeric(sub("^[[:space:]]*([0-9]+).*", "\\1", fp_line[1])) / 1024^2
  } else {
    NA_real_
  }
  out <- readRDS(res_rds)
  out$rss_peak_mb <- rss_mb
  out$footprint_peak_mb <- fp_mb
  out
}

simulate_case <- function(nx, n_ind, max_time, min_obs, seed) {
  body <- '
    set.seed(IN$seed)
    nx <- IN$nx
    r <- terra::rast(nrows = nx, ncols = nx, xmin = 0, xmax = nx, ymin = 0, ymax = nx)
    nc <- terra::ncell(r)
    xy <- terra::xyFromCell(r, seq_len(nc))
    cx <- (xy[, 1] - nx / 2) / (nx / 4)
    cy <- (xy[, 2] - nx / 2) / (nx / 4)
    h1 <- exp(-0.3 * (cx^2 + cy^2)) + 0.25 * rnorm(nc)
    h2 <- sin(cx) * cos(cy) + 0.25 * rnorm(nc)
    r_cov <- c(terra::setValues(r, h1), terra::setValues(r, h2))
    names(r_cov) <- c("hab1", "hab2")
    ddl0 <- make_design_data(cell_data = r_cov)
    mp <- mmpp_control(
      lambda = mmpp_model(~ 1 + hab1, link = "log"),
      q_r = mmpp_model(~ 1 + hab1, link = "log"),
      q_m = mmpp_model(~ hab2, link = "log"),
      struc = "mult", norm = TRUE
    )
    sdm <- make_sim_dm(ddl0, mp)
    spar <- make_sim_par(sdm, list(beta_l = c(-0.6, 0.4), beta_q_r = c(-0.2, 0.3), beta_q_m = c(0.6)))
    t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
    center_cells <- which(abs(cx) < 1.2 & abs(cy) < 1.2)
    obs_list <- vector("list", IN$n_ind)
    for (k in seq_len(IN$n_ind)) {
      s <- sim_mmpp(n = 1, max_time = IN$max_time, min_obs = IN$min_obs,
                    Q = spar$Q, L = spar$L, start_loc = sample(center_cells, 1L),
                    start_time = t0)
      s$obs$id <- k
      obs_list[[k]] <- s$obs
    }
    obs <- do.call(rbind, obs_list)
    rownames(obs) <- NULL
    OUT <- list(obs = obs, h1 = h1, h2 = h2, nx = nx)
  '
  run_isolated(lib_ctmcCore, body, list(nx = nx, n_ind = n_ind, max_time = max_time, min_obs = min_obs, seed = seed))
}

pars_eval <- list(
  p1 = c(-0.6, 0.4, -0.05, -0.2, 0.3, 0.6),
  p2 = c(-1.0, 0.2,  0.10,  0.3, -0.2, 0.3),
  p3 = c(-0.3, 0.6, -0.15, -0.5, 0.5, 0.9)
)

cases <- list(
  list(name = "20x20 (400)",       nx = 20L,  n_ind = 10L, max_time = 28, min_obs = 18L, seed = 1041L, do_fit = TRUE),
  list(name = "50x50 (2,500)",     nx = 50L,  n_ind = 15L, max_time = 28, min_obs = 20L, seed = 2042L, do_fit = TRUE),
  list(name = "100x100 (10,000)",  nx = 100L, n_ind = 20L, max_time = 28, min_obs = 20L, seed = 3043L, do_fit = FALSE),
  list(name = "200x200 (40,000)",  nx = 200L, n_ind = 20L, max_time = 28, min_obs = 20L, seed = 4044L, do_fit = FALSE)
)

lik_rows <- list()
fit_rows <- list()
acc_rows <- list()

prep_snippet <- '
  nx <- IN$nx
  r <- terra::rast(nrows = nx, ncols = nx, xmin = 0, xmax = nx, ymin = 0, ymax = nx)
  r_cov <- c(terra::setValues(r, IN$h1), terra::setValues(r, IN$h2))
  names(r_cov) <- c("hab1", "hab2")
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + period, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log"),
    struc = "mult", norm = TRUE
  )
  t0 <- proc.time()[3]
  proc <- process_data(IN$obs, cell_name = "cell", aug_timestamp = "7 days")
  ddl <- make_design_data(proc, r_cov)
  f0 <- fit_mmpp(proc, ddl, model_parameters = mp, fit = FALSE)
  t_prep <- proc.time()[3] - t0
  dl <- f0$data_list
'

for (cs in cases) {
  cat(sprintf("---- Case: %s ----\n", cs$name))
  sim_dat <- simulate_case(cs$nx, cs$n_ind, cs$max_time, cs$min_obs, cs$seed)
  n_obs <- nrow(sim_dat$obs)
  in_case <- list(obs = sim_dat$obs, h1 = sim_dat$h1, h2 = sim_dat$h2, nx = cs$nx, pars = pars_eval,
                  ref_eq_prec = REF_EQ_PREC, fd_max_cells = FD_MAX_CELLS)
  
  # Master isolated run (likelihood + Q + UD)
  r_m <- run_isolated(lib_master, paste0(prep_snippet, '
    invisible(mmpp_ll(IN$pars[[1]], dl))
    vals <- numeric(length(IN$pars))
    times <- numeric(length(IN$pars))
    for (k in seq_along(IN$pars)) {
      reps <- replicate(3, { t1 <- proc.time()[3]; v <<- mmpp_ll(IN$pars[[k]], dl); proc.time()[3] - t1 })
      vals[k] <- v
      times[k] <- median(reps)
    }
    f_ref <- list(par = IN$pars[[1]], data_list = dl)
    Q_diag <- as.numeric(Matrix::diag(get_Q(f_ref)))
    ud_val <- if (nx <= 100L) get_lim_ud(f_ref)$ud else NULL
    dl_ref <- dl; dl_ref$eq_prec <- IN$ref_eq_prec
    val_ref <- mmpp_ll(IN$pars[[1]], dl_ref)   # tight-eq_prec reference (after timing/memory-relevant work)
    OUT <- list(t_prep = t_prep, vals = vals, times = times, Q_diag = Q_diag, ud = ud_val, val_ref = val_ref)
  '), in_case)
  
  # ctmcCore isolated runs (separate process per mode for true isolated peak RSS!)
  mk_ctmcCore_body <- function(drop_val, nth, do_grad = FALSE, check_qud = FALSE) {
    paste0(prep_snippet, sprintf('
      dl$drop <- %g; dl$nthreads <- %dL
      eval_fn <- if (%s) function(p) as.numeric(mmpp_n2ll_grad(p, dl)) else function(p) mmpp_ll(p, dl)
      invisible(eval_fn(IN$pars[[1]]))
      vals <- numeric(length(IN$pars))
      times <- numeric(length(IN$pars))
      for (k in seq_along(IN$pars)) {
        reps <- replicate(3, { t1 <- proc.time()[3]; v <<- eval_fn(IN$pars[[k]]); proc.time()[3] - t1 })
        vals[k] <- v
        times[k] <- median(reps)
      }
      Q_diag <- NULL; ud_val <- NULL
      if (%s) {
        f_ref <- list(par = IN$pars[[1]], data_list = dl)
        Q_diag <- as.numeric(Matrix::diag(get_Q(f_ref)))
        ud_val <- if (nx <= 100L) get_lim_ud(f_ref)$ud else NULL
      }
      OUT <- list(t_prep = t_prep, vals = vals, times = times, Q_diag = Q_diag, ud = ud_val)
    ', drop_val, nth, if (do_grad) "TRUE" else "FALSE", if (check_qud) "TRUE" else "FALSE"))
  }
  
  r_d0_1 <- run_isolated(lib_ctmcCore, mk_ctmcCore_body(0,    1L, FALSE, TRUE),  in_case)
  r_de_1 <- run_isolated(lib_ctmcCore, mk_ctmcCore_body(1e-8, 1L, FALSE, FALSE), in_case)
  r_de_4 <- run_isolated(lib_ctmcCore, mk_ctmcCore_body(1e-8, 4L, FALSE, FALSE), in_case)
  r_g_4  <- run_isolated(lib_ctmcCore, mk_ctmcCore_body(1e-8, 4L, TRUE,  FALSE), in_case)
  
  # Additional checks (ctmcCore; separate process so the timing/memory runs above are unaffected)
  r_acc <- run_isolated(lib_ctmcCore, paste0(prep_snippet, '
    p <- IN$pars[[1]]
    dl$drop <- 0; dl$nthreads <- 1L
    dl_ref <- dl; dl_ref$eq_prec <- IN$ref_eq_prec
    md <- function(A, B) {
      dx <- Matrix::drop0(methods::as(A, "CsparseMatrix") - methods::as(B, "CsparseMatrix"))@x
      if (length(dx)) max(abs(dx)) else 0
    }
    tm <- function(expr) { t1 <- proc.time()[3]; v <- expr; list(v = v, t = unname(proc.time()[3] - t1)) }

    # -2ll accuracy, by_id, gradient by_id
    ll_8 <- mmpp_ll(p, dl)
    ll_ref <- mmpp_ll(p, dl_ref)
    by_id_diff <- abs(sum(mmpp_ll(p, dl, by_id = TRUE)) - ll_8)
    g_tot <- mmpp_n2ll_grad(p, dl)
    g_id <- mmpp_n2ll_grad(p, dl, by_id = TRUE)
    grad_by_id_diff <- max(abs(rowSums(attr(g_id, "gradient")) - attr(g_tot, "gradient")))

    # analytic gradient vs central finite differences (on the tight-eq_prec likelihood)
    grad_fd_err <- NA_real_
    if (nx^2 <= IN$fd_max_cells) {
      g_an <- attr(mmpp_n2ll_grad(p, dl_ref), "gradient")
      g_fd <- numDeriv::grad(function(x) mmpp_ll(x, dl_ref), p, method.args = list(r = 4))
      grad_fd_err <- max(abs(g_an - g_fd)) / max(1, max(abs(g_fd)))
    }

    # predict_mmpp at sightings + daily aux times
    ts <- proc$timestamp
    aux <- seq(min(ts), max(ts), by = "1 day")
    fit0 <- list(par = p, data_list = dl)
    invisible(predict_mmpp(fit0, proc, aux_timestamp = aux, nthreads = 1L))   # warm-up
    pr1 <- tm(predict_mmpp(fit0, proc, aux_timestamp = aux, nthreads = 1L))
    pr4 <- tm(predict_mmpp(fit0, proc, aux_timestamp = aux, nthreads = 4L))
    prd <- predict_mmpp(fit0, proc, aux_timestamp = aux, nthreads = 1L, drop = 1e-8)
    prr <- predict_mmpp(list(par = p, data_list = dl_ref), proc, aux_timestamp = aux, nthreads = 1L)
    lsp <- pr1$v$local_state_prob
    pred_err <- md(lsp, prr$local_state_prob)
    pred_thr <- md(lsp, pr4$v$local_state_prob)
    pred_drop <- md(lsp, prd$local_state_prob)
    rowsum_err <- max(abs(Matrix::rowSums(lsp) - 1))
    # one joint call vs one call per individual (same rows, same order)
    pred_joint <- 0
    for (k in unique(proc$id)) {
      sub <- proc[proc$id == k, , drop = FALSE]
      for (a in setdiff(names(attributes(proc)), c("names", "row.names", "class"))) attr(sub, a) <- attr(proc, a)
      pk <- predict_mmpp(fit0, sub, aux_timestamp = aux, nthreads = 1L)$local_state_prob
      pred_joint <- max(pred_joint, md(pk, lsp[which(pr1$v$times$id == k), , drop = FALSE]))
    }

    # get_lim_ud, struc = "logistic": closed form vs LU
    ud_log_diff <- NA_real_
    if (nx <= 100L) {
      mp_log <- mmpp_control(
        lambda = mmpp_model(~ 1 + hab1 + period, link = "log"),
        q_r = mmpp_model(~ 1 + hab1, link = "log"),
        q_m = mmpp_model(~ hab2),
        struc = "logistic"
      )
      f_log <- fit_mmpp(proc, ddl, model_parameters = mp_log, fit = FALSE)
      fit_log <- list(par = p, data_list = f_log$data_list)
      ud_log_diff <- max(abs(get_lim_ud(fit_log, method = "closed")$ud - get_lim_ud(fit_log, method = "lu")$ud))
    }
    OUT <- list(ll_8 = ll_8, ll_ref = ll_ref, by_id_diff = by_id_diff, grad_by_id_diff = grad_by_id_diff,
                grad_fd_err = grad_fd_err, n_pred_rows = nrow(lsp), n_aux = length(aux),
                pred_t1 = pr1$t, pred_t4 = pr4$t, pred_err = pred_err, pred_thr = pred_thr,
                pred_drop = pred_drop, rowsum_err = rowsum_err, pred_joint = pred_joint,
                ud_log_diff = ud_log_diff)
  '), in_case)
  
  acc_rows[[length(acc_rows) + 1L]] <- data.frame(
    grid = cs$name, cells = cs$nx^2,
    ll_err_master = abs(r_m$vals[1] - r_acc$ll_ref) / abs(r_acc$ll_ref),
    ll_err_ctmcCore = abs(r_acc$ll_8 - r_acc$ll_ref) / abs(r_acc$ll_ref),
    ref_agree = abs(r_m$val_ref - r_acc$ll_ref) / abs(r_acc$ll_ref),
    ll_thread_diff = max(abs(r_de_1$vals - r_de_4$vals)),
    by_id_diff = max(r_acc$by_id_diff, r_acc$grad_by_id_diff),
    grad_fd_err = r_acc$grad_fd_err,
    pred_rows = r_acc$n_pred_rows, pred_aux = r_acc$n_aux,
    pred_1t_s = r_acc$pred_t1, pred_4t_s = r_acc$pred_t4,
    pred_err = r_acc$pred_err, pred_thread_diff = r_acc$pred_thr, pred_drop_diff = r_acc$pred_drop,
    pred_joint_diff = r_acc$pred_joint, rowsum_err = r_acc$rowsum_err,
    ud_logistic_diff = r_acc$ud_log_diff,
    stringsAsFactors = FALSE
  )
  
  rel_d0 <- max(abs(r_d0_1$vals - r_m$vals) / pmax(abs(r_m$vals), 1))
  rel_de <- max(abs(r_de_4$vals - r_m$vals) / pmax(abs(r_m$vals), 1))
  rel_g  <- max(abs(r_g_4$vals  - r_m$vals) / pmax(abs(r_m$vals), 1))
  q_diff <- max(abs(r_d0_1$Q_diag - r_m$Q_diag))
  ud_diff <- if (!is.null(r_m$ud)) max(abs(r_d0_1$ud - r_m$ud)) else NA_real_
  
  lik_rows[[length(lik_rows) + 1L]] <- data.frame(
    grid = cs$name, cells = cs$nx^2, sightings = n_obs,
    prep_master_s = r_m$t_prep, prep_ctmcCore_s = r_de_1$t_prep,
    prep_speedup = r_m$t_prep / r_de_1$t_prep,
    master_s = median(r_m$times),
    ctmcCore_d0_1t_s = median(r_d0_1$times),
    ctmcCore_drop_1t_s = median(r_de_1$times),
    ctmcCore_drop_4t_s = median(r_de_4$times),
    ctmcCore_grad_4t_s = median(r_g_4$times),
    speedup_1t = median(r_m$times) / median(r_de_1$times),
    speedup_4t = median(r_m$times) / median(r_de_4$times),
    speedup_grad_4t = median(r_m$times) / median(r_g_4$times),
    rel_diff_d0 = rel_d0, rel_diff_drop = rel_de, rel_diff_grad = rel_g,
    q_max_diff = q_diff, ud_max_diff = ud_diff,
    master_rss_mb = r_m$rss_peak_mb,
    ctmcCore_1t_rss_mb = r_de_1$rss_peak_mb,
    ctmcCore_4t_rss_mb = r_de_4$rss_peak_mb,
    master_fp_mb = r_m$footprint_peak_mb,
    ctmcCore_1t_fp_mb = r_de_1$footprint_peak_mb,
    master_heap_mb = r_m$r_heap_peak_mb,
    ctmcCore_1t_heap_mb = r_de_1$r_heap_peak_mb,
    stringsAsFactors = FALSE
  )
  
  cat(sprintf("  Accuracy: max rel diff -2ll = %.2e (d0) / %.2e (drop) / %.2e (grad) | Q diff = %.1e | UD diff = %.1e\n",
              rel_d0, rel_de, rel_g, q_diff, ifelse(is.na(ud_diff), 0, ud_diff)))
  a <- acc_rows[[length(acc_rows)]]
  cat(sprintf("  Extra   : -2ll err vs eq_prec %g: master %.2e / ctmcCore %.2e (refs agree %.1e) | predict err %.2e | pred thr/drop/joint %.1e/%.1e/%.1e | grad FD %s | logistic UD %s\n",
              REF_EQ_PREC, a$ll_err_master, a$ll_err_ctmcCore, a$ref_agree, a$pred_err,
              a$pred_thread_diff, a$pred_drop_diff, a$pred_joint_diff,
              if (is.na(a$grad_fd_err)) "skipped" else sprintf("%.1e", a$grad_fd_err),
              if (is.na(a$ud_logistic_diff)) "skipped" else sprintf("%.1e", a$ud_logistic_diff)))
  cat(sprintf("  Speed   : master=%.4fs | ctmcCore(1t)=%.4fs (%.1fx) | ctmcCore(4t)=%.4fs (%.1fx) | grad(4t)=%.4fs (%.1fx)\n",
              median(r_m$times), median(r_de_1$times), median(r_m$times)/median(r_de_1$times),
              median(r_de_4$times), median(r_m$times)/median(r_de_4$times),
              median(r_g_4$times), median(r_m$times)/median(r_g_4$times)))
  cat(sprintf("  Memory  : RSS master=%.1f MB -> ctmcCore(1t)=%.1f MB (%.0f%%) | Footprint master=%.1f -> ctmcCore(1t)=%.1f MB | R heap %.1f -> %.1f MB\n",
              r_m$rss_peak_mb, r_de_1$rss_peak_mb, 100 * (r_de_1$rss_peak_mb - r_m$rss_peak_mb) / r_m$rss_peak_mb,
              r_m$footprint_peak_mb, r_de_1$footprint_peak_mb,
              r_m$r_heap_peak_mb, r_de_1$r_heap_peak_mb))
  
  if (cs$do_fit) {
    fit_m <- run_isolated(lib_master, paste0(prep_snippet, '
      t0 <- proc.time()[3]
      fit <- suppressMessages(fit_mmpp(proc, ddl, model_parameters = mp, hessian = TRUE))
      t_fit <- proc.time()[3] - t0
      OUT <- list(t_fit = t_fit, par = fit$par, log_lik = fit$log_lik,
                  se = sqrt(diag(fit$vcov)), conv = fit$opt$convergence)
    '), in_case)
    
    fit_d_body <- function(nth) paste0(prep_snippet, sprintf('
      t0 <- proc.time()[3]
      fit <- suppressMessages(fit_mmpp(proc, ddl, model_parameters = mp, hessian = TRUE,
                                       gradient = TRUE, nthreads = %dL))
      t_fit <- proc.time()[3] - t0
      OUT <- list(t_fit = t_fit, par = fit$par, log_lik = fit$log_lik,
                  se = sqrt(diag(fit$vcov)), conv = fit$opt$convergence)
    ', nth))
    
    fit_d1 <- run_isolated(lib_ctmcCore, fit_d_body(1L), in_case)
    fit_d4 <- run_isolated(lib_ctmcCore, fit_d_body(4L), in_case)
    
    fit_rows[[length(fit_rows) + 1L]] <- data.frame(
      grid = cs$name, cells = cs$nx^2,
      master_s = fit_m$t_fit, ctmcCore_1t_s = fit_d1$t_fit, ctmcCore_4t_s = fit_d4$t_fit,
      speedup_1t = fit_m$t_fit / fit_d1$t_fit,
      speedup_4t = fit_m$t_fit / fit_d4$t_fit,
      ll_diff = abs(fit_d4$log_lik - fit_m$log_lik),
      max_par_diff = max(abs(fit_d4$par - fit_m$par)),
      max_se_diff = max(abs(fit_d4$se - fit_m$se)),
      master_rss_mb = fit_m$rss_peak_mb,
      ctmcCore_1t_rss_mb = fit_d1$rss_peak_mb,
      ctmcCore_4t_rss_mb = fit_d4$rss_peak_mb,
      master_fp_mb = fit_m$footprint_peak_mb,
      ctmcCore_1t_fp_mb = fit_d1$footprint_peak_mb,
      ctmcCore_4t_fp_mb = fit_d4$footprint_peak_mb,
      master_heap_mb = fit_m$r_heap_peak_mb,
      ctmcCore_4t_heap_mb = fit_d4$r_heap_peak_mb,
      stringsAsFactors = FALSE
    )
    
    cat(sprintf("  Full fit: master=%.2fs (RSS=%.1f, FP=%.1f MB) | ctmcCore(1t)=%.2fs (%.1fx, RSS=%.1f, FP=%.1f MB) | ctmcCore(4t)=%.2fs (%.1fx, RSS=%.1f, FP=%.1f MB)\n",
                fit_m$t_fit, fit_m$rss_peak_mb, fit_m$footprint_peak_mb,
                fit_d1$t_fit, fit_m$t_fit/fit_d1$t_fit, fit_d1$rss_peak_mb, fit_d1$footprint_peak_mb,
                fit_d4$t_fit, fit_m$t_fit/fit_d4$t_fit, fit_d4$rss_peak_mb, fit_d4$footprint_peak_mb))
    cat(sprintf("    MLE agreement: |ll diff| = %.2e | max |par diff| = %.2e | max |SE diff| = %.2e\n",
                abs(fit_d4$log_lik - fit_m$log_lik),
                max(abs(fit_d4$par - fit_m$par)),
                max(abs(fit_d4$se - fit_m$se))))
  }
  flush.console()
}

try(run_cmd("git", c("worktree", "remove", "--force", src_master), wd = repo_root), silent = TRUE)

lik_df <- do.call(rbind, lik_rows)
fit_df <- do.call(rbind, fit_rows)

cat("\n=== LIKELIHOOD & MEMORY TABLE ===\n")
print(lik_df, digits = 4, row.names = FALSE)
cat("\n=== FULL FIT TABLE ===\n")
print(fit_df, digits = 4, row.names = FALSE)

acc_df <- do.call(rbind, acc_rows)
cat("\n=== ADDITIONAL CHECKS TABLE ===\n")
print(acc_df, digits = 3, row.names = FALSE)

mx <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
chk <- function(label, value, tol) {
  data.frame(check = label, max_value = value, tol = tol,
             result = if (is.na(value)) "SKIP" else if (value <= tol) "PASS" else "FAIL",
             stringsAsFactors = FALSE)
}
checks_df <- rbind(
  chk("-2ll master vs ctmcCore, drop = 0 (rel)",           mx(lik_df$rel_diff_d0),        TOL$ll_rel),
  chk("-2ll master vs ctmcCore, drop = 1e-8, 4t (rel)",    mx(lik_df$rel_diff_drop),      TOL$ll_rel),
  chk("-2ll master vs ctmcCore, grad engine, 4t (rel)",    mx(lik_df$rel_diff_grad),      TOL$ll_rel),
  chk("get_Q diagonal master vs ctmcCore (abs)",           mx(lik_df$q_max_diff),         TOL$q),
  chk("get_lim_ud master vs ctmcCore (abs)",               mx(lik_df$ud_max_diff),        TOL$ud),
  chk(sprintf("-2ll ctmcCore error vs eq_prec %g (rel)", REF_EQ_PREC), mx(acc_df$ll_err_ctmcCore), TOL$ll_acc),
  chk(sprintf("-2ll master error vs eq_prec %g (rel)", REF_EQ_PREC),   mx(acc_df$ll_err_master),   TOL$ll_acc),
  chk("tight references master vs ctmcCore agree (rel)",  mx(acc_df$ref_agree),          TOL$ref),
  chk("-2ll 1 vs 4 threads (abs)",                         mx(acc_df$ll_thread_diff),     TOL$inv),
  chk("-2ll / gradient: sum of by_id = total (abs)",       mx(acc_df$by_id_diff),         TOL$inv),
  chk("analytic vs finite-difference gradient (rel)",      mx(acc_df$grad_fd_err),        TOL$grad_fd),
  chk(sprintf("predict_mmpp error vs eq_prec %g (abs)", REF_EQ_PREC), mx(acc_df$pred_err), TOL$pred_acc),
  chk("predict_mmpp rows sum to 1 (abs)",                  mx(acc_df$rowsum_err),         TOL$rowsum),
  chk("predict_mmpp 1 vs 4 threads (abs)",                 mx(acc_df$pred_thread_diff),   TOL$pred_inv),
  chk("predict_mmpp joint vs per-individual (abs)",        mx(acc_df$pred_joint_diff),    TOL$pred_inv),
  chk("predict_mmpp drop 1e-8 vs 0 (abs)",                 mx(acc_df$pred_drop_diff),     TOL$pred_drop),
  chk("get_lim_ud logistic closed vs LU (abs)",            mx(acc_df$ud_logistic_diff),   TOL$ud)
)
cat("\n=== CHECKS ===\n")
for (i in seq_len(nrow(checks_df))) {
  cat(sprintf("CHECK  %-52s %s  (max %s, tol %g)\n", checks_df$check[i], checks_df$result[i],
              if (is.na(checks_df$max_value[i])) "NA" else formatC(checks_df$max_value[i], digits = 3, format = "g"),
              checks_df$tol[i]))
}

saveRDS(
  list(lik = lik_df, fit = fit_df, acc = acc_df, checks = checks_df, tol = TOL, ref_eq_prec = REF_EQ_PREC,
       master_sha = master_sha, ctmcCore_sha = ctmcCore_sha,
       ctmcCore_version = as.character(utils::packageVersion("ctmcCore"))),
  file.path(work_dir, "mmpp_bench_results.rds")
)

# Generate markdown report in out_dir (default: testing_info/mmpp_bench_report.md)
fmt_num <- function(x, digits = 3) ifelse(is.na(x), "—", formatC(x, digits = digits, format = "f"))
fmt_sci <- function(x) ifelse(is.na(x), "—", formatC(x, digits = 2, format = "e"))
elapsed_min <- as.numeric(difftime(Sys.time(), t_bench_start, units = "mins"))

report_lines <- c(
  sprintf("# `moveMMPP`: `master` (`%s`) vs `ctmcCore` (`%s`) — Benchmark Report", master_sha, ctmcCore_sha),
  "",
  sprintf(
    "Generated %s by `testing_info/bench_mmpp_master_vs_ctmcCore.R` (runtime %.1f min; %s, %s, R %s).",
    format(Sys.time(), "%Y-%m-%d %H:%M"),
    elapsed_min,
    Sys.info()[["sysname"]],
    Sys.info()[["machine"]],
    paste(R.version$major, R.version$minor, sep = ".")
  ),
  "",
  "## Setup",
  "",
  sprintf("- **master:** `%s`", master_sha),
  sprintf("- **ctmcCore:** `%s` (linked against ctmcCore %s)", ctmcCore_sha, utils::packageVersion("ctmcCore")),
  "- **Model:** 4-period time-varying `lambda ~ 1 + hab1 + period`, static `q_r ~ 1 + hab1`, `q_m ~ hab2`, `log` links, `struc = \"mult\"`, `norm = TRUE`.",
  "- **Timing & memory:** Median of 3 replicates after warm-up across 3 parameter vectors; each mode executed in an isolated fresh R subprocess (`gc()` peak R heap and `/usr/bin/time -l` peak OS RSS).",
  "",
  "## 1. Numerical Agreement (`master` vs `ctmcCore`)",
  "",
  "| Grid (cells) | Sightings | Max rel diff `-2ll` (`drop = 0`) | Max rel diff `-2ll` (`drop = 1e-8`) | Max rel diff `-2ll` (`grad`, 4t) | Max `|Q_ii diff|` | Max `|UD diff|` |",
  "|---|---:|---:|---:|---:|---:|---:|",
  vapply(seq_len(nrow(lik_df)), \(i) {
    r <- lik_df[i, ]
    sprintf("| %s | %d | %s | %s | %s | %s | %s |",
            r$grid, r$sightings,
            fmt_sci(r$rel_diff_d0), fmt_sci(r$rel_diff_drop), fmt_sci(r$rel_diff_grad),
            fmt_sci(r$q_max_diff), fmt_sci(r$ud_max_diff))
  }, character(1L)),
  "",
  "## 2. Speed-Up (Data Prep, Likelihood, & 6-Parameter Gradient)",
  "",
  "| Grid (cells) | Data prep (`master` -> `ctmcCore`) | `master` `-2ll` | `ctmcCore` `drop = 0` (1t) | `ctmcCore` `drop = 1e-8` (1t) | `ctmcCore` `drop = 1e-8` (4t) | `ctmcCore` `grad` (4t) |",
  "|---|---:|---:|---:|---:|---:|---:|",
  vapply(seq_len(nrow(lik_df)), \(i) {
    r <- lik_df[i, ]
    sprintf("| %s | %.3f -> %.3f s (%.1fx) | %.3f s | %.3f s (%.1fx) | %.3f s (%.1fx) | %.3f s (**%.1fx**) | %.3f s (%.1fx) |",
            r$grid, r$prep_master_s, r$prep_ctmcCore_s, r$prep_speedup,
            r$master_s,
            r$ctmcCore_d0_1t_s, r$master_s / r$ctmcCore_d0_1t_s,
            r$ctmcCore_drop_1t_s, r$speedup_1t,
            r$ctmcCore_drop_4t_s, r$speedup_4t,
            r$ctmcCore_grad_4t_s, r$speedup_grad_4t)
  }, character(1L)),
  "",
  "## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)",
  "",
  "| Grid (cells) | Peak OS RSS (`master` -> `ctmcCore` 1t) | RSS Change | Peak OS RSS (`ctmcCore` 4t) | Peak R Heap (`master` -> `ctmcCore` 1t) |",
  "|---|---:|---:|---:|---:|",
  vapply(seq_len(nrow(lik_df)), \(i) {
    r <- lik_df[i, ]
    pct <- 100 * (r$ctmcCore_1t_rss_mb - r$master_rss_mb) / r$master_rss_mb
    sprintf("| %s | %.1f -> %.1f MB | %.0f%% | %.1f MB | %.1f -> %.1f MB |",
            r$grid, r$master_rss_mb, r$ctmcCore_1t_rss_mb, pct,
            r$ctmcCore_4t_rss_mb, r$master_heap_mb, r$ctmcCore_1t_heap_mb)
  }, character(1L)),
  "",
  "## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)",
  "",
  "| Grid (cells) | `master` | `ctmcCore` (1t) | `ctmcCore` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `ctmcCore` 1t / 4t) |",
  "|---|---:|---:|---:|---:|---:|---:|---:|",
  vapply(seq_len(nrow(fit_df)), \(i) {
    r <- fit_df[i, ]
    sprintf("| %s | %.2f s | %.2f s (%.1fx) | **%.2f s (%.1fx)** | %s | %s | %s | %.1f -> %.1f / %.1f MB |",
            r$grid, r$master_s, r$ctmcCore_1t_s, r$speedup_1t, r$ctmcCore_4t_s, r$speedup_4t,
            fmt_sci(r$ll_diff), fmt_sci(r$max_par_diff), fmt_sci(r$max_se_diff),
            r$master_rss_mb, r$ctmcCore_1t_rss_mb, r$ctmcCore_4t_rss_mb)
  }, character(1L)),
  "",
  "## 5. Accuracy Against a Tight Reference (first parameter vector, `drop = 0`)",
  "",
  sprintf("Reference: the same model evaluated at `eq_prec = %g`. Master-vs-ctmcCore agreement (section 1) cannot detect truncation regressions on its own, because master has its own truncation error.", REF_EQ_PREC),
  "",
  "| Grid (cells) | `-2ll` rel err `master` | `-2ll` rel err `ctmcCore` | References agree (rel) | `predict_mmpp` max abs err | Rows (aux) |",
  "|---|---:|---:|---:|---:|---:|",
  vapply(seq_len(nrow(acc_df)), \(i) {
    r <- acc_df[i, ]
    sprintf("| %s | %s | %s | %s | %s | %d (%d) |", r$grid, fmt_sci(r$ll_err_master), fmt_sci(r$ll_err_ctmcCore),
            fmt_sci(r$ref_agree), fmt_sci(r$pred_err), r$pred_rows, r$pred_aux)
  }, character(1L)),
  "",
  "## 6. Invariance, Gradient, and `predict_mmpp` Checks (ctmcCore)",
  "",
  "| Grid (cells) | `-2ll` 1t vs 4t | `by_id` sum | Gradient vs FD | Predict 1t vs 4t | Predict joint vs per-individual | Predict `drop` 1e-8 vs 0 | Row sums | Logistic UD closed vs LU | `predict_mmpp` 1t / 4t |",
  "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
  vapply(seq_len(nrow(acc_df)), \(i) {
    r <- acc_df[i, ]
    sprintf("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %.3f / %.3f s |", r$grid,
            fmt_sci(r$ll_thread_diff), fmt_sci(r$by_id_diff), fmt_sci(r$grad_fd_err),
            fmt_sci(r$pred_thread_diff), fmt_sci(r$pred_joint_diff), fmt_sci(r$pred_drop_diff),
            fmt_sci(r$rowsum_err), fmt_sci(r$ud_logistic_diff), r$pred_1t_s, r$pred_4t_s)
  }, character(1L)),
  "",
  "## 7. Checks Summary",
  "",
  "| Check | Max | Tolerance | Result |",
  "|---|---:|---:|---|",
  vapply(seq_len(nrow(checks_df)), \(i) {
    r <- checks_df[i, ]
    sprintf("| %s | %s | %g | **%s** |", r$check, fmt_sci(r$max_value), r$tol, r$result)
  }, character(1L))
)

report_path <- file.path(out_dir, "mmpp_bench_report.md")
writeLines(report_lines, report_path)
cat(sprintf("\nWrote benchmark report to %s\n", report_path))
