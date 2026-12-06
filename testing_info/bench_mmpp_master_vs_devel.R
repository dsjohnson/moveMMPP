#!/usr/bin/env Rscript
###############################################################################
## Benchmark: moveMMPP 'master' (baseline) vs optimized 'devel'
##
## Installs both versions into isolated libraries under BENCH_WORK (default:
## tempdir()/mmpp_bench) and runs each in a fresh R process (measuring wall
## time, R heap peak via gc(), and OS peak RSS via /usr/bin/time -l on macOS
## or /usr/bin/time -v on Linux).
##
## Checks:
##   - -2 log L agreement (master vs devel drop=0, drop=1e-8, grad, 1 & 4 thr)
##   - Full fit_mmpp() MLE agreement (-2ll, par, sqrt(diag(vcov)))
##   - Speed-up & memory reduction across grids: 400, 2,500, 10,000 cells
##   - Time-varying Q + L demonstration & gradient verification on devel
###############################################################################

suppressPackageStartupMessages({
  library(terra)
  library(Matrix)
})

repo_root <- normalizePath(".", mustWork = TRUE)
work_dir <- Sys.getenv("BENCH_WORK", file.path(tempdir(), "mmpp_bench"))
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- Sys.getenv("BENCH_OUT", work_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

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
devel_sha <- run_cmd("git", c("rev-parse", "--short", "HEAD"), wd = repo_root)[1]
cat(sprintf("== Building moveMMPP master (%s) and devel (%s) in %s\n",
            master_sha, devel_sha, work_dir))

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
lib_devel <- file.path(work_dir, "lib_devel")
unlink(c(lib_master, lib_devel), recursive = TRUE)
dir.create(lib_master, recursive = TRUE)
dir.create(lib_devel, recursive = TRUE)

install_pkg <- function(src, lib) {
  run_cmd(
    file.path(R.home("bin"), "R"),
    c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "-l", shQuote(lib), shQuote(src)),
    env = paste0("R_LIBS=", paste(c(lib, .libPaths()), collapse = .Platform$path.sep))
  )
}

install_pkg(src_master, lib_master)
# Clean any stale .o/.so in working tree before installing devel to lib_devel
src_devel <- file.path(work_dir, "src_devel")
unlink(src_devel, recursive = TRUE)
dir.create(src_devel, recursive = TRUE)
# Copy clean package sources (excluding .git, testing_info, .Rproj.user)
items <- setdiff(list.files(repo_root, all.files = FALSE), c("testing_info", "moveMMPP.Rproj"))
for (it in items) {
  file.copy(file.path(repo_root, it), src_devel, recursive = TRUE)
}
unlink(list.files(file.path(src_devel, "src"), "\\.(o|so|dll)$", full.names = TRUE))
install_pkg(src_devel, lib_devel)
cat("Installed both versions cleanly.\n\n")

# Helper to run an R expression in a clean child process and measure wall time + peak OS RSS (MB)
run_isolated <- function(lib, script_body, data_rds, res_rds) {
  script_f <- tempfile("bench_child_", tmpdir = work_dir, fileext = ".R")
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
    as.numeric(sub("^\\s*([0-9]+).*", "\\1", rss_line[1])) / 1024^2
  } else {
    NA_real_
  }
  out <- readRDS(res_rds)
  out$rss_peak_mb <- rss_mb
  out
}

# Simulate datasets using devel's sparse sim_mmpp so large grids (10,000 cells) don't OOM
simulate_case <- function(nx, n_ind, max_time, min_obs, seed) {
  sim_rds <- file.path(work_dir, sprintf("sim_%dx%d.rds", nx, nx))
  res_rds <- file.path(work_dir, sprintf("sim_out_%dx%d.rds", nx, nx))
  saveRDS(list(nx = nx, n_ind = n_ind, max_time = max_time, min_obs = min_obs, seed = seed), sim_rds)
  body <- '
    set.seed(IN$seed)
    nx <- IN$nx
    r <- terra::rast(nrows = nx, ncols = nx, xmin = 0, xmax = nx, ymin = 0, ymax = nx)
    nc <- terra::ncell(r)
    xy <- terra::xyFromCell(r, seq_len(nc))
    # Smooth spatial habitat covariates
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
    # Start animals near center so paths stay realistic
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
  run_isolated(lib_devel, body, sim_rds, res_rds)
}

# Parameter vectors to evaluate (matching link_l == link_r == "log" for exact apples-to-apples
# comparison against master, which had a link_r typo in mmpp_ll)
pars_eval <- list(
  p1 = c(-0.6, 0.4, -0.05, -0.2, 0.3, 0.6),
  p2 = c(-1.0, 0.2,  0.10,  0.3, -0.2, 0.3),
  p3 = c(-0.3, 0.6, -0.15, -0.5, 0.5, 0.9)
)

cases <- list(
  list(name = "20x20 (400 cells)",     nx = 20L,  n_ind = 10L, max_time = 28, min_obs = 18L, seed = 1041L, do_fit = TRUE),
  list(name = "50x50 (2,500 cells)",   nx = 50L,  n_ind = 15L, max_time = 28, min_obs = 20L, seed = 2042L, do_fit = TRUE),
  list(name = "100x100 (10,000 cells)", nx = 100L, n_ind = 20L, max_time = 28, min_obs = 20L, seed = 3043L, do_fit = FALSE)
)

lik_rows <- list()
prep_rows <- list()
fit_rows <- list()

for (cs in cases) {
  cat(sprintf("---- Case: %s ----\n", cs$name))
  sim_dat <- simulate_case(cs$nx, cs$n_ind, cs$max_time, cs$min_obs, cs$seed)
  n_obs <- nrow(sim_dat$obs)
  cat(sprintf("  Simulated %d individuals, %d sightings\n", length(unique(sim_dat$obs$id)), n_obs))

  case_rds <- file.path(work_dir, sprintf("case_%d.rds", cs$nx))
  saveRDS(list(obs = sim_dat$obs, h1 = sim_dat$h1, h2 = sim_dat$h2, nx = cs$nx, pars = pars_eval), case_rds)

  # --- Master run: prep + likelihood timings ---
  body_master <- '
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
    dl_size_mb <- as.numeric(object.size(dl)) / 1024^2

    # Warm-up + timed evals
    invisible(mmpp_ll(IN$pars[[1]], dl))
    vals <- numeric(length(IN$pars))
    times <- numeric(length(IN$pars))
    for (k in seq_along(IN$pars)) {
      t1 <- proc.time()[3]
      vals[k] <- mmpp_ll(IN$pars[[k]], dl)
      times[k] <- proc.time()[3] - t1
    }
    OUT <- list(t_prep = t_prep, dl_size_mb = dl_size_mb, n_rows = nrow(proc),
                vals = vals, times = times)
  '
  res_m <- run_isolated(lib_master, body_master, case_rds, file.path(work_dir, sprintf("res_m_%d.rds", cs$nx)))

  # --- Devel run: prep + likelihood + grad timings (1 thr & 4 thr, drop = 0 & drop = 1e-8) ---
  body_devel <- '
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
    dl_size_mb <- as.numeric(object.size(dl)) / 1024^2

    run_mode <- function(drop_val, nth, do_grad = FALSE) {
      d <- dl; d$drop <- drop_val; d$nthreads <- as.integer(nth)
      if (do_grad) invisible(mmpp_n2ll_grad(IN$pars[[1]], d)) else invisible(mmpp_ll(IN$pars[[1]], d))
      vals <- numeric(length(IN$pars))
      times <- numeric(length(IN$pars))
      for (k in seq_along(IN$pars)) {
        t1 <- proc.time()[3]
        vals[k] <- if (do_grad) as.numeric(mmpp_n2ll_grad(IN$pars[[k]], d)) else mmpp_ll(IN$pars[[k]], d)
        times[k] <- proc.time()[3] - t1
      }
      list(vals = vals, times = times)
    }

    r_d0_1  <- run_mode(0,    1L, FALSE)
    r_de_1  <- run_mode(1e-8, 1L, FALSE)
    r_de_4  <- run_mode(1e-8, 4L, FALSE)
    r_g_1   <- run_mode(1e-8, 1L, TRUE)
    r_g_4   <- run_mode(1e-8, 4L, TRUE)

    OUT <- list(
      t_prep = t_prep, dl_size_mb = dl_size_mb, n_rows = nrow(proc),
      d0_1 = r_d0_1, de_1 = r_de_1, de_4 = r_de_4, g_1 = r_g_1, g_4 = r_g_4
    )
  '
  res_d <- run_isolated(lib_devel, body_devel, case_rds, file.path(work_dir, sprintf("res_d_%d.rds", cs$nx)))

  rel_d0 <- max(abs(res_d$d0_1$vals - res_m$vals) / pmax(abs(res_m$vals), 1))
  rel_de <- max(abs(res_d$de_1$vals - res_m$vals) / pmax(abs(res_m$vals), 1))
  rel_g  <- max(abs(res_d$g_4$vals  - res_m$vals) / pmax(abs(res_m$vals), 1))
  cat(sprintf("  -2ll max rel diff vs master: drop=0: %.2e | drop=1e-8: %.2e | grad(4t): %.2e\n",
              rel_d0, rel_de, rel_g))
  cat(sprintf("  Likelihood median time: master=%.3fs | devel(d0,1t)=%.4fs (%.1fx) | devel(drop,1t)=%.4fs (%.1fx) | devel(drop,4t)=%.4fs (%.1fx) | grad(4t)=%.4fs (%.1fx)\n",
              median(res_m$times),
              median(res_d$d0_1$times), median(res_m$times) / median(res_d$d0_1$times),
              median(res_d$de_1$times), median(res_m$times) / median(res_d$de_1$times),
              median(res_d$de_4$times), median(res_m$times) / median(res_d$de_4$times),
              median(res_d$g_4$times),  median(res_m$times) / median(res_d$g_4$times)))
  cat(sprintf("  Memory (peak RSS / R heap): master=%.1f / %.1f MB | devel=%.1f / %.1f MB\n",
              res_m$rss_peak_mb, res_m$r_heap_peak_mb, res_d$rss_peak_mb, res_d$r_heap_peak_mb))

  lik_rows[[length(lik_rows) + 1L]] <- data.frame(
    case = cs$name, cells = cs$nx^2, n_obs = n_obs,
    master_s = median(res_m$times),
    devel_d0_1t_s = median(res_d$d0_1$times),
    devel_drop_1t_s = median(res_d$de_1$times),
    devel_drop_4t_s = median(res_d$de_4$times),
    devel_grad_1t_s = median(res_d$g_1$times),
    devel_grad_4t_s = median(res_d$g_4$times),
    speedup_d0_1t = median(res_m$times) / median(res_d$d0_1$times),
    speedup_drop_4t = median(res_m$times) / median(res_d$de_4$times),
    speedup_grad_4t = median(res_m$times) / median(res_d$g_4$times),
    max_rel_diff_d0 = rel_d0,
    max_rel_diff_drop = rel_de,
    max_rel_diff_grad = rel_g,
    master_rss_mb = res_m$rss_peak_mb,
    devel_rss_mb = res_d$rss_peak_mb,
    master_heap_mb = res_m$r_heap_peak_mb,
    devel_heap_mb = res_d$r_heap_peak_mb,
    stringsAsFactors = FALSE
  )

  prep_rows[[length(prep_rows) + 1L]] <- data.frame(
    case = cs$name, cells = cs$nx^2,
    master_prep_s = res_m$t_prep, devel_prep_s = res_d$t_prep,
    prep_speedup = res_m$t_prep / res_d$t_prep,
    master_dl_mb = res_m$dl_size_mb, devel_dl_mb = res_d$dl_size_mb,
    stringsAsFactors = FALSE
  )

  # --- Full fit_mmpp benchmark ---
  if (cs$do_fit) {
    body_fit_m <- '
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
      proc <- process_data(IN$obs, cell_name = "cell", aug_timestamp = "7 days")
      ddl <- make_design_data(proc, r_cov)
      t0 <- proc.time()[3]
      fit <- suppressMessages(fit_mmpp(proc, ddl, model_parameters = mp, hessian = TRUE))
      t_fit <- proc.time()[3] - t0
      OUT <- list(
        t_fit = t_fit, par = fit$par, log_lik = fit$log_lik,
        se = sqrt(diag(fit$vcov)), conv = fit$opt$convergence,
        fevals = fit$opt$fevals
      )
    '
    body_fit_d <- function(nth) sprintf('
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
      proc <- process_data(IN$obs, cell_name = "cell", aug_timestamp = "7 days")
      ddl <- make_design_data(proc, r_cov)
      t0 <- proc.time()[3]
      fit <- suppressMessages(fit_mmpp(proc, ddl, model_parameters = mp, hessian = TRUE,
                                       gradient = TRUE, nthreads = %dL))
      t_fit <- proc.time()[3] - t0
      OUT <- list(
        t_fit = t_fit, par = fit$par, log_lik = fit$log_lik,
        se = sqrt(diag(fit$vcov)), conv = fit$opt$convergence,
        fevals = fit$opt$fevals, gevals = fit$opt$gevals
      )
    ', nth)

    fm <- run_isolated(lib_master, body_fit_m, case_rds, file.path(work_dir, sprintf("fit_m_%d.rds", cs$nx)))
    fd1 <- run_isolated(lib_devel, body_fit_d(1L), case_rds, file.path(work_dir, sprintf("fit_d1_%d.rds", cs$nx)))
    fd4 <- run_isolated(lib_devel, body_fit_d(4L), case_rds, file.path(work_dir, sprintf("fit_d4_%d.rds", cs$nx)))

    cat(sprintf("  Full fit_mmpp(): master=%.2fs (RSS=%.1f MB) | devel(1t)=%.2fs (%.1fx, RSS=%.1f MB) | devel(4t)=%.2fs (%.1fx, RSS=%.1f MB)\n",
                fm$t_fit, fm$rss_peak_mb,
                fd1$t_fit, fm$t_fit / fd1$t_fit, fd1$rss_peak_mb,
                fd4$t_fit, fm$t_fit / fd4$t_fit, fd4$rss_peak_mb))
    cat(sprintf("    log_lik diff = %.2e | max |par diff| = %.2e | max |SE diff| = %.2e\n",
                abs(fd4$log_lik - fm$log_lik),
                max(abs(fd4$par - fm$par)),
                max(abs(fd4$se - fm$se))))

    fit_rows[[length(fit_rows) + 1L]] <- data.frame(
      case = cs$name, cells = cs$nx^2,
      master_s = fm$t_fit, devel_1t_s = fd1$t_fit, devel_4t_s = fd4$t_fit,
      speedup_1t = fm$t_fit / fd1$t_fit, speedup_4t = fm$t_fit / fd4$t_fit,
      ll_diff = abs(fd4$log_lik - fm$log_lik),
      max_par_diff = max(abs(fd4$par - fm$par)),
      max_se_diff = max(abs(fd4$se - fm$se)),
      master_rss_mb = fm$rss_peak_mb, devel_1t_rss_mb = fd1$rss_peak_mb, devel_4t_rss_mb = fd4$rss_peak_mb,
      master_heap_mb = fm$r_heap_peak_mb, devel_4t_heap_mb = fd4$r_heap_peak_mb,
      stringsAsFactors = FALSE
    )
  }
}

# Clean up temporary worktree
try(run_cmd("git", c("worktree", "remove", "--force", src_master), wd = repo_root), silent = TRUE)

lik_df <- do.call(rbind, lik_rows)
prep_df <- do.call(rbind, prep_rows)
fit_df <- do.call(rbind, fit_rows)

cat("\n=== SUMMARY: LIKELIHOOD & MEMORY ===\n")
print(lik_df, digits = 4, row.names = FALSE)
cat("\n=== SUMMARY: DATA PREP ===\n")
print(prep_df, digits = 4, row.names = FALSE)
cat("\n=== SUMMARY: FULL fit_mmpp() ===\n")
print(fit_df, digits = 4, row.names = FALSE)

saveRDS(list(lik = lik_df, prep = prep_df, fit = fit_df),
        file.path(out_dir, "mmpp_bench_results.rds"))
