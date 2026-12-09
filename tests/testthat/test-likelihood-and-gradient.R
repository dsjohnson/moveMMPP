make_test_grid <- function(nx = 6, ny = 6, seed = 4127) {
  set.seed(seed)
  r <- terra::rast(nrows = ny, ncols = nx, xmin = 0, xmax = nx, ymin = 0, ymax = ny)
  nc <- terra::ncell(r)
  r1 <- terra::setValues(r, rnorm(nc))
  r2 <- terra::setValues(r, rnorm(nc))
  out <- c(r1, r2)
  names(out) <- c("hab1", "hab2")
  out
}

brute_n2ll <- function(par, data_list) {
  dl <- data_list
  ns <- dl$ns
  np <- dl$np
  np_l <- if (!is.null(dl$np_l)) dl$np_l else np
  np_q <- if (!is.null(dl$np_q)) dl$np_q else 1L

  lp <- moveMMPP:::extract_linpreds(par, dl)
  L_mat <- moveMMPP:::load_L(
    period_l = dl$period_l,
    cell_l = dl$cell_l,
    fix_l = dl$fix_l,
    Xb_l = lp$Xb_l,
    ns = ns,
    np = np_l,
    link_l = moveMMPP:::link_code(dl$link_l),
    a_l = dl$a_l,
    l_l = if (!is.null(dl$l_l)) dl$l_l else 0,
    u_l = if (!is.null(dl$u_l)) dl$u_l else 0
  )
  Q_list <- lapply(seq_len(np_q), \(p) as.matrix(get_Q(list(par = par, data_list = dl), period = p)))

  N <- dl$N
  ll <- 0
  phi <- numeric(ns)
  phi[dl$cell[1] + 1L] <- 1
  for (i in 2:N) {
    if (dl$id[i] != dl$id[i - 1]) {
      phi <- numeric(ns)
      phi[dl$cell[i] + 1L] <- 1
    } else {
      p <- dl$period[i] + 1L
      Qp <- Q_list[[if (np_q == 1L) 1L else p]]
      Lp <- L_mat[, if (np_l == 1L) 1L else p]
      G <- (Qp - diag(Lp)) * dl$dt[i]
      v <- as.numeric(phi %*% as.matrix(Matrix::expm(G)))
      if (!is.na(dl$cell[i])) {
        c_idx <- dl$cell[i] + 1L
        u <- v[c_idx] * Lp[c_idx]
        ll <- ll + log(u)
        phi <- numeric(ns)
        phi[c_idx] <- 1
      } else {
        u <- sum(v)
        ll <- ll + log(u)
        phi <- v / u
      }
    }
  }
  -2 * ll
}

make_sim_dataset <- function(r, n_ind = 3, max_time = 25, aug = "10 days", seed = 7319) {
  set.seed(seed)
  ddl0 <- make_design_data(cell_data = r)
  mp0 <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log"),
    struc = "mult",
    norm = TRUE
  )
  sdm <- make_sim_dm(ddl0, mp0)
  spar <- make_sim_par(sdm, list(beta_l = c(-0.8, 0.4), beta_q_r = c(-0.3, 0.2), beta_q_m = c(0.6)))
  sim <- sim_mmpp(
    n = n_ind, max_time = max_time, min_obs = 12,
    Q = spar$Q, L = spar$L,
    start_time = as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  )
  proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = aug)
  list(proc = proc, raw = sim$obs)
}

test_that("mmpp_ll matches brute-force expm and legacy mmpp_arma", {
  r <- make_test_grid(5, 5, seed = 2183)
  sim <- make_sim_dataset(r, n_ind = 3, max_time = 20, aug = "7 days", seed = 2184)
  ddl <- make_design_data(sim$proc, r)

  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1 + period, link = "soft_plus", a = 2),
    q_r = mmpp_model(~ 1 + hab1, link = "soft_plus", a = 1.5),
    q_m = mmpp_model(~ hab2, link = "soft_plus", a = 1.2),
    struc = "mult",
    norm = TRUE
  )
  f0 <- fit_mmpp(sim$proc, ddl, model_parameters = mp, fit = FALSE, drop = 0)
  par <- c(0.4, 0.3, -0.1, 0.6, -0.2, 0.5)

  val_fast <- mmpp_ll(par, f0$data_list)
  val_exact <- brute_n2ll(par, f0$data_list)
  expect_equal(val_fast, val_exact, tolerance = 1e-7)

  # Drop = 1e-8 matches exact to tight relative tolerance
  dl_drop <- f0$data_list
  dl_drop$drop <- 1e-8
  expect_equal(mmpp_ll(par, dl_drop), val_exact, tolerance = 1e-6)

  # Legacy mmpp_arma entry point matches
  dl <- f0$data_list
  lp <- moveMMPP:::extract_linpreds(par, dl)
  val_leg <- moveMMPP:::mmpp_arma(
    dl$id, dl$period, dl$dt, dl$cell, dl$ns, dl$np,
    lp$Xb_l, dl$fix_l, dl$period_l, dl$cell_l,
    dl$from_to, lp$Xb_q_r, lp$Xb_q_m,
    eq_prec = dl$eq_prec, link_l = 1L, link_r = 1L, link_m = 1L,
    struc = 1L, a_l = dl$a_l, a_r = dl$a_r, a_m = dl$a_m, norm = dl$norm
  )$n2ll
  expect_equal(val_leg, val_exact, tolerance = 1e-7)
})

test_that("analytic gradient matches numDeriv::grad across all structures, links, clip, and fix_l", {
  r <- make_test_grid(5, 5, seed = 3301)
  sim <- make_sim_dataset(r, n_ind = 3, max_time = 20, aug = "7 days", seed = 3302)
  ddl <- make_design_data(sim$proc, r)

  # Fix detection rate on one unobserved cell to test fix_l derivative == 0
  unobs <- setdiff(seq_len(terra::ncell(r)), unique(sim$proc$cell))
  if (length(unobs)) {
    ddl$lambda$fix[ddl$lambda$cell == unobs[1]] <- 0.25
  }

  configs <- list(
    list(
      name = "mult_norm_softplus",
      mp = mmpp_control(
        lambda = mmpp_model(~ 1 + hab1 + period, link = "soft_plus", a = 2),
        q_r = mmpp_model(~ 1 + hab1, link = "soft_plus", a = 1.5),
        q_m = mmpp_model(~ hab2, link = "soft_plus", a = 1.2),
        struc = "mult", norm = TRUE
      ),
      par = c(0.3, 0.2, -0.05, 0.5, -0.2, 0.4)
    ),
    list(
      name = "mult_unnorm_mixed_links",
      mp = mmpp_control(
        lambda = mmpp_model(~ 1 + hab1, link = "logit", L = 0.01, U = 2.0),
        q_r = mmpp_model(~ 1 + hab1, link = "log"),
        q_m = mmpp_model(~ hab2, link = "log"),
        struc = "mult", norm = FALSE
      ),
      par = c(-0.3, 0.4, -0.4, 0.3, 0.5)
    ),
    list(
      name = "mult_logit_qr_and_clip",
      mp = mmpp_control(
        lambda = mmpp_model(~ 1 + hab1, link = "log"),
        q_r = mmpp_model(~ 1 + hab1, link = "log"),
        q_m = mmpp_model(~ hab2, link = "log"),
        struc = "mult", norm = TRUE, clip = 1.0
      ),
      par = c(-0.5, 0.2, 0.3, 0.8, 0.4)
    ),
    list(
      name = "add_softplus_clip",
      mp = mmpp_control(
        lambda = mmpp_model(~ 1 + hab1, link = "log"),
        q_r = mmpp_model(~ 1 + hab1, link = "logit", L = 0.05, U = 1.5),
        q_m = mmpp_model(~ hab2, link = "soft_plus", a = 2),
        struc = "add", clip = 3.0
      ),
      par = c(-0.6, 0.2, 0.2, -0.3, 0.4)
    ),
    list(
      name = "logistic_form",
      mp = mmpp_control(
        lambda = mmpp_model(~ 1 + hab1, link = "log"),
        q_r = mmpp_model(~ 1 + hab1, link = "logit", L = 0.05, U = 2.0),
        q_m = mmpp_model(~ hab1 + hab2),
        struc = "logistic"
      ),
      par = c(-0.5, 0.2, 0.1, -0.2, 0.4, -0.3)
    ),
    list(
      name = "empty_beta_q_m",
      mp = mmpp_control(
        lambda = mmpp_model(~ 1, link = "log"),
        q_r = mmpp_model(~ 1 + hab1, link = "log"),
        q_m = mmpp_model(~ 1, link = "log"),
        struc = "mult", norm = TRUE
      ),
      par = c(-0.7, -0.2, 0.3)
    )
  )

  for (cfg in configs) {
    f0 <- fit_mmpp(sim$proc, ddl, model_parameters = cfg$mp, fit = FALSE, drop = 0)
    val_ex <- brute_n2ll(cfg$par, f0$data_list)
    vg <- mmpp_n2ll_grad(cfg$par, f0$data_list)
    g_ana <- attr(vg, "gradient")
    g_num <- numDeriv::grad(\(p) mmpp_ll(p, f0$data_list), cfg$par)

    expect_equal(as.numeric(vg), val_ex, tolerance = 1e-6, info = cfg$name)
    expect_equal(g_ana, g_num, tolerance = 1e-5, info = cfg$name)

    # Also test with drop = 1e-8
    dl_d <- f0$data_list
    dl_d$drop <- 1e-8
    vg_d <- mmpp_n2ll_grad(cfg$par, dl_d)
    expect_equal(as.numeric(vg_d), val_ex, tolerance = 1e-5, info = paste0(cfg$name, "_drop"))
    expect_equal(attr(vg_d, "gradient"), g_num, tolerance = 1e-4, info = paste0(cfg$name, "_drop"))
  }
})

test_that("OpenMP threading is bitwise deterministic and by_id sums to total", {
  r <- make_test_grid(6, 6, seed = 5511)
  sim <- make_sim_dataset(r, n_ind = 4, max_time = 25, aug = "8 days", seed = 5512)
  ddl <- make_design_data(sim$proc, r)
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log")
  )
  f0 <- fit_mmpp(sim$proc, ddl, model_parameters = mp, fit = FALSE, nthreads = 1)
  par <- c(-0.6, 0.3, -0.2, 0.25, 0.4)

  dl1 <- f0$data_list; dl1$nthreads <- 1L
  dl2 <- f0$data_list; dl2$nthreads <- 2L
  dl4 <- f0$data_list; dl4$nthreads <- 4L

  v1 <- mmpp_ll(par, dl1)
  v2 <- mmpp_ll(par, dl2)
  v4 <- mmpp_ll(par, dl4)
  expect_identical(v1, v2)
  expect_identical(v1, v4)

  vid <- mmpp_ll(par, dl2, by_id = TRUE)
  expect_equal(sum(vid), v1, tolerance = 1e-12)

  g1 <- mmpp_n2ll_grad(par, dl1)
  g2 <- mmpp_n2ll_grad(par, dl2)
  g4 <- mmpp_n2ll_grad(par, dl4)
  expect_identical(as.numeric(g1), as.numeric(g2))
  expect_identical(attr(g1, "gradient"), attr(g2, "gradient"))
  expect_identical(attr(g1, "gradient"), attr(g4, "gradient"))

  gid <- mmpp_n2ll_grad(par, dl2, by_id = TRUE)
  expect_equal(sum(gid), as.numeric(g1), tolerance = 1e-12)
  expect_equal(rowSums(attr(gid, "gradient")), attr(g1, "gradient"), tolerance = 1e-12)
})

test_that("step-adaptive uniformization handles large spatial rate contrasts accurately", {
  r <- make_test_grid(8, 8, seed = 6613)
  # Create a 100x rate spike in corner cells far from central sightings
  vals <- rep(0, terra::ncell(r))
  vals[1:4] <- 5.0
  r_spike <- terra::setValues(r[[1]], vals)
  names(r_spike) <- "spike"
  r2 <- c(r, r_spike)

  sim <- make_sim_dataset(r2, n_ind = 2, max_time = 20, aug = "10 days", seed = 6614)
  ddl <- make_design_data(sim$proc, r2)
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + spike, link = "log"),
    q_r = mmpp_model(~ 1 + spike, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log")
  )
  f0 <- fit_mmpp(sim$proc, ddl, model_parameters = mp, fit = FALSE, drop = 0)
  par <- c(-0.7, 0.9, -0.4, 0.8, 0.3)

  vg <- mmpp_n2ll_grad(par, f0$data_list)
  val_ex <- brute_n2ll(par, f0$data_list)
  g_num <- numDeriv::grad(\(p) mmpp_ll(p, f0$data_list), par)

  expect_equal(as.numeric(vg), val_ex, tolerance = 1e-6)
  expect_equal(attr(vg, "gradient"), g_num, tolerance = 1e-4)
})

test_that("legacy mmpp_arma handles period-collapsed lambda (np_l = 1 < np)", {
  r <- make_test_grid(5, 5, seed = 2191)
  sim <- make_sim_dataset(r, n_ind = 3, max_time = 20, aug = "7 days", seed = 2192)
  ddl <- make_design_data(sim$proc, r)
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log"),
    struc = "mult", norm = TRUE
  )
  f0 <- fit_mmpp(sim$proc, ddl, model_parameters = mp, fit = FALSE, drop = 0)
  dl <- f0$data_list
  expect_gt(dl$np, 1L)
  expect_equal(dl$np_l, 1L)
  par <- c(-0.5, 0.3, -0.2, 0.3, 0.5)
  lp <- moveMMPP:::extract_linpreds(par, dl)
  val_leg <- moveMMPP:::mmpp_arma(
    dl$id, dl$period, dl$dt, dl$cell, dl$ns, dl$np,
    lp$Xb_l, dl$fix_l, dl$period_l, dl$cell_l,
    dl$from_to, lp$Xb_q_r, lp$Xb_q_m,
    eq_prec = dl$eq_prec, link_l = 2L, link_r = 2L, link_m = 2L,
    struc = 1L, norm = TRUE
  )$n2ll
  expect_true(is.finite(val_leg))
  expect_equal(val_leg, mmpp_ll(par, dl), tolerance = 1e-10)
})

test_that("get_lim_ud is robust where a sparse LU of singular t(Q) fails", {
  set.seed(4729)
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  nc <- terra::ncell(r)
  rb <- c(terra::setValues(r, rnorm(nc)), terra::setValues(r, rnorm(nc)))
  names(rb) <- c("hab1", "hab2")
  mp <- mmpp_control(
    lambda = mmpp_model(~ 1 + hab1, link = "log"),
    q_r = mmpp_model(~ 1 + hab1, link = "log"),
    q_m = mmpp_model(~ hab2, link = "log")
  )
  spar <- make_sim_par(make_sim_dm(make_design_data(cell_data = rb), mp),
                       list(beta_l = c(-0.6, 0.3), beta_q_r = c(-0.2, 0.2), beta_q_m = 0.4))
  Qd <- as.matrix(spar$Q)
  ev <- eigen(t(Qd))
  ud_ex <- Re(ev$vectors[, which.min(abs(ev$values))])
  ud_ex <- ud_ex / sum(ud_ex)
  expect_equal(get_lim_ud(Q = spar$Q), ud_ex, tolerance = 1e-10)
})
