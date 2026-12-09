###############################################################################
## moveMMPP + NIMBLE: setup and verification
##
## Sections
##   1-4  Build the shim, register the external C likelihood, define dMMPP.
##   5    Helpers: an independent dense-matrix reference likelihood (base R +
##        Matrix::expm only, no moveMMPP internals) and a data_list -> dMMPP
##        argument converter.
##   A    Option grid: the compiled dMMPP is compared with the independent
##        reference AND with mmpp_ll() for every structure, link, bound, clip,
##        norm, fix_l and time-varying setting. Also nthreads/drop vs mmpp_ll().
##   B    dMMPP inside a compiled nimbleModel (beta nodes -> linear predictors).
##   C    MCMC: posterior from NIMBLE vs fit_mmpp() MLE on simulated data with
##        known truth (vague priors, so posterior ~ N(MLE, vcov)).
##
## Data coding for dMMPP: non-detection (augmented) rows must be coded as cell = -1,
## not NA. NIMBLE treats NA data as missing values and would try to simulate them.
###############################################################################

library(nimble)
library(moveMMPP)
suppressPackageStartupMessages({ library(terra); library(Matrix) })

MCMC_ITER   <- 6000   # per chain (section C)
MCMC_BURN   <- 1000
MCMC_CHAINS <- 2

# 1. Build the NIMBLE shim object ---------------------------------------------
# nimbleExternalCall() links a C object file (.o) into the code it generates; it
# cannot link against an installed package's shared library (moveMMPP.so). The shim
# shipped in inst/include forwards to moveMMPP's registered C callable
# (R_GetCCallable("moveMMPP", "c_mmpp_loglik")), so it only needs R headers.
# The shim is compiled in tempdir() because nimbleExternalCall() strips ".c" and ".o"
# anywhere in the oFile path and warns about spaces.
inc_dir  <- system.file("include", package = "moveMMPP")
if (!file.exists(file.path(inc_dir, "moveMMPP_nimble_shim.c")) ||
    !any(grepl("double clip", readLines(file.path(inc_dir, "moveMMPP_nimble.h")))))
  stop("Installed moveMMPP lacks the current NIMBLE shim: apply the NIMBLE patches, ",
       "run Rcpp::compileAttributes(), and reinstall moveMMPP.")
shim_dir <- file.path(tempdir(), "mmppnimble")
dir.create(shim_dir, showWarnings = FALSE)
file.copy(file.path(inc_dir, c("moveMMPP_nimble.h", "moveMMPP_nimble_shim.c")),
          shim_dir, overwrite = TRUE)
old_wd <- setwd(shim_dir)
stopifnot(system2(file.path(R.home("bin"), "R"),
                  c("CMD", "COMPILE", "moveMMPP_nimble_shim.c")) == 0)
setwd(old_wd)
header_path <- file.path(shim_dir, "moveMMPP_nimble.h")
o_path      <- file.path(shim_dir, "moveMMPP_nimble_shim.o")

# 2. Register C function --------------------------------------------------------
c_mmpp_loglik_nimble <- nimbleExternalCall(
  prototype = function(
    id = double(1), n_id = integer(0),
    period = double(1), n_period = integer(0),
    dt = double(1), n_dt = integer(0),
    cell = double(1), n_cell = integer(0),
    ns = integer(0), np = integer(0),
    Xb_l = double(1), n_Xb_l = integer(0),
    fix_l = double(1), n_fix_l = integer(0),
    period_l = double(1), n_period_l = integer(0),
    cell_l = double(1), n_cell_l = integer(0),
    from_to = double(2), n_from_to_rows = integer(0), n_from_to_cols = integer(0),
    Xb_q_r = double(1), n_Xb_q_r = integer(0),
    Xb_q_m = double(1), n_Xb_q_m = integer(0),
    eq_prec = double(0),
    link_l = integer(0), link_r = integer(0), link_m = integer(0), struc = integer(0),
    a_l = double(0), a_r = double(0), a_m = double(0), norm_int = integer(0),
    l_l = double(0), u_l = double(0), l_r = double(0), u_r = double(0), clip = double(0),
    nthreads = integer(0), drop = double(0),
    log_p = integer(0)
  ) {},
  returnType = double(0),
  Cfun = "moveMMPP_nimble_loglik",
  headerFile = header_path,
  oFile = o_path
)

# 3. Define dMMPP density -------------------------------------------------------
# Codes: link 1 = soft_plus, 2 = log, 3 = logit, 4 = logistic;
#        struc 1 = mult, 2 = add, 3 = logistic (q_m link must then be 4).
dMMPP <- nimbleFunction(
  run = function(
    x = double(1), id = double(1), period = double(1), dt = double(1),
    ns = integer(0), np = integer(0),
    Xb_l = double(1), fix_l = double(1), period_l = double(1), cell_l = double(1),
    from_to = double(2), Xb_q_r = double(1), Xb_q_m = double(1),
    eq_prec = double(0, default = 1e-8),
    link_l = integer(0, default = 1), link_r = integer(0, default = 1),
    link_m = integer(0, default = 1), struc = integer(0, default = 1),
    a_l = double(0, default = 1.0), a_r = double(0, default = 1.0),
    a_m = double(0, default = 1.0), norm = integer(0, default = 1),
    l_l = double(0, default = 0), u_l = double(0, default = 0),
    l_r = double(0, default = 0), u_r = double(0, default = 0),
    clip = double(0, default = 0),
    nthreads = integer(0, default = 1), drop = double(0, default = 0),
    log = integer(0, default = 0)
  ) {
    returnType(double(0))
    return(c_mmpp_loglik_nimble(
      id, length(id), period, length(period), dt, length(dt), x, length(x),
      ns, np,
      Xb_l, length(Xb_l), fix_l, length(fix_l),
      period_l, length(period_l), cell_l, length(cell_l),
      from_to, dim(from_to)[1], dim(from_to)[2],
      Xb_q_r, length(Xb_q_r), Xb_q_m, length(Xb_q_m),
      eq_prec, link_l, link_r, link_m, struc,
      a_l, a_r, a_m, norm,
      l_l, u_l, l_r, u_r, clip, nthreads, drop,
      log
    ))
  }
)

# 4. Dummy sampler & distribution registration ----------------------------------
rMMPP <- nimbleFunction(
  run = function(
    n = integer(0), id = double(1), period = double(1), dt = double(1),
    ns = integer(0), np = integer(0), Xb_l = double(1), fix_l = double(1),
    period_l = double(1), cell_l = double(1), from_to = double(2),
    Xb_q_r = double(1), Xb_q_m = double(1), eq_prec = double(0, default = 1e-8),
    link_l = integer(0, default = 1), link_r = integer(0, default = 1),
    link_m = integer(0, default = 1), struc = integer(0, default = 1),
    a_l = double(0, default = 1.0), a_r = double(0, default = 1.0),
    a_m = double(0, default = 1.0), norm = integer(0, default = 1),
    l_l = double(0, default = 0), u_l = double(0, default = 0),
    l_r = double(0, default = 0), u_r = double(0, default = 0),
    clip = double(0, default = 0),
    nthreads = integer(0, default = 1), drop = double(0, default = 0)
  ) {
    returnType(double(1))
    stop("rMMPP direct simulation is not implemented.")
    return(numeric(length(id)))  # never reached; NIMBLE requires a return()
  }
)

registerDistributions(list(
  dMMPP = list(
    BUGSdist = paste0("dMMPP(id, period, dt, ns, np, Xb_l, fix_l, period_l, cell_l, from_to, ",
                      "Xb_q_r, Xb_q_m, eq_prec, link_l, link_r, link_m, struc, a_l, a_r, a_m, ",
                      "norm, l_l, u_l, l_r, u_r, clip, nthreads, drop)"),
    types = c(
      'value = double(1)', 'id = double(1)', 'period = double(1)', 'dt = double(1)',
      'ns = integer(0)', 'np = integer(0)',
      'Xb_l = double(1)', 'fix_l = double(1)', 'period_l = double(1)', 'cell_l = double(1)',
      'from_to = double(2)', 'Xb_q_r = double(1)', 'Xb_q_m = double(1)',
      'eq_prec = double(0)', 'link_l = integer(0)', 'link_r = integer(0)',
      'link_m = integer(0)', 'struc = integer(0)', 'a_l = double(0)',
      'a_r = double(0)', 'a_m = double(0)', 'norm = integer(0)',
      'l_l = double(0)', 'u_l = double(0)', 'l_r = double(0)', 'u_r = double(0)',
      'clip = double(0)', 'nthreads = integer(0)', 'drop = double(0)'
    ),
    discrete = TRUE
  )
))

# 5. Helpers ----------------------------------------------------------------------
link_code  <- function(x) match(x, c("soft_plus", "log", "logit", "logistic"))
struc_code <- function(x) match(x, c("mult", "add", "logistic"))

# Constant (non-beta) dMMPP arguments from a fit_mmpp() data_list.
dmmpp_consts <- function(dl, nthreads = 1L, drop = 0) {
  list(
    x = ifelse(is.na(dl$cell), -1, as.numeric(dl$cell)),   # -1 = no detection
    id = as.numeric(dl$id), period = as.numeric(dl$period), dt = dl$dt,
    ns = dl$ns, np = dl$np,
    fix_l = dl$fix_l, period_l = as.numeric(dl$period_l), cell_l = as.numeric(dl$cell_l),
    from_to = matrix(as.numeric(dl$from_to), nrow = 2), eq_prec = dl$eq_prec,
    link_l = link_code(dl$link_l), link_r = link_code(dl$link_r),
    link_m = link_code(dl$link_m), struc = struc_code(dl$struc),
    a_l = dl$a_l, a_r = dl$a_r, a_m = dl$a_m, norm = as.integer(dl$norm),
    l_l = dl$l_l, u_l = dl$u_l, l_r = dl$l_r, u_r = dl$u_r, clip = dl$clip,
    nthreads = as.integer(nthreads), drop = drop
  )
}

# Independent dense reference -2 log L (base R + Matrix::expm; no moveMMPP code).
sp1  <- function(x, a = 1) pmax(0, x) + log1p(exp(-abs(a * x))) / a
lgt  <- function(x) 1 / (1 + exp(-x))
linkf <- function(x, link, a = 1, L = 0, U = 0)
  switch(link, soft_plus = sp1(x, a), log = exp(x), logit = L + (U - L) * lgt(x),
         logistic = lgt(x))
ref_Q <- function(par, dl, p = 1L) {
  ns <- dl$ns; pm <- dl$par_map
  from <- as.integer(dl$from_to[1, ]) + 1L; to <- as.integer(dl$from_to[2, ]) + 1L
  E <- length(from)
  Xr <- as.matrix(dl$X_q_r)
  rr <- if (nrow(Xr) == ns) seq_len(ns) else (p - 1L) * ns + seq_len(ns)
  r <- linkf(drop(Xr[rr, , drop = FALSE] %*% par[pm$beta_q_r]), dl$link_r, dl$a_r, dl$l_r, dl$u_r)
  xm <- if (length(pm$beta_q_m)) {
    Xm <- as.matrix(dl$X_q_m)
    mr <- if (nrow(Xm) == E) seq_len(E) else (p - 1L) * E + seq_len(E)
    drop(Xm[mr, , drop = FALSE] %*% par[pm$beta_q_m])
  } else rep(0, E)
  m <- linkf(xm, if (dl$struc == "logistic") "logistic" else dl$link_m, dl$a_m)
  Q <- matrix(0, ns, ns)
  if (dl$struc == "add") {
    Q[cbind(from, to)] <- r[from] + m
  } else {
    M <- matrix(0, ns, ns); M[cbind(from, to)] <- m
    if (isTRUE(dl$norm)) {
      rs <- rowSums(M); rs[rs == 0] <- 1
      Q <- r * (M / rs); diag(Q) <- -r
    } else Q <- r * M
  }
  if (!(isTRUE(dl$norm) && dl$struc != "add")) { diag(Q) <- 0; diag(Q) <- -rowSums(Q) }
  if (dl$clip > 0 && !(dl$struc != "add" && dl$link_r == "logit")) {
    q <- -diag(Q); Q <- ifelse(q > dl$clip, dl$clip / q, 1) * Q
  }
  Q
}
ref_L <- function(par, dl) {
  Lm <- matrix(0, dl$ns, dl$np_l)
  val <- linkf(drop(as.matrix(dl$X_l) %*% par[dl$par_map$beta_l]), dl$link_l, dl$a_l, dl$l_l, dl$u_l)
  val[is.finite(dl$fix_l)] <- dl$fix_l[is.finite(dl$fix_l)]
  Lm[cbind(as.integer(dl$cell_l) + 1L, as.integer(dl$period_l) + 1L)] <- val
  Lm
}
ref_n2ll <- function(par, dl) {
  Lm <- ref_L(par, dl)
  Ql <- lapply(seq_len(dl$np_q), function(p) ref_Q(par, dl, p))
  out <- 0
  for (i in seq_len(dl$N)) {
    if (i == 1L || dl$id[i] != dl$id[i - 1L]) { phi <- numeric(dl$ns); phi[dl$cell[i] + 1L] <- 1; next }
    p  <- dl$period[i] + 1L
    Qp <- Ql[[if (dl$np_q == 1L) 1L else p]]
    Lp <- Lm[, if (ncol(Lm) == 1L) 1L else p]
    v  <- as.numeric(phi %*% as.matrix(Matrix::expm(Matrix::Matrix((Qp - diag(Lp)) * dl$dt[i]))))
    if (!is.na(dl$cell[i])) {
      c1 <- dl$cell[i] + 1L; u <- v[c1] * Lp[c1]; phi <- numeric(dl$ns); phi[c1] <- 1
    } else { u <- sum(v); phi <- v / u }
    out <- out - 2 * log(u)
  }
  out
}

# Simulated test data (shared by A and B) ---------------------------------------
set.seed(2025)
r  <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
nc <- terra::ncell(r)
rb <- c(terra::setValues(r, rnorm(nc)), terra::setValues(r, rnorm(nc)))
names(rb) <- c("hab1", "hab2")
mp_sim <- mmpp_control(lambda = mmpp_model(~ 1 + hab1, link = "log"),
                       q_r = mmpp_model(~ 1 + hab1, link = "log"),
                       q_m = mmpp_model(~ hab2, link = "log"))
sp  <- make_sim_par(make_sim_dm(make_design_data(cell_data = rb), mp_sim),
                    list(beta_l = c(-0.5, 0.3), beta_q_r = c(-0.3, 0.2), beta_q_m = 0.5))
sim <- sim_mmpp(n = 3, max_time = 30, min_obs = 15, Q = sp$Q, L = sp$L,
                start_time = as.POSIXct("2025-01-01", tz = "UTC"))
proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "10 days")
ddl  <- make_design_data(proc, rb)
np   <- max(proc$period)
sst  <- do.call(c, lapply(seq_len(np), \(p) terra::setValues(r, rnorm(nc, p / 2))))
ddl_tv <- make_design_data(proc, rb, dynamic_q = TRUE, time_covs = list(sst = sst))
ddl_fix <- ddl
ddl_fix$lambda$fix <- ifelse(ddl_fix$lambda$hab1 < -0.8, 0.25, NA_real_)

# A. Option grid -------------------------------------------------------------------
cat("\n== A. Compiled dMMPP vs independent reference and mmpp_ll ==\n")
cdMMPP <- compileNimble(dMMPP)
mm <- mmpp_model
cases <- list(
  "mult, norm, log links" = list(ddl, mmpp_control(
    lambda = mm(~ hab1, link = "log"), q_r = mm(~ hab1, link = "log"), q_m = mm(~ hab2, link = "log"))),
  "mult, no norm, soft_plus (a = 2)" = list(ddl, mmpp_control(
    lambda = mm(~ hab1, link = "soft_plus", a = 2), q_r = mm(~ hab1, link = "soft_plus", a = 2),
    q_m = mm(~ hab2, link = "soft_plus"), norm = FALSE)),
  "mult, norm, clip = 0.6" = list(ddl, mmpp_control(
    lambda = mm(~ hab1, link = "log"), q_r = mm(~ hab1, link = "soft_plus"),
    q_m = mm(~ hab2, link = "log"), clip = 0.6)),
  "mult, logit q_r & lambda (L, U)" = list(ddl, mmpp_control(
    lambda = mm(~ hab1, link = "logit", L = 0.05, U = 1.5), q_r = mm(~ hab1, link = "logit", L = 0.1, U = 2),
    q_m = mm(~ hab2, link = "log"))),
  "add, clip = 0.6" = list(ddl, mmpp_control(
    lambda = mm(~ hab1, link = "log"), q_r = mm(~ hab1, link = "soft_plus"),
    q_m = mm(~ hab2, link = "log"), struc = "add", clip = 0.6)),
  "logistic, logit q_r (L, U)" = list(ddl, mmpp_control(
    lambda = mm(~ hab1, link = "log"), q_r = mm(~ hab1, link = "logit", L = 0.1, U = 2),
    q_m = mm(~ hab2), struc = "logistic")),
  "mult, fix_l on some cells" = list(ddl_fix, mmpp_control(
    lambda = mm(~ hab1, link = "log"), q_r = mm(~ hab1, link = "log"), q_m = mm(~ hab2, link = "log"))),
  "time-varying lambda, q_r, q_m" = list(ddl_tv, mmpp_control(
    lambda = mm(~ hab1 + sst, link = "log"), q_r = mm(~ hab1 + sst, link = "log"),
    q_m = mm(~ hab2 + sst, link = "log")))
)
eval_case <- function(dl, par, nthreads = 1L, drop = 0) {
  lp <- moveMMPP:::extract_linpreds(par, dl)
  do.call(cdMMPP, c(dmmpp_consts(dl, nthreads, drop),
                    list(Xb_l = lp$Xb_l, Xb_q_r = lp$Xb_q_r, Xb_q_m = lp$Xb_q_m, log = 1L)))
}
set.seed(7)
resA <- do.call(rbind, lapply(names(cases), function(nm) {
  dl  <- fit_mmpp(proc, cases[[nm]][[1]], model_parameters = cases[[nm]][[2]],
                  fit = FALSE, drop = 0)$data_list
  par <- rnorm(max(unlist(dl$par_map)), 0, 0.4)
  ll_n <- eval_case(dl, par)
  ll_m <- -0.5 * mmpp_ll(par, dl)
  ll_r <- -0.5 * ref_n2ll(par, dl)
  data.frame(case = nm, np_l = dl$np_l, np_q = dl$np_q, nimble = ll_n,
             rel_vs_mmpp_ll = abs(ll_n - ll_m) / abs(ll_m),
             rel_vs_reference = abs(ll_n - ll_r) / abs(ll_r))
}))
print(resA, digits = 10, row.names = FALSE)
stopifnot(all(resA$rel_vs_mmpp_ll < 1e-12), all(resA$rel_vs_reference < 1e-8))

# nthreads / drop are forwarded: compare with mmpp_ll using the same settings
dl_tv <- fit_mmpp(proc, ddl_tv, model_parameters = cases[[8]][[2]], fit = FALSE,
                  drop = 1e-8, nthreads = 2L)$data_list
par_tv <- rnorm(max(unlist(dl_tv$par_map)), 0, 0.4)
ll_n2 <- eval_case(dl_tv, par_tv, nthreads = 2L, drop = 1e-8)
ll_m2 <- -0.5 * mmpp_ll(par_tv, dl_tv)
cat(sprintf("nthreads = 2, drop = 1e-8: NIMBLE %.10f | mmpp_ll %.10f | rel diff %.1e\n",
            ll_n2, ll_m2, abs(ll_n2 - ll_m2) / abs(ll_m2)))
stopifnot(abs(ll_n2 - ll_m2) / abs(ll_m2) < 1e-12)

# B/C. Model code ------------------------------------------------------------------
# Linear predictors from beta nodes. The if/else is resolved when the model is defined
# (nimble cannot compile a length-1 slice such as beta[1:1] inside inprod()).
mmpp_code <- nimbleCode({
  for (k in 1:nbl) beta_l[k] ~ dnorm(0, sd = 10)
  for (k in 1:nbr) beta_q_r[k] ~ dnorm(0, sd = 10)
  for (k in 1:nbm) beta_q_m[k] ~ dnorm(0, sd = 10)
  if (nbl == 1) { for (j in 1:nl) Xb_l[j] <- X_l[j, 1] * beta_l[1] } else {
    for (j in 1:nl) Xb_l[j] <- inprod(X_l[j, 1:nbl], beta_l[1:nbl]) }
  if (nbr == 1) { for (j in 1:nr) Xb_q_r[j] <- X_q_r[j, 1] * beta_q_r[1] } else {
    for (j in 1:nr) Xb_q_r[j] <- inprod(X_q_r[j, 1:nbr], beta_q_r[1:nbr]) }
  if (nbm == 1) { for (j in 1:nm) Xb_q_m[j] <- X_q_m[j, 1] * beta_q_m[1] } else {
    for (j in 1:nm) Xb_q_m[j] <- inprod(X_q_m[j, 1:nbm], beta_q_m[1:nbm]) }
  y[1:N] ~ dMMPP(id[1:N], period[1:N], dt[1:N], ns, np, Xb_l[1:nl], fix_l[1:nl],
                 period_l[1:nl], cell_l[1:nl], from_to[1:2, 1:E],
                 Xb_q_r[1:nr], Xb_q_m[1:nm], eq_prec, link_l, link_r, link_m, struc,
                 a_l, a_r, a_m, norm, l_l, u_l, l_r, u_r, clip, nthreads, drop)
})
build_mmpp_model <- function(dl, inits) {
  k <- dmmpp_consts(dl)
  y <- k$x; k$x <- NULL
  consts <- c(k, list(
    N = length(y), nbl = ncol(dl$X_l), nbr = ncol(dl$X_q_r), nbm = ncol(dl$X_q_m),
    nl = nrow(dl$X_l), nr = nrow(dl$X_q_r), nm = nrow(dl$X_q_m), E = ncol(dl$from_to),
    X_l = as.matrix(dl$X_l), X_q_r = as.matrix(dl$X_q_r), X_q_m = as.matrix(dl$X_q_m)))
  # calculate = FALSE: the external C code only exists after compilation.
  # The size-mismatch warning is expected (dMMPP's arguments differ in length from y).
  nimbleModel(mmpp_code, constants = consts, data = list(y = y), inits = inits,
              check = FALSE, calculate = FALSE)
}
split_par <- function(par, dl) list(beta_l = par[dl$par_map$beta_l],
                                    beta_q_r = par[dl$par_map$beta_q_r],
                                    beta_q_m = par[dl$par_map$beta_q_m])

# B. dMMPP inside a compiled nimbleModel --------------------------------------------
cat("\n== B. Compiled nimbleModel ==\n")
dlB  <- fit_mmpp(proc, ddl_tv, model_parameters = cases[[8]][[2]], fit = FALSE, drop = 0)$data_list
parB <- rnorm(max(unlist(dlB$par_map)), 0, 0.4)
cmB  <- compileNimble(build_mmpp_model(dlB, split_par(parB, dlB)))
invisible(cmB$calculate())            # fills the deterministic Xb_* nodes
ll_mB <- cmB$calculate("y")
ll_rB <- -0.5 * mmpp_ll(parB, dlB)
cat(sprintf("time-varying model: calculate('y') = %.10f | mmpp_ll = %.10f | rel diff %.1e\n",
            ll_mB, ll_rB, abs(ll_mB - ll_rB) / abs(ll_rB)))
stopifnot(abs(ll_mB - ll_rB) / abs(ll_rB) < 1e-12)
# change a beta node and recompute: the likelihood must track the new parameters
parB2 <- parB + 0.1
sp2 <- split_par(parB2, dlB)
cmB$beta_l <- sp2$beta_l; cmB$beta_q_r <- sp2$beta_q_r; cmB$beta_q_m <- sp2$beta_q_m
invisible(cmB$calculate())
ll_mB2 <- cmB$calculate("y"); ll_rB2 <- -0.5 * mmpp_ll(parB2, dlB)
cat(sprintf("after updating beta:  calculate('y') = %.10f | mmpp_ll = %.10f | rel diff %.1e\n",
            ll_mB2, ll_rB2, abs(ll_mB2 - ll_rB2) / abs(ll_rB2)))
stopifnot(abs(ll_mB2 - ll_rB2) / abs(ll_rB2) < 1e-12)

# C. MCMC vs MLE -----------------------------------------------------------------------
# Note: runMCMC prints "value in right-hand-side-only variable is NA or NaN, in variable:
# fix_l". This is expected: NA in fix_l means "lambda not fixed" to the C engine.
cat("\n== C. NIMBLE MCMC vs fit_mmpp() MLE ==\n")
set.seed(11)
rC  <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 8, ymin = 0, ymax = 8)
ncC <- terra::ncell(rC)
rbC <- c(terra::setValues(rC, rnorm(ncC)), terra::setValues(rC, rnorm(ncC)))
names(rbC) <- c("hab1", "hab2")
mpC <- mmpp_control(lambda = mm(~ 1 + hab1, link = "log"), q_r = mm(~ 1 + hab1, link = "log"),
                    q_m = mm(~ hab2, link = "log"))
truth <- c(-0.3, 0.5, -0.2, 0.4, 0.8)
spC <- make_sim_par(make_sim_dm(make_design_data(cell_data = rbC), mpC),
                    list(beta_l = truth[1:2], beta_q_r = truth[3:4], beta_q_m = truth[5]))
simC  <- sim_mmpp(n = 8, max_time = 60, min_obs = 25, Q = spC$Q, L = spC$L,
                  start_time = as.POSIXct("2025-01-01", tz = "UTC"))
procC <- process_data(simC$obs, cell_name = "cell", aug_timestamp = "5 days")
fitC  <- fit_mmpp(procC, make_design_data(procC, rbC), model_parameters = mpC, drop = 0)
dlC   <- fitC$data_list
se    <- sqrt(diag(fitC$vcov))

mC  <- build_mmpp_model(dlC, split_par(fitC$par, dlC))
cmC <- compileNimble(mC)
conf <- configureMCMC(mC, nodes = NULL, print = FALSE)
conf$addSampler(target = c("beta_l", "beta_q_r", "beta_q_m"), type = "RW_block",
                control = list(propCov = fitC$vcov, adaptive = TRUE))
cmcmc <- compileNimble(buildMCMC(conf), project = mC)
inits_fun <- function() split_par(fitC$par + rnorm(length(fitC$par), 0, 2 * se), dlC)
t_mcmc <- system.time(
  samp <- runMCMC(cmcmc, niter = MCMC_ITER, nburnin = MCMC_BURN, nchains = MCMC_CHAINS,
                  inits = inits_fun, samplesAsCodaMCMC = TRUE, progressBar = FALSE)
)[["elapsed"]]
cols  <- c(paste0("beta_l[", 1:2, "]"), paste0("beta_q_r[", 1:2, "]"), "beta_q_m[1]")
draws <- as.matrix(samp)[, cols]
ess   <- coda::effectiveSize(samp)[cols]
rhat  <- coda::gelman.diag(samp[, cols], autoburnin = FALSE)$psrf[, 1]
q     <- apply(draws, 2, quantile, c(0.025, 0.975))
resC <- data.frame(
  param = cols, truth = truth, mle = fitC$par, se = se,
  post_mean = colMeans(draws), post_sd = apply(draws, 2, sd),
  z_mean_vs_mle = (colMeans(draws) - fitC$par) / se,
  sd_ratio = apply(draws, 2, sd) / se,
  ci95_covers_truth = q[1, ] <= truth & truth <= q[2, ],
  ess = round(ess), rhat = rhat)
print(resC, digits = 4, row.names = FALSE)
cat(sprintf("MCMC: %d chains x %d iterations (%d burn-in) in %.1f s\n",
            MCMC_CHAINS, MCMC_ITER, MCMC_BURN, t_mcmc))
# With vague priors the posterior is approximately N(MLE, vcov):
stopifnot(all(abs(resC$z_mean_vs_mle) < 0.3),
          all(resC$sd_ratio > 0.75 & resC$sd_ratio < 1.33),
          all(resC$rhat < 1.05), all(resC$ess > 200))
cat("\nAll NIMBLE checks passed.\n")
