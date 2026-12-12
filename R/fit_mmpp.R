#' @title Fit MMPP movement model to resight data
#' @description Estimates the coefficients of the detection (\code{lambda}), residency
#'   (\code{q_r}) and movement (\code{q_m}) models specified in \code{model_parameters} by
#'   maximum likelihood.
#' @details The model treats each animal as moving among the cells of \code{ddl} as a
#'   continuous-time Markov chain with rate matrix \eqn{Q} (built from \code{q_r} and
#'   \code{q_m}), and being sighted in its current cell at rate \eqn{\lambda}. Rates are per
#'   \code{time_unit} of \code{\link{process_data}} (per day by default). The unit is stored
#'   in the fit as \code{data_list$time_unit}, shown by \code{print()}, and checked by
#'   \code{\link{predict_mmpp}}.
#'
#'   Columns of a model matrix that are constant (other than the \code{lambda} and \code{q_r}
#'   intercepts) cannot be estimated and are dropped. For \code{q_m} under the default
#'   row-normalised log-link movement model (\code{struc = "mult"}, \code{norm = TRUE}), any term
#'   that is constant across the moves out of each cell (e.g. a \code{from_} covariate or a purely
#'   temporal covariate) cancels and is dropped with a warning naming it.
#' @param data A processed data frame produced by \code{\link{process_data}}.
#' @param ddl A design data list produced by \code{\link{make_design_data}}.
#' @param model_parameters Model specification from \code{\link{mmpp_control}}.
#' @param pen_fun Optional function of the parameter vector \code{par} returning a log-prior
#'   (penalty) value; the function minimised is then -2 log-likelihood - 2 \code{pen_fun(par)}.
#' @param hessian Logical. Calculate Hessian and parameter variance-covariance matrix?
#' @param start Optional named list of starting values
#'   \code{list(beta_l = ..., beta_q_r = ..., beta_q_m = ...)}, each in the order of the columns
#'   of the model matrix (as in \code{fit$results}); omitted components start at 0.
#' @param method Optimization method passed to \code{\link[optimx]{optimr}}.
#' @param fit Logical. Should the likelihood be optimized? With \code{FALSE} the model is only
#'   set up and evaluated at \code{start}, e.g. to check a model or obtain \code{data_list}.
#' @param eq_prec Precision of the uniformization matrix exponential approximation. Defaults to
#'   \code{1.0e-8}.
#' @param nthreads Number of OpenMP threads used to evaluate independent inter-sighting blocks
#'   in parallel. Defaults to \code{1}.
#' @param drop Probability mass that may be dropped per uniformization step during forward
#'   propagation (with adaptive relative-accuracy safeguards). Defaults to \code{eq_prec}.
#'   Use \code{drop = 0} for exact support tracking.
#' @param gradient Logical. Use the exact analytic gradient (\code{\link{mmpp_n2ll_grad}})
#'   during optimization and compute the Hessian by central differences of the gradient?
#'   Defaults to \code{TRUE}.
#' @param rate_guard Positive safety multiplier rejecting optimizer trial steps whose
#'   uniformization rate exceeds \code{rate_guard} times the maximum rate accepted so far.
#'   Defaults to \code{10}; set to \code{Inf} or \code{FALSE} to disable.
#' @param max_unif Cap on the expected number of uniformized jumps in one time step (largest
#'   exit rate x \code{dt}), i.e. on the length of the uniformization series. The cost of one
#'   likelihood evaluation grows linearly with this number, so parameter values implying movement
#'   far faster than the data support (e.g. poor starting values) could otherwise make a single
#'   evaluation run for hours. Optimizer trial points exceeding the cap are rejected (value
#'   \code{Inf}), and starting values exceeding it stop with an error. Direct calls to
#'   \code{\link{mmpp_ll}}, \code{\link{mmpp_n2ll_grad}} and \code{\link{predict_mmpp}} use
#'   \code{data_list$max_unif}. Defaults to \code{1e6}; \code{0} removes the cap.
#' @param debug Integer from 1-4 opening \code{browser()} for developers.
#' @param ... Additional arguments passed to \code{\link[optimx]{optimr}}.
#' @return An object of class \code{"mmpp_fit"}: a list with
#'   \describe{
#'     \item{\code{par}}{estimated coefficients (all components, in the order \code{lambda},
#'       \code{q_r}, \code{q_m});}
#'     \item{\code{vcov}}{their variance-covariance matrix (\code{NULL} if
#'       \code{hessian = FALSE});}
#'     \item{\code{log_lik}, \code{aic}}{maximised log-likelihood and AIC;}
#'     \item{\code{hessian}}{Hessian of the negative log-likelihood (or \code{NULL});}
#'     \item{\code{results}}{list of coefficient tables \code{lambda}, \code{q_r}, \code{q_m}
#'       (see \code{\link{get_betas}});}
#'     \item{\code{opt}, \code{start}}{the optimiser output and the starting values;}
#'     \item{\code{data_list}}{everything needed to evaluate the likelihood (used by
#'       \code{\link{get_Q}}, \code{\link{predict_mmpp}}, \code{\link{mmpp_ll}}, ...);}
#'     \item{\code{id_info}, \code{pen_fun}, \code{model_parameters}}{bookkeeping.}
#'   }
#'   Use \code{summary()}, \code{coef()}, \code{confint()}, \code{AIC()} and \code{plot()} on it
#'   (see \code{\link{mmpp_fit_methods}}).
#' @seealso \code{\link{process_data}}, \code{\link{make_design_data}},
#'   \code{\link{mmpp_control}}, \code{\link{mmpp_fit_methods}}, \code{\link{predict_mmpp}},
#'   \code{\link{get_lim_ud}}
#' @examples
#' \donttest{
#' library(terra)
#' grid <- rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
#' set.seed(1)
#' hab <- setValues(grid, rnorm(16))
#' names(hab) <- "hab"
#' mp <- mmpp_control(
#'   lambda = mmpp_model(~ 1, link = "log"),
#'   q_r = mmpp_model(~ 1 + hab, link = "log"),
#'   q_m = mmpp_model(~ hab, link = "log")
#' )
#' # simulate sightings of 3 animals
#' sp <- make_sim_par(make_sim_dm(make_design_data(cell_data = hab), mp),
#'                    list(beta_l = -1, beta_q_r = c(-1, 0.2), beta_q_m = 0.3))
#' sim <- sim_mmpp(n = 3, max_time = 30, min_obs = 10, Q = sp$Q, L = sp$L,
#'                 start_time = as.POSIXct("2025-01-01", tz = "UTC"))
#' # fit
#' proc <- process_data(sim$obs, cell_name = "cell")
#' ddl <- make_design_data(proc, hab)
#' fit <- fit_mmpp(proc, ddl, model_parameters = mp)
#' summary(fit)
#' get_lim_ud(fit)
#' }
#' @references Hewitt, J., Gelfand, A. E., & Schick, R. S. (2023). Time-discretization
#'   approximation enriches continuous-time discrete-space models for animal movement.
#'   The Annals of Applied Statistics, 17:740-760.
#' @author Devin S. Johnson, Brett T. McClintock
#' @importFrom stats ppois
#' @export
fit_mmpp <- function(
  data,
  ddl,
  model_parameters = mmpp_control(),
  pen_fun = NULL,
  hessian = TRUE,
  start = NULL,
  method = "nlminb",
  fit = TRUE,
  eq_prec = 1.0e-8,
  nthreads = 1,
  drop = eq_prec,
  gradient = TRUE,
  rate_guard = 10,
  max_unif = 1e6,
  debug = 0,
  ...
) {
  if (debug == 1) browser()

  if (!isTRUE(attr(data, "proc_data"))) {
    stop("'data' must first be processed with process_data().", call. = FALSE)
  }
  time_unit <- attr(data, "time_unit")
  time_unit <- if (is.null(time_unit)) "days" else check_time_unit(time_unit)

  # Canonical cell map (one row per cell, ordered by cellx)
  q_r_cells <- ddl$q_r[!duplicated(ddl$q_r$cellx), , drop = FALSE]
  q_r_cells <- q_r_cells[order(q_r_cells$cellx), , drop = FALSE]
  ns <- nrow(q_r_cells)
  np <- as.integer(max(ddl$quad_pts$period, ddl$lambda$period, na.rm = TRUE))

  cell_idx_df <- q_r_cells[, c("cell", "cellx"), drop = FALSE]
  data <- dplyr::left_join(data, cell_idx_df, by = "cell")
  data$period <- ifelse(is.na(data$cell), data$period - 1L, data$period)

  if (!inherits(model_parameters, "mmpp_cont")) {
    stop("'model_parameters' must be created with mmpp_control().")
  }
  struc <- model_parameters$struc

  # ---- Build design matrices (supporting static & time-varying covariates) ----
  # 1. lambda
  ddl_l <- ddl$lambda[order(ddl$lambda$period, ddl$lambda$cellx), , drop = FALSE]
  X_l <- dm_lambda(model_parameters$lambda$form, list(lambda = ddl_l))$X_l
  fix_l <- as.numeric(ddl_l$fix)
  period_l <- as.integer(ddl_l$period - 1L)
  cell_l <- as.integer(ddl_l$cellx - 1L)
  if (is_period_constant(X_l, fix_l, ns, np)) {
    X_l <- X_l[seq_len(ns), , drop = FALSE]
    fix_l <- fix_l[seq_len(ns)]
    period_l <- integer(ns)
    cell_l <- cell_l[seq_len(ns)]
    np_l <- 1L
  } else {
    np_l <- np
  }

  # 2. q_r
  qr_has_per <- "period" %in% names(ddl$q_r) && length(unique(ddl$q_r$period)) > 1L
  if (qr_has_per) {
    ddl_qr <- ddl$q_r[order(ddl$q_r$period, ddl$q_r$cellx), , drop = FALSE]
    if (nrow(ddl_qr) != ns * np) {
      stop("Time-varying 'ddl$q_r' must have ns * np rows (one per cell and period).")
    }
    X_q_r <- dm_q_r(model_parameters$q_r$form, list(q_r = ddl_qr))$X_q_r
    if (is_period_constant(X_q_r, NULL, ns, np)) {
      X_q_r <- X_q_r[seq_len(ns), , drop = FALSE]
      np_q_r <- 1L
    } else {
      np_q_r <- np
    }
  } else {
    ddl_qr <- q_r_cells
    X_q_r <- dm_q_r(model_parameters$q_r$form, list(q_r = ddl_qr))$X_q_r
    np_q_r <- 1L
  }

  # 3. q_m (canonical static edge graph from period 1)
  qm_has_per <- "period" %in% names(ddl$q_m) && length(unique(ddl$q_m$period)) > 1L
  if (qm_has_per) {
    q_m_p1 <- ddl$q_m[ddl$q_m$period == min(ddl$q_m$period), , drop = FALSE]
  } else {
    q_m_p1 <- ddl$q_m
  }
  q_m_p1 <- q_m_p1[order(q_m_p1$from_cellx, q_m_p1$cellx), , drop = FALSE]
  from_q <- as.integer(q_m_p1$from_cellx - 1L)
  to_q <- as.integer(q_m_p1$cellx - 1L)
  from_to <- rbind(from_q, to_q)
  E <- length(from_q)

  X_q_m_cell <- NULL
  ud_closed <- FALSE
  if (struc == "logistic") {
    X_q_m_cell <- dm_q_cell(model_parameters$q_m$form, list(q_r = ddl_qr))$X_q_m_cell
    if (qr_has_per && is_period_constant(X_q_m_cell, NULL, ns, np)) {
      X_q_m_cell <- X_q_m_cell[seq_len(ns), , drop = FALSE]
      np_q_m <- 1L
    } else {
      np_q_m <- if (qr_has_per && ncol(X_q_m_cell) > 0L) np else 1L
    }
    if (ncol(X_q_m_cell) == 0L) {
      X_q_m <- matrix(0, nrow = E, ncol = 0L)
      np_q_m <- 1L
    } else if (np_q_m == 1L) {
      X_q_m <- X_q_m_cell[to_q + 1L, , drop = FALSE] - X_q_m_cell[from_q + 1L, , drop = FALSE]
    } else {
      X_q_m <- matrix(0, nrow = E * np, ncol = ncol(X_q_m_cell))
      colnames(X_q_m) <- colnames(X_q_m_cell)
      for (p in seq_len(np)) {
        off_c <- (p - 1L) * ns
        off_e <- (p - 1L) * E
        X_q_m[off_e + seq_len(E), ] <-
          X_q_m_cell[off_c + to_q + 1L, , drop = FALSE] -
          X_q_m_cell[off_c + from_q + 1L, , drop = FALSE]
      }
    }
    rownames(X_q_m) <- NULL
    fwd_edges <- paste(from_q, to_q)
    rev_edges <- paste(to_q, from_q)
    ud_closed <- all(rev_edges %in% fwd_edges)
  } else if (qm_has_per) {
    ddl_qm <- ddl$q_m[order(ddl$q_m$period, ddl$q_m$from_cellx, ddl$q_m$cellx), , drop = FALSE]
    if (nrow(ddl_qm) != E * np) {
      stop("Time-varying 'ddl$q_m' must have E * np rows (one per edge and period).")
    }
    X_q_m <- dm_q_m(model_parameters$q_m$form, list(q_m = ddl_qm))$X_q_m
    if (ncol(X_q_m) == 0L || is_period_constant(X_q_m, NULL, E, np)) {
      X_q_m <- X_q_m[seq_len(E), , drop = FALSE]
      np_q_m <- 1L
    } else {
      np_q_m <- np
    }
  } else {
    ddl_qm <- q_m_p1
    X_q_m <- dm_q_m(model_parameters$q_m$form, list(q_m = ddl_qm))$X_q_m
    np_q_m <- 1L
  }
  # With struc = "mult", norm = TRUE and a log link, the movement rate is
  # exp(eta_ij) / sum_j exp(eta_ij), so any q_m column that is constant over the edges leaving
  # each cell (e.g. an origin-cell 'from_' covariate) cancels exactly and is not identifiable.
  # Drop such columns with a warning instead of returning a meaningless estimate.
  qm_dropped <- NULL
  if (struc == "mult" && isTRUE(model_parameters$norm) &&
      identical(model_parameters$q_m$link, "log") && ncol(X_q_m) > 0L) {
    bad <- origin_constant_cols(X_q_m, from_q, E)
    if (any(bad)) {
      qm_dropped <- which(bad)
      warning("q_m term(s) ", paste0("'", colnames(X_q_m)[bad], "'", collapse = ", "),
              " dropped: constant across the moves out of each cell, so not identifiable when ",
              "the movement rate is row-normalised (struc = \"mult\", norm = TRUE, log link). ",
              "Use norm = FALSE, struc = \"add\", or link = \"soft_plus\" to estimate it.",
              call. = FALSE)
      X_q_m <- X_q_m[, !bad, drop = FALSE]
      if (np_q_m > 1L && (ncol(X_q_m) == 0L || is_period_constant(X_q_m, NULL, E, np))) {
        X_q_m <- X_q_m[seq_len(E), , drop = FALSE]
        np_q_m <- 1L
      }
    }
  }
  np_q <- max(np_q_r, np_q_m)

  par_map <- list(
    beta_l = seq_len(ncol(X_l)),
    beta_q_r = seq_len(ncol(X_q_r)) + ncol(X_l)
  )
  if (ncol(X_q_m) != 0L) {
    par_map$beta_q_m <- seq_len(ncol(X_q_m)) + ncol(X_q_r) + ncol(X_l)
  }

  # ---- Link and control parameters ----
  link_l <- model_parameters$lambda$link
  link_r <- model_parameters$q_r$link
  link_m <- model_parameters$q_m$link
  if (!link_l %in% c("soft_plus", "log", "logit")) {
    stop("lambda 'link' must be 'soft_plus', 'log', or 'logit'.")
  }
  if (!link_r %in% c("soft_plus", "log", "logit")) {
    stop("q_r 'link' must be 'soft_plus', 'log', or 'logit'.")
  }
  if (!link_m %in% c("soft_plus", "log", "logistic")) {
    stop("q_m 'link' must be 'soft_plus', 'log', or 'logistic'.")
  }

  a_l <- model_parameters$lambda$a
  a_r <- model_parameters$q_r$a
  a_m <- model_parameters$q_m$a
  l_l <- model_parameters$lambda$L
  u_l <- model_parameters$lambda$U
  l_r <- model_parameters$q_r$L
  u_r <- model_parameters$q_r$U
  norm <- model_parameters$norm
  clip <- model_parameters$clip

  dt_vec <- as.numeric(data$delta)
  dt_vec[is.na(dt_vec)] <- 0

  cell_cols <- intersect(c("cell", "cellx", "x", "y"), names(q_r_cells))
  data_list <- list(
    N = as.integer(nrow(data)),
    ns = as.integer(ns),
    np = np,
    np_l = as.integer(np_l),
    np_q = as.integer(np_q),
    nthreads = as.integer(nthreads),
    drop = drop,
    time_unit = time_unit,
    # detection
    id = as.integer(data$idx - 1L),
    period = as.integer(data$period - 1L),
    dt = dt_vec,
    cell = as.integer(data$cellx - 1L),
    # lambda
    X_l = X_l,
    fix_l = fix_l,
    period_l = period_l,
    cell_l = cell_l,
    # Q
    from_to = from_to,
    X_q_r = X_q_r,
    X_q_m = X_q_m,
    X_q_m_cell = X_q_m_cell,
    ud_closed = ud_closed,
    par_map = par_map,
    eq_prec = eq_prec,
    max_unif = as.numeric(max_unif),
    link_l = link_l,
    link_r = link_r,
    link_m = link_m,
    struc = struc,
    a_l = a_l,
    a_r = a_r,
    a_m = a_m,
    l_l = l_l,
    u_l = u_l,
    l_r = l_r,
    u_r = u_r,
    norm = norm,
    clip = clip,
    cell_map = as.data.frame(q_r_cells[, cell_cols, drop = FALSE])
  )

  if (is.null(start)) start <- list()
  if (is.null(start$beta_l)) start$beta_l <- rep(0, ncol(X_l))
  if (is.null(start$beta_q_r)) start$beta_q_r <- rep(0, ncol(X_q_r))
  if (!is.null(qm_dropped) && length(start$beta_q_m) == ncol(X_q_m) + length(qm_dropped)) {
    start$beta_q_m <- start$beta_q_m[-qm_dropped]  # user start given for the full formula
  }
  if (is.null(start$beta_q_m)) start$beta_q_m <- rep(0, ncol(X_q_m))
  par_start <- c(start$beta_l, start$beta_q_r, start$beta_q_m)

  pen <- if (is.null(pen_fun)) function(par) 0 else pen_fun
  use_grad <- isTRUE(gradient) && !("gr" %in% names(list(...)))

  # Cache value + gradient at the last evaluated point so optimisers don't duplicate work
  cache <- new.env(parent = emptyenv())
  cache$n_cap <- 0L # evaluations rejected by max_unif
  guard_hit <- if (is.numeric(rate_guard) && is.finite(rate_guard) && rate_guard > 0) {
    make_mmpp_rate_guard(data_list, rate_guard)
  } else {
    function(par) FALSE
  }

  gr_fun <- function(par, data_list, ...) {
    if (!is.null(cache$par) && identical(par, cache$par) && !is.null(cache$g)) {
      return(cache$g)
    }
    if (guard_hit(par)) {
      cache$par <- par
      cache$f <- Inf
      cache$g <- rep(NA_real_, length(par))
      return(cache$g)
    }
    v <- tryCatch(mmpp_n2ll_grad(par, data_list), error = function(e) e)
    if (inherits(v, "error")) {
      if (!is_unif_cap_error(v)) stop(v)
      cache$par <- par
      cache$f <- Inf
      cache$g <- rep(NA_real_, length(par))
      cache$cap_hit <- TRUE
      cache$n_cap <- cache$n_cap + 1L
      return(cache$g)
    }
    cache$cap_hit <- FALSE
    g <- attr(v, "gradient")
    if (!is.null(pen_fun)) g <- g - 2 * numDeriv::grad(pen_fun, par)
    cache$par <- par
    cache$f <- as.numeric(v) - 2 * pen(par)
    if (!is.finite(cache$f)) g[] <- NA_real_
    cache$g <- g
    g
  }

  obj_fun <- function(par, data_list, ...) {
    if (!is.null(cache$par) && identical(par, cache$par)) return(cache$f)
    if (use_grad) {
      gr_fun(par, data_list)
      return(cache$f)
    }
    if (guard_hit(par)) return(Inf)
    v <- tryCatch(mmpp_ll(par, data_list), error = function(e) e)
    if (inherits(v, "error")) {
      if (!is_unif_cap_error(v)) stop(v)
      cache$cap_hit <- TRUE
      cache$n_cap <- cache$n_cap + 1L
      return(Inf)
    }
    cache$cap_hit <- FALSE
    as.numeric(v) - 2 * pen(par)
  }

  if (debug == 2) browser()

  # A start exceeding max_unif would only be rejected (Inf); say why instead of letting the
  # optimizer fail obscurely. (With the analytic gradient the result is cached and reused.)
  if (fit && max_unif > 0) {
    obj_fun(par_start, data_list)
    if (isTRUE(cache$cap_hit)) {
      stop("The starting values imply more than max_unif = ", format(max_unif),
           " uniformization terms in a time step (exit rate x dt), i.e. far faster movement ",
           "than the data support. Use smaller starting values for the rate parameters ",
           "(lambda and q_r intercepts and/or movement coefficients), or raise max_unif.",
           call. = FALSE)
    }
  }

  if (fit) {
    message("Optimizing likelihood...")
    opt <- if (use_grad) {
      optimx::optimr(par = par_start, fn = obj_fun, gr = gr_fun, method = method,
                     data_list = data_list, ...)
    } else {
      optimx::optimr(par = par_start, fn = obj_fun, method = method,
                     data_list = data_list, ...)
    }

    # If the optimizer kept running into max_unif and stopped close to it, the estimate is
    # limited by the cap rather than by the data.
    if (cache$n_cap > 0 && max_unif > 0) {
      a_hat <- mmpp_unif_rate(opt$par, data_list) * max(data_list$dt)
      if (is.finite(a_hat) && a_hat > 0.5 * max_unif) {
        warning("The optimization was limited by max_unif = ", format(max_unif), " (",
                cache$n_cap, " trial points rejected; the estimate implies ",
                format(a_hat, digits = 3), " uniformization terms per step). ",
                "Raise max_unif if this movement rate is plausible.", call. = FALSE)
      }
    }
    if (opt$convergence != 0) {
      message("There was a problem with optimization... See output 'optimx' object.")
    }
    if (hessian) {
      message("Calculating Hessian and variance-covariance matrices...")
      H <- if (use_grad) {
        hess_from_grad(\(b) gr_fun(b, data_list), opt$par)
      } else {
        numDeriv::hessian(obj_fun, opt$par, data_list = data_list)
      }
      V <- 2 * solve(H)
    } else {
      V <- NULL
      H <- NULL
    }
  } else {
    hessian <- FALSE
    V <- NULL
    H <- NULL
    val <- obj_fun(par_start, data_list)
    opt <- list(par = par_start, value = val, objective = val)
  }

  if (debug == 3) browser()

  par <- as.vector(opt$par)
  beta <- get_betas(par, V, data_list)

  if (!hessian) {
    V <- NULL
    H <- NULL
  }

  id_first <- which(c(TRUE, data$idx[-1L] != data$idx[-nrow(data)]))
  id_info <- data.frame(
    id = as.character(data$id[id_first]),
    start = id_first,
    n = diff(c(id_first, nrow(data) + 1L)),
    stringsAsFactors = FALSE
  )

  out <- list(
    par = par,
    vcov = V,
    log_lik = -0.5 * as.numeric(opt$value),
    aic = as.numeric(opt$value) + 2 * length(par),
    hessian = if (!is.null(H)) 0.5 * H else NULL,
    results = beta,
    opt = opt,
    start = par_start,
    data_list = data_list,
    id_info = id_info,
    pen_fun = pen_fun,
    model_parameters = model_parameters
  )
  class(out) <- c("mmpp_fit", "list")

  if (debug == 4) browser()

  out
}

#' @noRd
# Columns of the edge design matrix X (E rows per period block, edges in the same order in every
# block) that take a single value over the edges leaving each origin cell, in every block.
origin_constant_cols <- function(X, from, E) {
  first <- match(from, from)                       # first edge of each origin cell's group
  nb <- nrow(X) %/% E
  idx <- rep(first, times = nb) + rep((seq_len(nb) - 1L) * E, each = E)
  vapply(seq_len(ncol(X)), function(k) {
    v <- X[, k]
    tol <- 1e-10 * max(1, max(abs(v)))
    all(abs(v - v[idx]) <= tol)
  }, logical(1))
}

#' @noRd
is_period_constant <- function(mat, vec = NULL, block_size, np) {
  if (np <= 1L || nrow(mat) != block_size * np) return(FALSE)
  if (!is.null(vec)) {
    v0 <- vec[seq_len(block_size)]
    na0 <- is.na(v0)
    for (p in 2:np) {
      vp <- vec[(p - 1L) * block_size + seq_len(block_size)]
      if (!identical(na0, is.na(vp))) return(FALSE)
      if (any(v0[!na0] != vp[!na0])) return(FALSE)
    }
  }
  if (ncol(mat) > 0L) {
    m0 <- mat[seq_len(block_size), , drop = FALSE]
    for (p in 2:np) {
      mp <- mat[(p - 1L) * block_size + seq_len(block_size), , drop = FALSE]
      if (any(m0 != mp)) return(FALSE)
    }
  }
  TRUE
}

# hess_from_grad(): central differences of the exact gradient, from ctmcCore
#' @importFrom ctmcCore hess_from_grad
NULL

#' @noRd
make_mmpp_rate_guard <- function(data_list, factor = 10) {
  amax <- NA_real_
  obs_cells <- sort(unique(data_list$cell[!is.na(data_list$cell)] + 1L))
  guard_cells <- NULL
  if (length(obs_cells)) {
    from1 <- data_list$from_to[1L, ] + 1L
    to1 <- data_list$from_to[2L, ] + 1L
    in_obs <- from1 %in% obs_cells | to1 %in% obs_cells
    guard_cells <- sort(unique(c(obs_cells, from1[in_obs], to1[in_obs])))
  }
  function(par) {
    a <- mmpp_unif_rate(par, data_list, cells = guard_cells)
    if (is.na(amax)) {
      amax <<- a
      return(FALSE)
    }
    if (is.finite(a) && a <= factor * amax) {
      amax <<- max(amax, a)
      return(FALSE)
    }
    TRUE
  }
}

#' @noRd
mmpp_unif_rate <- function(par, data_list, cells = NULL) {
  a <- tryCatch({
    L_mat <- get_L(par, data_list)
    max_l <- if (is.null(cells)) max(L_mat) else max(L_mat[cells, , drop = FALSE])
    max_q <- 0
    for (p in seq_len(data_list$np_q)) {
      Q <- get_Q(list(par = par, data_list = data_list), period = p)
      d <- abs(Matrix::diag(Q))
      mq <- if (is.null(cells)) max(d) else max(d[cells])
      if (mq > max_q) max_q <- mq
    }
    max_q + max_l
  }, error = function(e) Inf)
  if (is.na(a)) Inf else a
}
