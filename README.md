# moveMMPP

`moveMMPP` fits continuous-time **Markov modulated Poisson process (MMPP)** movement models to animal resight / community-science sightings data on discrete spatial grids (`terra::SpatRaster` or `sf` polygons).

## Features

- **Continuous-time movement & detection:** Jointly estimates spatial movement rates (`q_r`, `q_m`) and state-dependent Poisson detection rates (`lambda`), accounting for both observed sightings and the time elapsed without detections.
- **Time-varying covariates:** Supports temporally dynamic covariates in `lambda`, `q_r`, and `q_m` across user-defined period grids (`aug_timestamp`, `dynamic_q`, and `time_covs`).
- **Fast C++ engine & exact analytic gradients:** Flat-CSR sparse uniformization with active-set support tracking, step-adaptive local rates, OpenMP parallelism across independent inter-sighting blocks (`nthreads`), and single-pass forward-mode exact gradients (`gradient = TRUE`).
- **Path reconstruction & S3 methods:** Sparse OpenMP forward-backward smoothing (`predict_mmpp()`), limiting utilization distributions (`get_lim_ud()`), and standard `print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `logLik()`, `AIC()`, and `ggplot2`-based `plot()` methods.

## Installation

```r
# Install from GitHub (devel branch)
remotes::install_github("dsjohnson/moveMMPP", ref = "devel")
```

## Quick Start

```r
library(moveMMPP)
library(terra)

# 1. Create a simple 15 x 15 habitat grid with two spatial covariates
set.seed(4821)
r <- rast(nrows = 15, ncols = 15, xmin = 0, xmax = 15, ymin = 0, ymax = 15)
xy <- xyFromCell(r, seq_len(ncell(r)))
cx <- (xy[, 1] - 7.5) / 4
cy <- (xy[, 2] - 7.5) / 4
r_cov <- c(
  setValues(r, exp(-0.3 * (cx^2 + cy^2)) + 0.2 * rnorm(ncell(r))),
  setValues(r, sin(cx) * cos(cy) + 0.2 * rnorm(ncell(r)))
)
names(r_cov) <- c("access", "habitat")

# 2. Simulate sightings for 8 individuals over 60 days
ddl0 <- make_design_data(cell_data = r_cov)
mp <- mmpp_control(
  lambda = mmpp_model(~ 1 + access, link = "log"),
  q_r = mmpp_model(~ 1 + access, link = "log"),
  q_m = mmpp_model(~ habitat, link = "log"),
  struc = "mult",
  norm = TRUE
)
sdm <- make_sim_dm(ddl0, mp)
spar <- make_sim_par(sdm, list(
  beta_l = c(-1.4, 0.5),
  beta_q_r = c(-0.8, 0.3),
  beta_q_m = 0.7
))
sim <- sim_mmpp(
  n = 8, max_time = 60, min_obs = 25,
  Q = spar$Q, L = spar$L,
  start_time = as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
)

# 3. Process sightings, build design data, and fit with exact analytic gradient
proc <- process_data(sim$obs, cell_name = "cell", aug_timestamp = "15 days")
ddl <- make_design_data(proc, r_cov)
fit <- fit_mmpp(proc, ddl, model_parameters = mp, nthreads = 2)
summary(fit)

# 4. Plot limiting UD, detection rate, and reconstructed movement paths
plot(fit, what = "ud")
plot(fit, what = "detection")

aux <- seq(min(proc$timestamp), max(proc$timestamp), by = "2 days")
pred <- predict_mmpp(fit, proc, aux_timestamp = aux, nthreads = 2)
plot(pred, id = 1, bg = get_lim_ud(fit))
```

## Time-Varying `Q` and `L`

To allow both detection (`lambda`) and movement (`q_r`, `q_m`) rates to vary across time periods, pass `dynamic_q = TRUE` (or `"q_r"` / `"q_m"`) and period-indexed covariates (`time_covs`) to `make_design_data()`:

```r
# Create multi-layer SpatRasters (one layer per period) for time-varying covariates
np <- max(proc$period)
sst_stack <- do.call(c, lapply(seq_len(np), \(p) {
  setValues(r, sin(2 * pi * (p - 1) / np) * cx + 0.2 * rnorm(ncell(r)))
}))
effort_stack <- do.call(c, lapply(seq_len(np), \(p) {
  setValues(r, 0.3 * (p - 1) / max(np - 1, 1) + 0.2 * rnorm(ncell(r)))
}))

ddl_tv <- make_design_data(
  proc, r_cov,
  dynamic_q = TRUE,
  time_covs = list(sst = sst_stack, effort = effort_stack)
)

mp_tv <- mmpp_control(
  lambda = mmpp_model(~ 1 + access + effort, link = "log"),
  q_r = mmpp_model(~ 1 + access + sst, link = "log"),
  q_m = mmpp_model(~ habitat + sst, link = "log")
)

fit_tv <- fit_mmpp(proc, ddl_tv, model_parameters = mp_tv, nthreads = 2)
AIC(fit, fit_tv)

# Period-specific rate matrices, UDs, and plots
Q_p1 <- get_Q(fit_tv, period = 1)
plot(fit_tv, what = "ud", period = 1)
plot(fit_tv, what = "ud", period = np)
```

Covariates that do not change over time go in `cell_data` (layers of the `SpatRaster`, or columns of the `sf` object). `time_covs` is only for covariates that change over time, i.e. take a value for each period. Temporal and spatio-temporal ones can be given together, as a single object or as a named list of them:

| object | covariate | one value per |
| --- | --- | --- |
| `SpatRaster`, 1 layer per period | spatio-temporal | cell and period |
| `data.frame` with `period` | temporal (non-spatial) | period |
| `data.frame` with `cell` and `period` | spatio-temporal | cell and period |

A single-layer `SpatRaster`, a `data.frame` without `period`, or any `time_covs` when there is only one period is an error that says to put the covariate in `cell_data` instead. So a static layer (here a distance-to-centre surface) is added to `cell_data`, and the seasonality index and monthly SST stack go in `time_covs`:

```r
dist_rast <- setValues(r, sqrt(cx^2 + cy^2))
names(dist_rast) <- "dist"

ddl_mix <- make_design_data(
  proc, c(r_cov, dist_rast),                                 # static: in cell_data
  dynamic_q = TRUE,
  time_covs = list(
    sst    = sst_stack,                                      # np layers: spatio-temporal
    season = data.frame(period = seq_len(np), season = sin(2 * pi * seq_len(np) / np))
  )
)

mp_mix <- mmpp_control(
  lambda = mmpp_model(~ 1 + access + season, link = "log"),  # spatial + temporal
  q_r    = mmpp_model(~ 1 + dist + sst, link = "log"),       # spatial + spatio-temporal
  q_m    = mmpp_model(~ habitat + sst, link = "log")          # value in the cell moved to only
)

fit_mix <- fit_mmpp(proc, ddl_mix, model_parameters = mp_mix, nthreads = 2)
```

`make_design_data()` returns a list of design data frames, one per model component, holding the covariates its formula can use: `lambda` (detection rate) has one row per cell and period; `q_r` (residency, i.e. the rate of leaving a cell) has one row per cell; and `q_m` (movement, i.e. which neighbouring cell is moved to) has one row per possible move between neighbouring cells. Each covariate in `cell_data` or `time_covs` becomes a column of these data frames.

Because each row of `q_m` is a move from one cell to another, each covariate is added to `q_m` twice: once with its own name, giving its value in the cell moved *to*, and once with the prefix `from_`, giving its value in the cell moved *from* (e.g. `sst` and `from_sst`). Habitat layers in `cell_data` are handled the same way. Note that an origin-cell covariate is not identified when the movement rate is row-normalised with a log link (`struc = "mult"`, `norm = TRUE`, the defaults): the rate is `exp(eta_ij) / sum_j exp(eta_ij)`, so any `q_m` term that is constant across the moves out of a cell — every `from_` column, and any purely temporal covariate — cancels exactly. `fit_mmpp()` drops such terms with a warning naming them. Use `norm = FALSE`, `struc = "add"`, or the `soft_plus` link for `q_m` if you want them estimated.

Covariates in `cell_data` are added to all three data frames. Covariates in `time_covs` need a row for each period, which `lambda` always has but `q_r` and `q_m` have only when `dynamic_q` repeats their rows for each period (`TRUE` for both, or `"q_r"` / `"q_m"` for one). Otherwise these covariates are left out of `q_r` and/or `q_m`, and a warning says so.

A `data.frame` component must cover every period and, if it has `cell`, every cell of `cell_data` (not just the cells with sightings, since `q_r` spans all of them). Covariate names must not repeat those of `cell_data`.

See `vignette("moveMMPP-intro", package = "moveMMPP")` for a complete walkthrough including multi-period simulation, model comparison, and visualization.
