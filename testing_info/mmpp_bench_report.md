# `moveMMPP`: `master` (`54de1bc`) vs `devel` (`ddce653`) — Improvements & Benchmark Report

Generated 2026-12-06 on macOS Sequoia (arm64, R 4.5.2, Apple clang 17.0.0 with `-O3 -march=native` and OpenMP).

## Overview

The `devel` branch (`v0.0.1.9000`, commit `ddce653`) was fast-forwarded from `master` (`v0.0.0.9034`, commit `54de1bc`) and upgraded with the C++, gradient, parallelism, memory, and S3 improvements from `dsjohnson/walk` (`devel`), plus MMPP-specific optimizations and full support for time-varying covariates in both movement ($\mathbf{Q}$) and detection ($\boldsymbol{\Lambda}$).

All changes were verified against `master` in isolated R subprocesses, backed by 129 `testthat` unit tests, a vignette (`vignettes/moveMMPP-intro.Rmd`), and a clean `devtools::check()` (0 errors, 0 warnings).

---

## Key Improvements Over `master`

### 1. Speed & Likelihood Engine (`src/mmpp_common.h`, `src/mmpp_n2ll.cpp`)
- **Flat CSR storage without per-step matrix assembly:** `master` constructed sparse $n_s \times n_s$ matrices `L`, `lnG = (Q - L) * dt`, and `P` at every observation step and called dense `expQ2::sv_exp_Q()`. `devel` builds `Q` directly into a flat CSR graph once per evaluation (shared across periods when `Q` is time-varying) and stores `L_mat` flat, computing exit rates $g_{ii} = -Q_{ii} + \lambda_i$ on the fly with zero per-step matrix allocations.
- **Exact active-set support tracking & sighting-step scalar accumulation:** Every sighting collapses $\phi$ to a single cell $e_c$, so propagation visits only reachable cells. On sighting steps, `devel` accumulates only the single observed cell's entry rather than writing a full `ns`-vector.
- **Step-adaptive local uniformization & fast Poisson window:** Starts each step at local rate $\alpha_{\text{step}} = 1.5 \max_{j \in \text{act}}(q_j + \lambda_j)$ (bumping automatically on violation), paired with a mode-centered geometric-tail Poisson window (1 `lgamma` + 1 `exp` per step).
- **Dense gather fast path & adaptive mass dropping:** Switches to branchless `Q^T` dense gather when `drop = 0` and the active set exceeds $n_s / 2$. Default `drop = eq_prec` in `fit_mmpp()` trims negligible tail mass with relative-accuracy safeguards (`1e-6`), automatic Poisson tail extension, and 4-step lookback checkpointing across quadrature points.
- **OpenMP parallelism over independent inter-sighting blocks:** Because each sighting resets $\phi = e_c$ with zero derivatives, inter-sighting intervals are mathematically independent both across and within individuals. Blocks run in parallel (`nthreads`) via an atomic counter (avoiding `schedule(dynamic)` for macOS `libomp` compatibility) with deterministic per-individual reduction.
- **NIMBLE wrapper preserved:** `mmpp_arma()` (`src/mmpp_arma.cpp`) retains its exact signature for `src/mmpp_nimble_wrapper.cpp` while delegating to the new fast engine.

### 2. Exact Analytic Gradient & Optimizer Enhancements (`src/mmpp_grad.cpp`, `R/fit_mmpp.R`)
- Single-pass forward-mode differentiation (`mmpp_n2ll_grad()`) computes `-2 log L` and exact derivatives with respect to `beta_l`, `beta_q_r`, and `beta_q_m` simultaneously, with template-specialized parameter loops and dynamic scale-invariant derivative dropping.
- `fit_mmpp()` uses `gradient = TRUE` by default with evaluation caching (avoiding duplicate `fn`/`gr` calls), a local-cell `rate_guard`, and $2p$ central differences of the analytic gradient for the Hessian (`hess_from_grad()`) instead of $O(p^2)$ finite-difference `numDeriv::hessian()`.

### 3. Memory Reductions
- Eliminated per-step sparse matrix allocations in C++, $O(n^2)$ `bind_rows()` loops in `R/process_data.R`, many-to-many joins in `R/make_design_data.R`, dense $n_s \times n_s$ transition matrices in `R/sim_mmpp.R`, and `apply(..., sd)` copies in `R/model_matrix.R`.
- Switched integer indices to zero-copy 32-bit `Rcpp::IntegerVector` (with `-DARMA_64BIT_WORD=1` set consistently in `src/Makevars` and `src/Makevars.win`).
- Automatically collapses period-constant `lambda`, `q_r`, and `q_m` design matrices to `1` period when formulas do not use time-varying columns.

### 4. New Features & Bug Fixes
- **Time-varying `Q` and `L`:** `make_design_data(..., dynamic_q = TRUE | "q_r" | "q_m", time_covs = ...)` accepts multi-layer `SpatRaster` lists or `(cell, period)` / `(period)` data frames and propagates period-varying covariates through `fit_mmpp()`, `mmpp_ll()`, `mmpp_n2ll_grad()`, `get_Q()`, `get_lim_ud()`, `predict_mmpp()`, and `sim_mmpp()`.
- **Model forms & path reconstruction:** Added `struc = "logistic"` (reversible CTMC with closed-form `lim_ud_logistic()`), rate `clip`, full C++ `"logit"` link support, sparse OpenMP forward-backward `predict_mmpp()`, and `walk`-consistent S3 methods (`coef`, `vcov`, `nobs`, `logLik`, `AIC`, `confint`, `summary`, `print`, and `ggplot2` `plot` methods for `mmpp_fit`, `mmpp_pred`, `mmpp_ud`, and `mmpp_ddl`).
- **Bugs fixed from `master`:**
  - `mmpp_ll()` previously passed `link_r` instead of `link_l` to C++.
  - `mmpp_arma()` ignored `eq_prec`; `soft_plus()` used unqualified `abs()` instead of `std::abs()`; C++ `load_Q_*()` / `load_L()` ignored `"logit"`.
  - `fit_mmpp(..., fit = FALSE)` left `log_lik` and `aic` empty (`opt$objective` vs `opt$value`).
  - `get_betas()` returned variance (`diag(V)`) instead of SE (`sqrt(diag(V))`) and errored when `q_m` had no covariates.
  - `sim_mmpp()` ignored `start_loc` and failed on `get_lim_ud(Q = Q)`; `make_sim_par()` omitted `link_l`/`a_l`.

---

## Benchmarks: `master` vs `devel`

### A. Scaling Across Raster Sizes (`testing_info/bench_mmpp_master_vs_devel.R`)
4-period time-varying detection (`lambda ~ 1 + hab1 + period`), static movement (`q_r ~ 1 + hab1`, `q_m ~ hab2`), `log` links, `struc = "mult"`, `norm = TRUE`. Median of 3 replicates after warm-up across 3 parameter vectors, each mode run in its own fresh R subprocess.

**Numerical agreement (`master` vs `devel`):**

| Grid (cells) | Sightings | Max rel diff `-2 log L` (`drop = 0`) | Max rel diff `-2 log L` (`drop = 1e-8`) | Max rel diff `-2 log L` (`grad`, 4t) | Max `\|Q_ii diff\|` | Max `\|UD diff\|` |
|---|---:|---:|---:|---:|---:|---:|
| 20×20 (400) | 176 | 1.22e-11 | 1.22e-11 | 1.22e-11 | 0 | 0 |
| 50×50 (2,500) | 279 | 2.35e-11 | 2.35e-11 | 2.35e-11 | 0 | 0 |
| 100×100 (10,000) | 381 | 9.05e-12 | 9.05e-12 | 9.05e-12 | 0 | 0 |
| 200×200 (40,000) | 379 | 3.98e-11 | 3.98e-11 | 3.98e-11 | 0 | — |

**Wall-clock speed-up (data prep, single likelihood, & 6-parameter gradient):**

| Grid (cells) | Data prep (`master` → `devel`) | `master` `-2ll` | `devel` `drop = 0` (1t) | `devel` `drop = 1e-8` (1t) | `devel` `drop = 1e-8` (4t) | `devel` `grad` (4t, 6 params) |
|---|---:|---:|---:|---:|---:|---:|
| 20×20 (400) | 0.078 → 0.046 s (1.7×) | 0.009 s | 0.003 s (3.0×) | 0.006 s (1.5×) | 0.002 s (**4.5×**) | 0.005 s (1.8×) |
| 50×50 (2,500) | 0.167 → 0.095 s (1.8×) | 0.091 s | 0.018 s (5.1×) | 0.015 s (6.1×) | 0.005 s (**18.2×**) | 0.016 s (5.7×) |
| 100×100 (10,000) | 0.605 → 0.169 s (3.6×) | 0.489 s | 0.043 s (11.4×) | 0.023 s (21.3×) | 0.008 s (**61.1×**) | 0.026 s (18.8×) |
| 200×200 (40,000) | 2.568 → 0.474 s (5.4×) | 2.277 s | 0.056 s (40.7×) | 0.028 s (81.3×) | 0.012 s (**189.8×**) | 0.037 s (**61.5×**) |

**Full `fit_mmpp()` (optimization + Hessian/vcov) & peak memory:**

| Grid (cells) | `master` | `devel` (1t) | `devel` (4t) | `\|logLik diff\|` | Max `\|par diff\|` | Max `\|SE diff\|` | Peak RSS (`master` → `devel`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20×20 (400) | 4.26 s | 1.35 s (3.2×) | **0.53 s (8.0×)** | 1.44e-08 | 1.04e-06 | 1.60e-06 | 497 → 425 MB (-14%) |
| 50×50 (2,500) | 36.31 s | 2.16 s (16.8×) | **0.81 s (45.1×)** | 1.19e-08 | 1.13e-06 | 8.64e-07 | 790 → 483–502 MB (**-39%**) |
| 100×100 (10,000) | — | — | **1.80 s** (`conv = 0`) | — | — | — | 603 MB (`devel` 4t) |

**Isolated peak OS RSS & R heap on likelihood evaluation:**

| Grid (cells) | Peak OS RSS (`master` → `devel` 1t) | RSS Change | Peak R Heap (`master` → `devel` 1t) |
|---|---:|---:|---:|
| 20×20 (400) | 475.4 → 432.6 MB | -9% | 308.2 → 245.0 MB (-21%) |
| 50×50 (2,500) | 564.0 → 441.8 MB | -22% | 318.2 → 260.8 MB (-18%) |
| 100×100 (10,000) | 771.8 → 465.9 MB | **-40%** | 340.8 → 266.6 MB (-22%) |
| 200×200 (40,000) | 1029.0 → 597.0 MB (578.2 MB at 4t) | **-42%** | 383.2 → 322.1 MB (-16%) |

*(Baseline R + `terra`/`Matrix`/`dplyr` startup accounts for ~240–380 MB of the RSS floor, so incremental package memory drops by ~65% at 40,000 cells.)*

---

### B. Realistic Masked Archipelago With `fix = 0` Ocean Cells
80×40 grid with 4 island interiors masked out (2,796 admissible cells: 280 coastal haul-out cells + 2,516 unobservable open-ocean cells with `fix = 0`), strong spatial `human_pop` heterogeneity, 8 quarterly periods over 2 years, and 40 unbalanced individuals (790 sightings, range 2–43 per individual):

| Test | `master` | `devel` (1t) | `devel` (4t) | Agreement | Peak RSS (`master` → `devel`) |
|---|---:|---:|---:|---|---|
| `log` links, single `-2ll` | 0.404 s | 0.196 s (2.1×) | **0.053 s (7.6×)** | rel diff `4.98e-11` | — |
| `log` links, full `fit_mmpp()` | 190.07 s | 36.80 s (5.2×) | **9.68 s (19.6×)** | `\|ll\|` `1.29e-07`, `\|par\|` `1.75e-05`, `\|SE\|` `1.20e-05` | 769.5 → 525.3–536.1 MB (**-32%**) |
| `soft_plus`, `struc = "mult"` | 0.290 s | — | **0.017 s (17.1×)** | rel diff `1.20e-10` | 560.1 → 451.1 MB (**-19%**) |
| `soft_plus`, `struc = "add"` | 0.830 s | — | **0.559 s (1.5×)** | rel diff `1.45e-10` | 560.1 → 451.1 MB (**-19%**) |

---

### C. Multi-Year Time-Varying `Q` & `L` (`devel` New Capability, `testing_info/bench_mmpp_time_varying.R`)
3-year, 12-period (quarterly) sightings dataset, 30 individuals (~1,100 sightings, ~1,405 rows), time-varying `effort` in `lambda`, and time-varying `sst` in both `q_r` and `q_m` (8 parameters):

| Grid (cells) | `make_design_data` (`data_list`) | `mmpp_ll` (1t → 4t) | `mmpp_n2ll_grad` (1t → 4t) | Full `fit_mmpp` (4t): static-Q / TV-`q_r` / full TV-`Q+L` | `predict_mmpp` (4t, ~2,370 rows) |
|---|---:|---:|---:|---:|---:|
| 50×50 (2,500) | 0.16 s (14.7 MB) | 0.191 → 0.053 s (3.6×) | 0.833 → 0.228 s (3.7×) | 9.91 s / 13.80 s / **19.11 s** | 0.213 s (2.09% nz) |
| 100×100 (10,000) | 0.32 s (59.1 MB) | 0.282 → 0.081 s (3.5×) | 1.209 → 0.329 s (3.7×) | 14.89 s / 22.59 s / **26.43 s** | 0.631 s (0.53% nz) |

- On both grids, AIC selected the true full TV-`Q+L` model and all 8 parameters were recovered within `|z| <= 1.05` of truth (`conv = 0`).
- Full end-to-end simulation & plotting script: `testing_info/demo_mmpp_archipelago.R`.

---

## Compatibility Notes Before Merging to `master`
1. Models with `link_l != link_r` now use `link_l` properly instead of `master`'s `link_r` typo.
2. `fit$results$*$se_beta` now reports true standard errors (`sqrt(diag(V))`) rather than variances (`diag(V)`).
3. `ggplot2` was added to `Imports` (matching `walk`) for the S3 `plot()` methods.
