# `moveMMPP`: `master` (`54de1bc`) vs `ctmcCore` (`8bfc6dd`) — Benchmark Report

Generated 2026-12-10 09:21 by `testing_info/bench_mmpp_master_vs_ctmcCore.R` (runtime 3.2 min; Darwin, arm64, R 4.5.2).

## Setup

- **master:** `54de1bc`
- **ctmcCore:** `8bfc6dd`
- **Model:** 4-period time-varying `lambda ~ 1 + hab1 + period`, static `q_r ~ 1 + hab1`, `q_m ~ hab2`, `log` links, `struc = "mult"`, `norm = TRUE`.
- **Timing & memory:** Median of 3 replicates after warm-up across 3 parameter vectors; each mode executed in an isolated fresh R subprocess (`gc()` peak R heap and `/usr/bin/time -l` peak OS RSS).

## 1. Numerical Agreement (`master` vs `ctmcCore`)

| Grid (cells) | Sightings | Max rel diff `-2ll` (`drop = 0`) | Max rel diff `-2ll` (`drop = 1e-8`) | Max rel diff `-2ll` (`grad`, 4t) | Max `|Q_ii diff|` | Max `|UD diff|` |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 176 | 1.22e-11 | 1.22e-11 | 1.22e-11 | 0.00e+00 | 3.56e-17 |
| 50x50 (2,500) | 279 | 2.35e-11 | 2.35e-11 | 2.35e-11 | 0.00e+00 | 1.76e-17 |
| 100x100 (10,000) | 381 | 9.05e-12 | 9.05e-12 | 9.05e-12 | 0.00e+00 | 2.26e-17 |
| 200x200 (40,000) | 379 | 3.98e-11 | 3.98e-11 | 3.98e-11 | 0.00e+00 | — |

## 2. Speed-Up (Data Prep, Likelihood, & 6-Parameter Gradient)

| Grid (cells) | Data prep (`master` -> `ctmcCore`) | `master` `-2ll` | `ctmcCore` `drop = 0` (1t) | `ctmcCore` `drop = 1e-8` (1t) | `ctmcCore` `drop = 1e-8` (4t) | `ctmcCore` `grad` (4t) |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 0.096 -> 0.267 s (0.4x) | 0.009 s | 0.003 s (3.0x) | 0.006 s (1.5x) | 0.002 s (**4.5x**) | 0.005 s (1.8x) |
| 50x50 (2,500) | 0.169 -> 0.310 s (0.5x) | 0.091 s | 0.019 s (4.8x) | 0.015 s (6.1x) | 0.005 s (**18.2x**) | 0.016 s (5.7x) |
| 100x100 (10,000) | 0.597 -> 0.371 s (1.6x) | 0.472 s | 0.043 s (11.0x) | 0.022 s (21.5x) | 0.008 s (**59.0x**) | 0.026 s (18.2x) |
| 200x200 (40,000) | 2.557 -> 0.794 s (3.2x) | 2.282 s | 0.055 s (41.5x) | 0.029 s (78.7x) | 0.013 s (**175.5x**) | 0.038 s (60.1x) |

## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)

| Grid (cells) | Peak OS RSS (`master` -> `ctmcCore` 1t) | RSS Change | Peak OS RSS (`ctmcCore` 4t) | Peak R Heap (`master` -> `ctmcCore` 1t) |
|---|---:|---:|---:|---:|
| 20x20 (400) | 471.4 -> 448.0 MB | -5% | 426.8 MB | 308.2 -> 313.3 MB |
| 50x50 (2,500) | 591.8 -> 432.6 MB | -27% | 436.0 MB | 318.2 -> 319.4 MB |
| 100x100 (10,000) | 847.1 -> 458.8 MB | -46% | 494.9 MB | 340.8 -> 331.9 MB |
| 200x200 (40,000) | 1216.0 -> 599.6 MB | -51% | 627.9 MB | 383.2 -> 395.9 MB |

## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)

| Grid (cells) | `master` | `ctmcCore` (1t) | `ctmcCore` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `ctmcCore` 1t / 4t) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 4.34 s | 1.28 s (3.4x) | **0.53 s (8.3x)** | 1.44e-08 | 1.04e-06 | 1.60e-06 | 552.5 -> 442.1 / 438.3 MB |
| 50x50 (2,500) | 35.63 s | 2.11 s (16.9x) | **0.79 s (45.2x)** | 1.19e-08 | 1.13e-06 | 8.64e-07 | 816.6 -> 501.0 / 480.8 MB |
