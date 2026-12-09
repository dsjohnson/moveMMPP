# `moveMMPP`: `master` (`54de1bc`) vs `devel` (`a860530`) — Benchmark Report

Generated 2026-12-08 16:32 by `testing_info/bench_mmpp_master_vs_devel.R` (runtime 3.5 min; Darwin, arm64, R 4.5.2).

## Setup

- **master:** `54de1bc`
- **devel:** `a860530`
- **Model:** 4-period time-varying `lambda ~ 1 + hab1 + period`, static `q_r ~ 1 + hab1`, `q_m ~ hab2`, `log` links, `struc = "mult"`, `norm = TRUE`.
- **Timing & memory:** Median of 3 replicates after warm-up across 3 parameter vectors; each mode executed in an isolated fresh R subprocess (`gc()` peak R heap and `/usr/bin/time -l` peak OS RSS).

## 1. Numerical Agreement (`master` vs `devel`)

| Grid (cells) | Sightings | Max rel diff `-2ll` (`drop = 0`) | Max rel diff `-2ll` (`drop = 1e-8`) | Max rel diff `-2ll` (`grad`, 4t) | Max `|Q_ii diff|` | Max `|UD diff|` |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 176 | 1.22e-11 | 1.22e-11 | 1.22e-11 | 0.00e+00 | 3.12e-17 |
| 50x50 (2,500) | 279 | 2.35e-11 | 2.35e-11 | 2.35e-11 | 0.00e+00 | 1.89e-17 |
| 100x100 (10,000) | 381 | 9.05e-12 | 9.05e-12 | 9.05e-12 | 0.00e+00 | 2.10e-17 |
| 200x200 (40,000) | 379 | 3.98e-11 | 3.98e-11 | 3.98e-11 | 0.00e+00 | — |

## 2. Speed-Up (Data Prep, Likelihood, & 6-Parameter Gradient)

| Grid (cells) | Data prep (`master` -> `devel`) | `master` `-2ll` | `devel` `drop = 0` (1t) | `devel` `drop = 1e-8` (1t) | `devel` `drop = 1e-8` (4t) | `devel` `grad` (4t) |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 0.091 -> 0.050 s (1.8x) | 0.010 s | 0.003 s (3.3x) | 0.006 s (1.7x) | 0.002 s (**5.0x**) | 0.006 s (1.7x) |
| 50x50 (2,500) | 0.172 -> 0.105 s (1.6x) | 0.094 s | 0.020 s (4.7x) | 0.017 s (5.5x) | 0.005 s (**18.8x**) | 0.021 s (4.5x) |
| 100x100 (10,000) | 0.576 -> 0.170 s (3.4x) | 0.518 s | 0.047 s (11.0x) | 0.024 s (21.6x) | 0.007 s (**74.0x**) | 0.030 s (17.3x) |
| 200x200 (40,000) | 2.697 -> 0.486 s (5.5x) | 2.259 s | 0.055 s (41.1x) | 0.028 s (80.7x) | 0.012 s (**188.2x**) | 0.037 s (61.1x) |

## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)

| Grid (cells) | Peak OS RSS (`master` -> `devel` 1t) | RSS Change | Peak OS RSS (`devel` 4t) | Peak R Heap (`master` -> `devel` 1t) |
|---|---:|---:|---:|---:|
| 20x20 (400) | 470.0 -> 447.3 MB | -5% | 443.3 MB | 308.2 -> 245.0 MB |
| 50x50 (2,500) | 596.9 -> 450.4 MB | -25% | 473.5 MB | 318.2 -> 260.8 MB |
| 100x100 (10,000) | 915.4 -> 485.6 MB | -47% | 481.6 MB | 340.8 -> 266.6 MB |
| 200x200 (40,000) | 1166.9 -> 561.3 MB | -52% | 519.0 MB | 383.2 -> 322.1 MB |

## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)

| Grid (cells) | `master` | `devel` (1t) | `devel` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `devel` 1t / 4t) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 4.80 s | 1.47 s (3.3x) | **0.54 s (8.8x)** | 1.44e-08 | 1.04e-06 | 1.60e-06 | 535.5 -> 463.9 / 446.5 MB |
| 50x50 (2,500) | 39.67 s | 2.34 s (17.0x) | **0.94 s (42.2x)** | 1.19e-08 | 1.13e-06 | 8.64e-07 | 800.8 -> 502.8 / 506.9 MB |
