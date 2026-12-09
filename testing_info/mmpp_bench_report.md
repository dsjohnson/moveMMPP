# `moveMMPP`: `master` (`54de1bc`) vs `devel` (`73af8e0`) — Benchmark Report

Generated 2026-12-08 17:48 by `testing_info/bench_mmpp_master_vs_devel.R` (runtime 3.4 min; Darwin, arm64, R 4.5.2).

## Setup

- **master:** `54de1bc`
- **devel:** `73af8e0`
- **Model:** 4-period time-varying `lambda ~ 1 + hab1 + period`, static `q_r ~ 1 + hab1`, `q_m ~ hab2`, `log` links, `struc = "mult"`, `norm = TRUE`.
- **Timing & memory:** Median of 3 replicates after warm-up across 3 parameter vectors; each mode executed in an isolated fresh R subprocess (`gc()` peak R heap and `/usr/bin/time -l` peak OS RSS).

## 1. Numerical Agreement (`master` vs `devel`)

| Grid (cells) | Sightings | Max rel diff `-2ll` (`drop = 0`) | Max rel diff `-2ll` (`drop = 1e-8`) | Max rel diff `-2ll` (`grad`, 4t) | Max `|Q_ii diff|` | Max `|UD diff|` |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 176 | 1.22e-11 | 1.22e-11 | 1.22e-11 | 0.00e+00 | 3.56e-17 |
| 50x50 (2,500) | 279 | 2.35e-11 | 2.35e-11 | 2.35e-11 | 0.00e+00 | 1.76e-17 |
| 100x100 (10,000) | 381 | 9.05e-12 | 9.05e-12 | 9.05e-12 | 0.00e+00 | 2.26e-17 |
| 200x200 (40,000) | 379 | 3.98e-11 | 3.98e-11 | 3.98e-11 | 0.00e+00 | — |

## 2. Speed-Up (Data Prep, Likelihood, & 6-Parameter Gradient)

| Grid (cells) | Data prep (`master` -> `devel`) | `master` `-2ll` | `devel` `drop = 0` (1t) | `devel` `drop = 1e-8` (1t) | `devel` `drop = 1e-8` (4t) | `devel` `grad` (4t) |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 0.087 -> 0.286 s (0.3x) | 0.009 s | 0.004 s (2.2x) | 0.006 s (1.5x) | 0.002 s (**4.5x**) | 0.006 s (1.5x) |
| 50x50 (2,500) | 0.199 -> 0.332 s (0.6x) | 0.098 s | 0.020 s (4.9x) | 0.017 s (5.8x) | 0.005 s (**19.6x**) | 0.019 s (5.2x) |
| 100x100 (10,000) | 0.615 -> 0.386 s (1.6x) | 0.532 s | 0.046 s (11.6x) | 0.023 s (23.1x) | 0.009 s (**59.1x**) | 0.031 s (17.2x) |
| 200x200 (40,000) | 2.574 -> 0.808 s (3.2x) | 2.413 s | 0.059 s (40.9x) | 0.030 s (80.4x) | 0.013 s (**185.6x**) | 0.039 s (61.9x) |

## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)

| Grid (cells) | Peak OS RSS (`master` -> `devel` 1t) | RSS Change | Peak OS RSS (`devel` 4t) | Peak R Heap (`master` -> `devel` 1t) |
|---|---:|---:|---:|---:|
| 20x20 (400) | 477.9 -> 441.2 MB | -8% | 436.1 MB | 308.2 -> 313.2 MB |
| 50x50 (2,500) | 632.3 -> 447.1 MB | -29% | 453.5 MB | 318.2 -> 319.3 MB |
| 100x100 (10,000) | 776.6 -> 495.4 MB | -36% | 504.0 MB | 340.8 -> 331.8 MB |
| 200x200 (40,000) | 1153.1 -> 568.3 MB | -51% | 648.7 MB | 383.2 -> 395.9 MB |

## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)

| Grid (cells) | `master` | `devel` (1t) | `devel` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `devel` 1t / 4t) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 4.50 s | 1.44 s (3.1x) | **0.61 s (7.4x)** | 1.44e-08 | 1.04e-06 | 1.60e-06 | 537.2 -> 437.6 / 445.3 MB |
| 50x50 (2,500) | 38.54 s | 2.35 s (16.4x) | **0.95 s (40.6x)** | 1.19e-08 | 1.13e-06 | 8.64e-07 | 841.0 -> 513.9 / 499.8 MB |
