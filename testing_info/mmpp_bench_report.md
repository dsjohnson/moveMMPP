# `moveMMPP`: `master` (`54de1bc`) vs `devel` (`f4e4bb4`) — Benchmark Report

Generated 2026-12-09 19:02 by `testing_info/bench_mmpp_master_vs_devel.R` (runtime 3.4 min; Darwin, arm64, R 4.5.2).

## Setup

- **master:** `54de1bc`
- **devel:** `f4e4bb4`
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
| 20x20 (400) | 0.091 -> 0.277 s (0.3x) | 0.010 s | 0.003 s (3.3x) | 0.006 s (1.7x) | 0.002 s (**5.0x**) | 0.006 s (1.7x) |
| 50x50 (2,500) | 0.178 -> 0.318 s (0.6x) | 0.094 s | 0.018 s (5.2x) | 0.016 s (5.9x) | 0.005 s (**18.8x**) | 0.016 s (5.9x) |
| 100x100 (10,000) | 0.657 -> 0.379 s (1.7x) | 0.527 s | 0.044 s (12.0x) | 0.022 s (24.0x) | 0.007 s (**75.3x**) | 0.026 s (20.3x) |
| 200x200 (40,000) | 2.682 -> 0.837 s (3.2x) | 2.237 s | 0.055 s (40.7x) | 0.032 s (69.9x) | 0.014 s (**159.8x**) | 0.040 s (55.9x) |

## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)

| Grid (cells) | Peak OS RSS (`master` -> `devel` 1t) | RSS Change | Peak OS RSS (`devel` 4t) | Peak R Heap (`master` -> `devel` 1t) |
|---|---:|---:|---:|---:|
| 20x20 (400) | 474.8 -> 437.1 MB | -8% | 431.3 MB | 308.2 -> 313.2 MB |
| 50x50 (2,500) | 584.0 -> 445.4 MB | -24% | 432.5 MB | 318.2 -> 319.4 MB |
| 100x100 (10,000) | 800.5 -> 475.7 MB | -41% | 463.9 MB | 340.8 -> 331.8 MB |
| 200x200 (40,000) | 1153.5 -> 651.1 MB | -44% | 672.7 MB | 383.2 -> 395.9 MB |

## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)

| Grid (cells) | `master` | `devel` (1t) | `devel` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `devel` 1t / 4t) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 4.38 s | 1.31 s (3.3x) | **0.56 s (7.8x)** | 1.44e-08 | 1.04e-06 | 1.60e-06 | 546.0 -> 444.2 / 433.8 MB |
| 50x50 (2,500) | 37.82 s | 2.21 s (17.1x) | **0.81 s (46.6x)** | 1.19e-08 | 1.13e-06 | 8.64e-07 | 828.3 -> 519.8 / 504.8 MB |
