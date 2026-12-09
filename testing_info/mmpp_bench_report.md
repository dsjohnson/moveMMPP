# `moveMMPP`: `master` (`54de1bc`) vs `devel` (`6a5b4c8`) — Benchmark Report

Generated 2026-12-08 16:43 by `testing_info/bench_mmpp_master_vs_devel.R` (runtime 3.4 min; Darwin, arm64, R 4.5.2).

## Setup

- **master:** `54de1bc`
- **devel:** `6a5b4c8`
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
| 20x20 (400) | 0.084 -> 0.048 s (1.8x) | 0.009 s | 0.003 s (3.0x) | 0.006 s (1.5x) | 0.002 s (**4.5x**) | 0.005 s (1.8x) |
| 50x50 (2,500) | 0.177 -> 0.099 s (1.8x) | 0.100 s | 0.018 s (5.6x) | 0.016 s (6.2x) | 0.006 s (**16.7x**) | 0.021 s (4.8x) |
| 100x100 (10,000) | 0.635 -> 0.175 s (3.6x) | 0.520 s | 0.044 s (11.8x) | 0.025 s (20.8x) | 0.009 s (**57.8x**) | 0.030 s (17.3x) |
| 200x200 (40,000) | 2.571 -> 0.455 s (5.7x) | 2.165 s | 0.056 s (38.7x) | 0.029 s (74.7x) | 0.015 s (**144.3x**) | 0.039 s (55.5x) |

## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)

| Grid (cells) | Peak OS RSS (`master` -> `devel` 1t) | RSS Change | Peak OS RSS (`devel` 4t) | Peak R Heap (`master` -> `devel` 1t) |
|---|---:|---:|---:|---:|
| 20x20 (400) | 492.2 -> 464.2 MB | -6% | 458.6 MB | 308.2 -> 245.0 MB |
| 50x50 (2,500) | 675.8 -> 482.2 MB | -29% | 492.4 MB | 318.2 -> 260.8 MB |
| 100x100 (10,000) | 897.6 -> 522.6 MB | -42% | 504.8 MB | 340.8 -> 266.6 MB |
| 200x200 (40,000) | 1208.8 -> 512.4 MB | -58% | 611.2 MB | 383.2 -> 322.1 MB |

## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)

| Grid (cells) | `master` | `devel` (1t) | `devel` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `devel` 1t / 4t) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 4.27 s | 1.32 s (3.2x) | **0.63 s (6.8x)** | 1.44e-08 | 1.04e-06 | 1.60e-06 | 547.1 -> 449.0 / 457.1 MB |
| 50x50 (2,500) | 36.84 s | 2.21 s (16.7x) | **0.98 s (37.5x)** | 1.19e-08 | 1.13e-06 | 8.64e-07 | 830.4 -> 516.7 / 513.2 MB |
