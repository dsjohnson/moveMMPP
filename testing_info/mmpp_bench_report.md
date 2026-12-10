# `moveMMPP`: `master` (`54de1bc`) vs `ctmcCore` (`e0e331f`) — Benchmark Report

Generated 2026-12-10 11:55 by `testing_info/bench_mmpp_master_vs_ctmcCore.R` (runtime 3.5 min; Darwin, arm64, R 4.5.2).

## Setup

- **master:** `54de1bc`
- **ctmcCore:** `e0e331f` (linked against ctmcCore 0.1.1)
- **Model:** 4-period time-varying `lambda ~ 1 + hab1 + period`, static `q_r ~ 1 + hab1`, `q_m ~ hab2`, `log` links, `struc = "mult"`, `norm = TRUE`.
- **Timing & memory:** Median of 3 replicates after warm-up across 3 parameter vectors; each mode executed in an isolated fresh R subprocess (`gc()` peak R heap and `/usr/bin/time -l` peak OS RSS).

## 1. Numerical Agreement (`master` vs `ctmcCore`)

| Grid (cells) | Sightings | Max rel diff `-2ll` (`drop = 0`) | Max rel diff `-2ll` (`drop = 1e-8`) | Max rel diff `-2ll` (`grad`, 4t) | Max `|Q_ii diff|` | Max `|UD diff|` |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 176 | 1.40e-11 | 1.40e-11 | 1.40e-11 | 0.00e+00 | 3.56e-17 |
| 50x50 (2,500) | 279 | 2.49e-11 | 2.49e-11 | 2.49e-11 | 0.00e+00 | 1.76e-17 |
| 100x100 (10,000) | 381 | 1.05e-11 | 1.05e-11 | 1.05e-11 | 0.00e+00 | 2.26e-17 |
| 200x200 (40,000) | 379 | 4.18e-11 | 4.18e-11 | 4.18e-11 | 0.00e+00 | — |

## 2. Speed-Up (Data Prep, Likelihood, & 6-Parameter Gradient)

| Grid (cells) | Data prep (`master` -> `ctmcCore`) | `master` `-2ll` | `ctmcCore` `drop = 0` (1t) | `ctmcCore` `drop = 1e-8` (1t) | `ctmcCore` `drop = 1e-8` (4t) | `ctmcCore` `grad` (4t) |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 0.076 -> 0.264 s (0.3x) | 0.009 s | 0.004 s (2.2x) | 0.006 s (1.5x) | 0.002 s (**4.5x**) | 0.005 s (1.8x) |
| 50x50 (2,500) | 0.166 -> 0.309 s (0.5x) | 0.089 s | 0.019 s (4.7x) | 0.016 s (5.6x) | 0.005 s (**17.8x**) | 0.018 s (4.9x) |
| 100x100 (10,000) | 0.553 -> 0.390 s (1.4x) | 0.452 s | 0.047 s (9.6x) | 0.024 s (18.8x) | 0.008 s (**56.5x**) | 0.027 s (16.7x) |
| 200x200 (40,000) | 2.187 -> 0.768 s (2.8x) | 2.025 s | 0.059 s (34.3x) | 0.030 s (67.5x) | 0.013 s (**155.8x**) | 0.037 s (54.7x) |

## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)

| Grid (cells) | Peak OS RSS (`master` -> `ctmcCore` 1t) | RSS Change | Peak OS RSS (`ctmcCore` 4t) | Peak R Heap (`master` -> `ctmcCore` 1t) |
|---|---:|---:|---:|---:|
| 20x20 (400) | 449.5 -> 427.0 MB | -5% | 434.0 MB | 308.2 -> 313.3 MB |
| 50x50 (2,500) | 579.1 -> 452.8 MB | -22% | 459.4 MB | 318.2 -> 319.4 MB |
| 100x100 (10,000) | 660.7 -> 443.0 MB | -33% | 474.3 MB | 340.8 -> 331.8 MB |
| 200x200 (40,000) | 1127.2 -> 569.5 MB | -49% | 640.1 MB | 383.2 -> 395.9 MB |

## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)

| Grid (cells) | `master` | `ctmcCore` (1t) | `ctmcCore` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `ctmcCore` 1t / 4t) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 4.20 s | 1.35 s (3.1x) | **0.58 s (7.2x)** | 1.68e-08 | 1.04e-06 | 1.60e-06 | 557.9 -> 439.5 / 426.7 MB |
| 50x50 (2,500) | 33.84 s | 2.28 s (14.8x) | **0.86 s (39.4x)** | 1.22e-08 | 1.13e-06 | 8.64e-07 | 801.2 -> 500.8 / 481.4 MB |

## 5. Accuracy Against a Tight Reference (first parameter vector, `drop = 0`)

Reference: the same model evaluated at `eq_prec = 1e-12`. Master-vs-ctmcCore agreement (section 1) cannot detect truncation regressions on its own, because master has its own truncation error.

| Grid (cells) | `-2ll` rel err `master` | `-2ll` rel err `ctmcCore` | References agree (rel) | `predict_mmpp` max abs err | Rows (aux) |
|---|---:|---:|---:|---:|---:|
| 20x20 (400) | 7.04e-12 | 2.45e-13 | 7.04e-12 | 4.30e-11 | 442 (28) |
| 50x50 (2,500) | 7.08e-12 | 1.46e-13 | 7.08e-12 | 1.18e-10 | 687 (28) |
| 100x100 (10,000) | 8.27e-12 | 1.70e-13 | 8.27e-12 | 2.07e-11 | 913 (28) |
| 200x200 (40,000) | 2.53e-11 | 3.21e-13 | 2.53e-11 | 5.31e-11 | 900 (28) |

## 6. Invariance, Gradient, and `predict_mmpp` Checks (ctmcCore)

| Grid (cells) | `-2ll` 1t vs 4t | `by_id` sum | Gradient vs FD | Predict 1t vs 4t | Predict joint vs per-individual | Predict `drop` 1e-8 vs 0 | Row sums | Logistic UD closed vs LU | `predict_mmpp` 1t / 4t |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 0.00e+00 | 0.00e+00 | 5.04e-09 | 0.00e+00 | 0.00e+00 | 3.21e-11 | 8.88e-16 | 1.73e-17 | 0.139 / 0.012 s |
| 50x50 (2,500) | 0.00e+00 | 0.00e+00 | 3.03e-09 | 0.00e+00 | 0.00e+00 | 5.08e-11 | 1.11e-15 | 5.96e-18 | 0.223 / 0.042 s |
| 100x100 (10,000) | 0.00e+00 | 0.00e+00 | — | 0.00e+00 | 0.00e+00 | 7.87e-10 | 8.88e-16 | 1.08e-17 | 0.424 / 0.099 s |
| 200x200 (40,000) | 0.00e+00 | 0.00e+00 | — | 0.00e+00 | 0.00e+00 | 1.49e-11 | 8.88e-16 | — | 0.563 / 0.152 s |

## 7. Checks Summary

| Check | Max | Tolerance | Result |
|---|---:|---:|---|
| -2ll master vs ctmcCore, drop = 0 (rel) | 4.18e-11 | 1e-08 | **PASS** |
| -2ll master vs ctmcCore, drop = 1e-8, 4t (rel) | 4.18e-11 | 1e-08 | **PASS** |
| -2ll master vs ctmcCore, grad engine, 4t (rel) | 4.18e-11 | 1e-08 | **PASS** |
| get_Q diagonal master vs ctmcCore (abs) | 0.00e+00 | 1e-10 | **PASS** |
| get_lim_ud master vs ctmcCore (abs) | 3.56e-17 | 1e-10 | **PASS** |
| -2ll ctmcCore error vs eq_prec 1e-12 (rel) | 3.21e-13 | 1e-08 | **PASS** |
| -2ll master error vs eq_prec 1e-12 (rel) | 2.53e-11 | 1e-08 | **PASS** |
| tight references master vs ctmcCore agree (rel) | 2.53e-11 | 1e-09 | **PASS** |
| -2ll 1 vs 4 threads (abs) | 0.00e+00 | 1e-10 | **PASS** |
| -2ll / gradient: sum of by_id = total (abs) | 0.00e+00 | 1e-10 | **PASS** |
| analytic vs finite-difference gradient (rel) | 5.04e-09 | 1e-05 | **PASS** |
| predict_mmpp error vs eq_prec 1e-12 (abs) | 1.18e-10 | 1e-06 | **PASS** |
| predict_mmpp rows sum to 1 (abs) | 1.11e-15 | 1e-10 | **PASS** |
| predict_mmpp 1 vs 4 threads (abs) | 0.00e+00 | 1e-10 | **PASS** |
| predict_mmpp joint vs per-individual (abs) | 0.00e+00 | 1e-10 | **PASS** |
| predict_mmpp drop 1e-8 vs 0 (abs) | 7.87e-10 | 1e-06 | **PASS** |
| get_lim_ud logistic closed vs LU (abs) | 1.73e-17 | 1e-10 | **PASS** |
