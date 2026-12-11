# `moveMMPP`: `master` (`54de1bc`) vs `devel` (`c82149a`) — Benchmark Report

Generated 2026-12-10 16:10 by `testing_info/bench_mmpp_master_vs_devel.R` (runtime 3.7 min; Darwin, arm64, R 4.5.2).

## Setup

- **master:** `54de1bc`
- **devel:** `c82149a` (linked against devel 0.0.1.9000)
- **Model:** 4-period time-varying `lambda ~ 1 + hab1 + period`, static `q_r ~ 1 + hab1`, `q_m ~ hab2`, `log` links, `struc = "mult"`, `norm = TRUE`.
- **Timing & memory:** Median of 3 replicates after warm-up across 3 parameter vectors; each mode executed in an isolated fresh R subprocess (`gc()` peak R heap and `/usr/bin/time -l` peak OS RSS).

## 1. Numerical Agreement (`master` vs `devel`)

| Grid (cells) | Sightings | Max rel diff `-2ll` (`drop = 0`) | Max rel diff `-2ll` (`drop = 1e-8`) | Max rel diff `-2ll` (`grad`, 4t) | Max `|Q_ii diff|` | Max `|UD diff|` |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 176 | 1.40e-11 | 1.40e-11 | 1.40e-11 | 0.00e+00 | 3.56e-17 |
| 50x50 (2,500) | 279 | 2.49e-11 | 2.49e-11 | 2.49e-11 | 0.00e+00 | 1.76e-17 |
| 100x100 (10,000) | 381 | 1.05e-11 | 1.05e-11 | 1.05e-11 | 0.00e+00 | 2.26e-17 |
| 200x200 (40,000) | 379 | 4.18e-11 | 4.18e-11 | 4.18e-11 | 0.00e+00 | — |

## 2. Speed-Up (Data Prep, Likelihood, & 6-Parameter Gradient)

| Grid (cells) | Data prep (`master` -> `devel`) | `master` `-2ll` | `devel` `drop = 0` (1t) | `devel` `drop = 1e-8` (1t) | `devel` `drop = 1e-8` (4t) | `devel` `grad` (4t) |
|---|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 0.079 -> 0.288 s (0.3x) | 0.009 s | 0.003 s (3.0x) | 0.006 s (1.5x) | 0.002 s (**4.5x**) | 0.005 s (1.8x) |
| 50x50 (2,500) | 0.168 -> 0.324 s (0.5x) | 0.094 s | 0.020 s (4.7x) | 0.017 s (5.5x) | 0.005 s (**18.8x**) | 0.018 s (5.2x) |
| 100x100 (10,000) | 0.564 -> 0.393 s (1.4x) | 0.506 s | 0.047 s (10.8x) | 0.024 s (21.1x) | 0.008 s (**63.2x**) | 0.028 s (18.1x) |
| 200x200 (40,000) | 2.402 -> 0.855 s (2.8x) | 2.164 s | 0.060 s (36.1x) | 0.031 s (69.8x) | 0.013 s (**166.5x**) | 0.039 s (55.5x) |

## 3. Peak Memory on Likelihood Evaluation (Isolated Subprocesses)

| Grid (cells) | Peak OS RSS (`master` -> `devel` 1t) | RSS Change | Peak OS RSS (`devel` 4t) | Peak R Heap (`master` -> `devel` 1t) |
|---|---:|---:|---:|---:|
| 20x20 (400) | 475.7 -> 428.1 MB | -10% | 440.0 MB | 308.2 -> 313.5 MB |
| 50x50 (2,500) | 655.5 -> 439.3 MB | -33% | 455.3 MB | 318.2 -> 319.5 MB |
| 100x100 (10,000) | 869.1 -> 524.1 MB | -40% | 496.5 MB | 340.8 -> 331.9 MB |
| 200x200 (40,000) | 1231.6 -> 556.1 MB | -55% | 633.8 MB | 383.2 -> 396.0 MB |

## 4. Full `fit_mmpp()` (Optimization + Hessian/vcov)

| Grid (cells) | `master` | `devel` (1t) | `devel` (4t) | `|logLik diff|` | Max `|par diff|` | Max `|SE diff|` | Peak RSS (`master` -> `devel` 1t / 4t) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 4.36 s | 1.37 s (3.2x) | **0.56 s (7.7x)** | 1.68e-08 | 1.04e-06 | 1.60e-06 | 540.3 -> 423.2 / 456.1 MB |
| 50x50 (2,500) | 37.46 s | 2.31 s (16.2x) | **0.87 s (43.1x)** | 1.22e-08 | 1.13e-06 | 8.64e-07 | 811.0 -> 473.1 / 529.0 MB |

## 5. Accuracy Against a Tight Reference (first parameter vector, `drop = 0`)

Reference: the same model evaluated at `eq_prec = 1e-12`. Master-vs-devel agreement (section 1) cannot detect truncation regressions on its own, because master has its own truncation error.

| Grid (cells) | `-2ll` rel err `master` | `-2ll` rel err `devel` | References agree (rel) | `predict_mmpp` max abs err | Rows (aux) |
|---|---:|---:|---:|---:|---:|
| 20x20 (400) | 7.04e-12 | 2.45e-13 | 7.04e-12 | 4.30e-11 | 442 (28) |
| 50x50 (2,500) | 7.08e-12 | 1.46e-13 | 7.08e-12 | 1.18e-10 | 687 (28) |
| 100x100 (10,000) | 8.27e-12 | 1.70e-13 | 8.27e-12 | 2.07e-11 | 913 (28) |
| 200x200 (40,000) | 2.53e-11 | 3.21e-13 | 2.53e-11 | 5.31e-11 | 900 (28) |

## 6. Invariance, Gradient, and `predict_mmpp` Checks (devel)

| Grid (cells) | `-2ll` 1t vs 4t | `by_id` sum | Gradient vs FD | Predict 1t vs 4t | Predict joint vs per-individual | Predict `drop` 1e-8 vs 0 | Row sums | Logistic UD closed vs LU | `predict_mmpp` 1t / 4t |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20x20 (400) | 0.00e+00 | 0.00e+00 | 5.04e-09 | 0.00e+00 | 0.00e+00 | 3.21e-11 | 8.88e-16 | 1.73e-17 | 0.144 / 0.013 s |
| 50x50 (2,500) | 0.00e+00 | 0.00e+00 | 3.03e-09 | 0.00e+00 | 0.00e+00 | 5.08e-11 | 1.11e-15 | 5.96e-18 | 0.233 / 0.043 s |
| 100x100 (10,000) | 0.00e+00 | 0.00e+00 | — | 0.00e+00 | 0.00e+00 | 7.87e-10 | 8.88e-16 | 1.08e-17 | 0.443 / 0.099 s |
| 200x200 (40,000) | 0.00e+00 | 0.00e+00 | — | 0.00e+00 | 0.00e+00 | 1.49e-11 | 8.88e-16 | — | 0.568 / 0.152 s |

## 7. Checks Summary

| Check | Max | Tolerance | Result |
|---|---:|---:|---|
| -2ll master vs devel, drop = 0 (rel) | 4.18e-11 | 1e-08 | **PASS** |
| -2ll master vs devel, drop = 1e-8, 4t (rel) | 4.18e-11 | 1e-08 | **PASS** |
| -2ll master vs devel, grad engine, 4t (rel) | 4.18e-11 | 1e-08 | **PASS** |
| get_Q diagonal master vs devel (abs) | 0.00e+00 | 1e-10 | **PASS** |
| get_lim_ud master vs devel (abs) | 3.56e-17 | 1e-10 | **PASS** |
| -2ll devel error vs eq_prec 1e-12 (rel) | 3.21e-13 | 1e-08 | **PASS** |
| -2ll master error vs eq_prec 1e-12 (rel) | 2.53e-11 | 1e-08 | **PASS** |
| tight references master vs devel agree (rel) | 2.53e-11 | 1e-09 | **PASS** |
| -2ll 1 vs 4 threads (abs) | 0.00e+00 | 1e-10 | **PASS** |
| -2ll / gradient: sum of by_id = total (abs) | 0.00e+00 | 1e-10 | **PASS** |
| analytic vs finite-difference gradient (rel) | 5.04e-09 | 1e-05 | **PASS** |
| predict_mmpp error vs eq_prec 1e-12 (abs) | 1.18e-10 | 1e-06 | **PASS** |
| predict_mmpp rows sum to 1 (abs) | 1.11e-15 | 1e-10 | **PASS** |
| predict_mmpp 1 vs 4 threads (abs) | 0.00e+00 | 1e-10 | **PASS** |
| predict_mmpp joint vs per-individual (abs) | 0.00e+00 | 1e-10 | **PASS** |
| predict_mmpp drop 1e-8 vs 0 (abs) | 7.87e-10 | 1e-06 | **PASS** |
| get_lim_ud logistic closed vs LU (abs) | 1.73e-17 | 1e-10 | **PASS** |
