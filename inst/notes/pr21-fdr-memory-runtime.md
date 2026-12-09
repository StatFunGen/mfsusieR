# PR #21: FDR, memory and runtime measurements

Evidence for OpenSpec change `fix-point-prior-floor-and-convergence`. Full running log, with every experiment, job
id and script:
`multfsusie-paper/code/2_multfsusie_model/mfsusieR/script_analysis_data/fdr_explore/pr21_fixes.md`.

## Setting

| | |
|---|---|
| prior | `prior_variance_scope = "per_scale_normal"` |
| CIP | `cross_iter_prior = TRUE` |
| floor | `ebnm_null_prior_weight = 0.99` unless stated |
| model | L = 20, 1,024 bins, `wavelet_qnorm = TRUE`, `small_sample_correction = FALSE`, `tol = 1e-4` |
| data | multiome windows, n = 229, MAF >= 0.05 |
| CS rule | high-purity CS = purity >= 0.8; false = contains no causal SNP; every CS in a permuted window is false |

Libraries:
- main = d09d034;
- PR #21 = 7dbf9c0;
- fix = `dev/pr21-fixes`.

## 1. PR #21 vs main, full windows (all SNPs)

hp / false / sweeps / min / GB:

| Window | main | PR #21 | fix |
|---|---|---|---|
| perm chr20_36152378 | 0/0 / 3 / 5 / 2.7 | 13/13 / 10 / 103 / 24.7 | 0/0 / 3 / 5 / 2.6 |
| perm chr21_13980169 | 0/0 / 3 / 15 / 9.0 | 16/16 / 17 / 235 / 94.9 | 0/0 / 3 / 17 / 8.2 |
| perm chr7_127708926 | 0/0 / 2 / 6 / 4.4 | 13/13 / 50 (not conv) / 251 / 45.3 | 0/0 / 2 / 6 / 4.2 |
| perm chr8_101875335 | 0/0 / 2 / 10 / 4.5 | 12/12 / 35 / 450 / 51.9 | 0/0 / 2 / 11 / 4.7 |
| semi chr3_38024593_s1 | 2/0 / 3 / 5 / 4.5 | 8/6 / 23 / 382 / 39.5 | 2/0 / 3 / 12 / 4.9 |
| semi chr7_127708926_s1 | 2/0 / 3 / 5 / 4.3 | 15/13 / 37 / 217 / 45.3 | 2/0 / 3 / 8 / 4.1 |
| semi chr8_101875335_s1 | 2/0 / 4 / 9 / 4.8 | 11/9 / 8 / 212 / 54.6 | 2/0 / 5 / 15 / 4.9 |
| semi chr8_125596293_s1 | 1/1 / 5 / 154 / 13.4 | 19/19 / 6 / 149 / 68.0 | 1/1 / 4 / 55 / 7.6 |
| real chr15_34101456 | 2 / 3 / 538 / 40.7 | 19 / 9 / 219 / 97.5 | 2 / 3 / 553 / 35.8 |
| real chr1_54578872 | 1 / 3 / 265 / 31.8 | 14 / 14 / 376 / 83.4 | 1 / 3 / 249 / 30.7 |
| real chr21_13980169 | 0 / 3 / 24 / 8.2 | 20 / 10 / 85 / 94.3 | 0 / 4 / 56 / 9.8 |
| real chr8_101875335 | 0 / 3 / 15 / 4.6 | - | 0 / 3 / 27 / 4.8 |

## 2. Ablation (semi chr7_127708926_s1, 502 SNPs, floor 0.99)

| Config | HP CS | false | converged | sweeps | min | GB |
|---|---|---|---|---|---|---|
| main | 2 | 0 | yes | 4 | 3.0 | 1.3 |
| alpha weights + constrained (PR #21) | 10 | 8 | no | 50 | 135.6 | 10.4 |
| uniform weights + constrained | 3 | 1 | yes | 10 | 55.6 | 5.8 |
| alpha weights + clip | 2 | 0 | no (full state) | 50 | 515.1 | 3.1 |
| uniform weights + clip | 2 | 0 | no (full state) | 50 | 128.8 | 3.2 |

- Clip removes the false CS under both weightings.
- The full-state rule never stops: on a 202-SNP run the raw prior parameters change 2.1e-3 every sweep from sweep 9
  to 25, while alpha changes 6.7e-6.
- Rprof: 88-97% of time in `mf_fit_weighted_point_prior` -> `stats::optim`.

## 3. Normal-means check of the floor

n = 20,000, 5% slab with sd 3.
- Without a floor: mass 0.050, scale 2.88.
- Floor 0.99, clip: mass 0.01, scale 2.88.
- Floor 0.99, constrained: mass 0.01, scale 4.18.

## 4. E11 full-size calibration (floor 0.99, 77/84 fits; 7 slowest windows timed out at 24 h)

| | fix | main |
|---|---|---|
| permuted: windows with a false CS | 1/38 | 0/38 |
| semi: false CS | 1 | 1 (same window) |
| semi: A / B found | 0.923 / 0.231 | 0.923 / 0.205 |
| converged | 75/77 | 77/77 |

The one permuted false CS is in chr4_123306008. The same window has 1 false CS under both main and fix in the E13
S1w scenario.

## 5. E13 simulation (500 SNPs per window, 30 windows per scenario)

Scenarios (E12 caches):
- S0null: X rows permuted;
- S1: one shared effect, beta 0.12;
- S1w: the same, beta 0.08;
- S2: one single-cell-type effect, beta 0.15;
- S3: two shared effects and one single-cell-type effect.

Cells: false CS / HP CS, then power.

| Scenario | main 0.99 | fix 0.99 | PR #21 0.99 | main 0.95 | fix 0.95 |
|---|---|---|---|---|---|
| S0null | 2 / 2 | 2 / 2 | 341 / 341 | 13 / 13 (21 win) | 9 / 9 (17 win) |
| S1 | 1 / 29, 0.93 | 1 / 30, 0.97 | 311 / 340, 0.97 | 27 / 56, 0.97 | 21 / 46, 0.96 |
| S1w | 1 / 14, 0.43 | 1 / 15, 0.48 | 323 / 341, 0.60 | 22 / 35, 0.62 | 19 / 32, 0.62 |
| S2 | 2 / 23, 0.72 | 2 / 25, 0.77 | 272 / 301, 0.97 | 14 / 31, 0.63 | 10 / 29, 0.76 |
| S3 | 0 / 82, 0.91 | 0 / 85, 0.94 | 282 / 367, 0.94 | 21 / 99, 0.90 | 16 / 85, 0.92 |
| median min (S1) | 13 | 9 | 173 | 172 | 668 |

- **Floor 0.99, 148 windows paired:** the false-CS count is identical in every window. The fix finds one more true
  effect in 7 windows and never fewer.
- **Floor 0.95 (both versions):** 20-43% of fits do not converge within 50 sweeps.
- **Floor 0.99 convergence:** 6/149 fix fits and 2/149 main fits do not converge.

## 6. Why the fix sometimes needs more sweeps

- **First sweeps agree.** S1w chr21_31424331_s1, sweeps 1-3: same effects, same sigma2, max PIP difference 0.006.
- **Ablation on 6 windows** (sweeps):

  | Window | main | fix | global X design | main's residual-variance init | both |
  |---|---|---|---|---|---|
  | S0null chr7_22115152 | 6 | 17 | 11 | 15 | 18 |
  | S1w chr21_31424331 | 4 | 21 | 12 | 32 | 10 |
  | S2 chr13_78102494 | 5 | 21 | 7 | 6 | 8 |
  | S2 chr2_39668753 | 9 | 50* | 50* | 50* | 50* |
  | S3 chr21_31424331 | 34 | 50* | 50 | 47 | 50* |

  \* not converged in 50 sweeps.

- **Main's verbose trace on S1w chr21_31424331_s1:** the lag-1 change stays ~5e-3. Main stops at sweep 9 with
  `alpha_pip_cycle_5` (alpha averaged over the cycle).
- **Conclusion.** The extra sweeps come from not accepting cycles as convergence, a PR #21 rule this change keeps.
  CS are identical across all variants.

## 7. tol sensitivity of the fix (2026-12-08)

Fix defaults, floor 0.99, E13 windows (500 SNPs). 40 windows have tol 1e-4, 1e-5 and 1e-6 (S2 15, S3 25; the S0null,
S1 and S1w runs are still going). Script `31_tol_sensitivity.R`.

| tol | fits | converged | median sweeps | median min | vs tol 1e-6: HP CS identical | vs tol 1e-6: max PIP diff |
|---|---|---|---|---|---|---|
| 1e-4 | 61 | 60 | 4 | 7.1 | 40/40 | median 5.5e-5, max 1.0e-3 |
| 1e-5 | 46 | 35 | 9 | 18.0 | 40/40 | median 2.6e-5, max 8.7e-4 |
| 1e-6 | 40 | 10 | 50 | 92.7 | reference | - |

- Tightening tol changes no HP CS, false-CS count or detection.
- Most fits cannot reach 1e-6 within 50 sweeps.
- The tol 1e-4 reruns reproduce E13: CS 61/61; sweeps 59/61, the other 2 off by one sweep.
