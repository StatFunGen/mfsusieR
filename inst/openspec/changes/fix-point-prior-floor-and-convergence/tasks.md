# Tasks

Branch `dev/pr21-fixes` (from PR #21 head 7dbf9c0). Local only, not pushed.

## 0. Decisions (user, William)

- [x] 0.1 Use this branch with the D7 production setting (user, 2026-12-07).
- [ ] 0.2 Q1 (design D4): stop on a detected cycle with `converged = FALSE`, or keep iterating.
- [x] 0.3 Decided (user, 2026-12-08): after the PR #22 benchmark (E14/E15), combine William's PR #21 + PR #22 with this
  fix in one branch and open one new PR.
  - Start from `dev/pr22-on-fix` and add the `fixed_scale` commits.
  - Set the defaults from the final results.
  - Run the full suite; show the PR text to the user before pushing.
- [ ] 0.4 Reply to William (drafts: `meeting/20261201/pr21_reply_william.md`, `pr21_slack_reply_william_short.md`).

## 1. Implementation (done)

- [x] 1.1 `mfsusie()` arguments `point_prior_update`, `null_floor_mode`, `convergence_state`, with roxygen (4f5a111).
- [x] 1.2 ebnm + clip path in `.opv_ebnm_point`, exact-null canonicalisation (830219b, 4f5a111).
- [x] 1.3 Alpha/PIP convergence state, no stored mu/mu2; cycles not averaged (4f5a111).
- [x] 1.4 Fix `abs(NULL)` in `mf_state_change` for the alpha-only state (4f5a111).
- [x] 1.5 Weighted optimiser: analytic gradient, row dropping, improvement threshold, mass clamp (830219b, 7e7e945).
- [x] 1.6 ELBO check (7e7e945); skip it when `estimate_prior_variance = FALSE` (d20f8df).

## 2. Tests (done)

- [x] 2.1 `tests/testthat/test_prior_floor_convergence.R` (9 blocks): default ignores alpha; default equals ebnm + clip;
  clip keeps the scale and shrinks every BF factor; exact null; pure-slab boundary; ELBO check (two blocks);
  alpha state (cycles, no stored moments); argument validation.
- [x] 2.2 PR #21 tests run in its modes where they test those modes (`test_model_audit`, `test_convergence_method`,
  `test_warm_start`).
- [x] 2.3 Full suite (`lib_dev8t`, job 23820915): error 2 / fail 7 / pass 447 / skip 29. No failure that main lacks.
  The 9 remaining failures are on main too (HMM/TI/smash fsusieR-version tests, 2 susiex-scoring tests).
- [x] 2.4 `inst/audit/matched_reductions.R` reproduces PR #21's CSV (44 cases).

## 3. Validation (done)

- [x] 3.1 Full-size, 12 windows (job 23816394). Permuted 0 false CS (PR #21: 12-16); real windows have the same CS
  counts as main; memory and runtime at main's level.
- [x] 3.2 E11 full-size calibration (job 23817430; 77/84, 7 timed out at 24 h).
  - Permuted: 1/38 windows with a false CS (main 0/38).
  - Semi windows match main.
- [x] 3.3 E13 fast simulation (500 SNPs, 5 scenarios x 30 windows).
  - Floor 0.99: false CS identical to main in all 148 paired windows; one more true effect in 7, never fewer.
  - PR #21: FDR 0.77-0.95.
  - Floor 0.95 unusable for both versions.
- [x] 3.4 Convergence-cost diagnosis (design D4).

## 4. Open

- [x] 4.1 tol sensitivity: fix, floor 0.99, tol 1e-4 / 1e-5 / 1e-6 on the E13 windows (PIP and CS saved per fit;
  `31_tol_sensitivity.R`; outputs in `sim/tol/`). Result on 40 windows with all three tols (S2 15, S3 25; 2026-12-08):
  - tol 1e-4 vs 1e-6: HP CS identical 40/40, max PIP difference 1.0e-3 (median 5.5e-5);
  - tol 1e-6: 30/40 fits do not converge within 50 sweeps, at ~13x the runtime;
  - the tol 1e-4 reruns reproduce E13 (61/61 for CS; sweeps 59/61, the other 2 off by one).
  - Decision: keep tol = 1e-4.
- [ ] 4.1b Confirm 4.1 on S0null / S1 / S1w (bigmem job 24053462, running).
- [ ] 4.2 E13 floor 0.95: 280/300 fits done; the bigmem shards hit their 2-day limit, and the remaining 20 are optional.
- [ ] 4.3 Floors 0.97-0.98 for weak-effect power (optional).
- [ ] 4.4 Implement Q1 if approved; measure the runtime saved on the non-converging windows.
- [x] 4.5 William's PR #22 on E14 (200 SNPs, 5 scenarios x 10 windows): false CS in every window (5.3-7.5 per window,
  FDR 0.65-0.94), peak 6.6-7.0 GB. Per-coefficient noise on top of the fix: 0 false CS, +2 detected effects over 41
  paired windows.
- [x] 4.8 `fixed_scale` on E14, paired with the fix (45 windows): 45 vs 37 of 58 effects detected (never fewer),
  0 false CS, median sweeps 21 vs 6, about 2.3x runtime.
- [x] 4.9 `fixed_scale` on the full-size Fig. 1 windows (job fullfs 24065796, 10/11 windows; chr15 pending).
  - Fails: 1 false CS on permuted chr21 (fix 0); an extra false CS on semi chr7.
  - 3-22x sweeps, 4-20x runtime, 2-4x memory vs the fix.
  - Decision: the default stays clip + ebnm; `fixed_scale` stays an experimental option.
- [x] 4.6 `openspec validate fix-point-prior-floor-and-convergence` passes (OpenSpec 2.3.0, 2026-12-07).
- [ ] 4.7 `openspec archive fix-point-prior-floor-and-convergence` after merge.
