# Design

Measurements behind every number here: `inst/notes/pr21-fdr-memory-runtime.md`.

## D1. Point-prior update default is ebnm with equal SNP weights

PR #21 fits each effect's point-normal prior by maximising the alpha-weighted
marginal likelihood (`mf_fit_weighted_point_prior`, `optim` L-BFGS-B, 3 starts,
numerical gradient). This is the exact M step of the per-effect ELBO.

- **Cost.** 88-97% of runtime (Rprof). With alpha weights almost no row can be
  dropped (alpha ~1e-5 for most SNPs), so each evaluation covers every SNP x
  position row.
- **Benefit on our data.** None measurable. With the clip floor, alpha weights give
  0 false CS, the same as equal weights, but are 7-180x slower (500-SNP windows).
- **Decision.** Default `point_prior_update = "ebnm"`: `ebnm_point_normal` on the
  alpha-thinned SNPs with a warm start, as on main. `"weighted"` is kept as an
  option.
- **Weighted-path changes:**
  - analytic gradient (checked against central differences to 1e-8);
  - rows with weight < 1e-10 x max are dropped;
  - a new optimum is accepted only if it improves the objective by > 1e-10;
  - the slab mass is clamped below 1 - 1e-12 (the gradient term (1 - r)/(1 - mass)
    was 0/0 at mass = 1, and L-BFGS-B returned a near-start fit; found by an
    independent review, regression test added).

## D2. Floor default is clip, not constrained

With `ebnm_null_prior_weight = f`:
- `"constrained"` (PR #21) maximises the objective subject to pi0 >= f and
  re-optimises the slab scale. On a normal-means check (n = 20,000, 5% slab, slab
  sd 3, f = 0.99) the scale grows from 2.88 to 4.18.
- `"clip"` fits without the floor, then sets pi0 = max(pi0, f) and keeps the
  fitted scale.

Per coefficient, the SNP Bayes factor factor is `pi0 + (1 - pi0) r_t`. Under
clip every factor moves toward 1, so the floor is a pure shrinkage of the
unconstrained empirical-Bayes fit.

- **Clip is not an M step of any objective.** Its justification is this shrinkage
  property plus permutation calibration, not ELBO monotonicity.
- **Evidence.** Ablation on the same windows:
  - constrained gives 8 false CS (alpha weights) or 1 (uniform weights);
  - clip gives 0 under both.
- **Open point.** The one-step BF effect of the wider slab is small (log factor at
  |x|/s = 5: 5.76 vs 5.44). The false CS most likely come from the iterated
  interaction with the alpha-weighted update. This is shown empirically, not proven.

## D3. Convergence default is alpha/PIP, no stored moments

PR #21 compares alpha, PIP, mu, mu2, sigma2, V and the raw prior parameters
(relative change < tol). Three problems:

1. The slab scale of an effect with slab mass ~0 is unidentified. It moves ~2e-3
   every sweep while alpha has been fixed since sweep 4, so the rule is never met.
2. On the ebnm path the slab scale is re-optimised from scratch each sweep. It moves
   ~0.14%, which moves fitted values 1.1e-4 (relative) per sweep, just above
   tol = 1e-4.
3. A full copy of mu and mu2 (L x p x sum T_m doubles each) is kept every sweep.

**Decision.** Default `convergence_state = "alpha"`: max |d alpha| and max |d PIP|
< tol, as susieR's `convergence_method = "pip"`. Nothing else is stored.

- **Known cost.** It may stop while mu, curves and priors still move slightly.
  Measured on test fits: PIP difference 0, fitted values 7.5e-5 relative.
- **Option.** `"full"` is kept. `convergence_method = "elbo"` forces it.

## D4. Cycles stay non-converged (PR #21 rule kept)

Main averages alpha over a detected lag-k cycle (k <= 5) and declares convergence.
Averaging alpha without mu and mu2 gives an inconsistent posterior, so PR #21
diagnoses cycles but never averages them or counts them as convergence. This
change keeps that rule.

**Consequence (E13, floor 0.99):** 6/149 fits do not stop within 50 sweeps
(main 2/149), and some windows need 10-45 more sweeps.

**Diagnosis:**
- The first 3 sweeps agree with main (max PIP difference 0.006).
- Reverting outcome-specific centring and/or the residual-variance initialisation
  does not restore main's sweep counts.
- On S1w chr21_31424331_s1, main's verbose trace shows that it stopped on
  `alpha_pip_cycle_5` while the lag-1 change was still ~5e-3.

So the extra sweeps are the price of not accepting cycles.

**Open question (Q1).** Should a detected cycle stop the fit with
`converged = FALSE` and reason `parameter_cycle_k`, without averaging? That would
save runtime and keep the flag honest. Not implemented; needs the user and
William.

## D5. ELBO stopping requires exact M steps

The default updates (D1, D2) are not M steps of the ELBO, so the ELBO is not
monotone under them.

- `convergence_method = "elbo"` with a point prior errors unless
  `point_prior_update = "weighted"`, plus `null_floor_mode = "constrained"` when a
  floor is set.
- With `estimate_prior_variance = FALSE` no prior update runs and the check does
  not apply. Without this exception the `per_scale_normal` degeneracy bit-match
  tests 7a.3, 7b.2, 7b.3 and 7d failed.

## D6. Everything else from PR #21 is kept

Kept unchanged:
- outcome-specific centring of X under missing rows (`mf_design`);
- low-count masks in likelihoods and the residual-variance update;
- per-outcome scalar residual-variance initialisation;
- BF / moment / KL refresh after the inner M step;
- exact zero prior weights;
- removal of partial rows.

Checks:
- `inst/audit/matched_reductions.R` on this branch gives the same per-column
  maximum differences as PR #21's `matched_validation.csv` (44 cases; alpha/PIP
  2.93e-7, sigma2 1.25e-9, KL 2.27e-6).
- With `point_prior_update = "weighted"`, `null_floor_mode = "constrained"` and
  `convergence_state = "full"` this branch reproduces PR #21. On test fits: max PIP
  difference 5e-7 to 7e-6, identical sweep counts. It is not bit-exact because of
  the D1 optimiser changes.

## D7. Production setting

Settings:
- `prior_variance_scope = "per_scale_normal"`;
- `cross_iter_prior = TRUE`;
- `ebnm_null_prior_weight = 0.99`;
- `point_prior_update = "ebnm"`, `null_floor_mode = "clip"`, `convergence_state = "alpha"`;
- `convergence_method = "pip"`, `tol = 1e-4`;
- L = 20, 1,024 bins, `wavelet_qnorm = TRUE`, `small_sample_correction = FALSE`;
- MAF >= 0.05;
- high-purity CS: purity >= 0.8.

Why floor 0.99 and not 0.95 (E13, 500 SNPs):
- at 0.95, main and the fix both have FDR 0.19-0.63, about 0.5 false CS per null
  window, and 20-43% of fits do not converge;
- at 0.99, FDR is <= 0.09 and null windows have <= 2 false CS in 30.

Known limit: power for a weak shared effect (S1w) is ~0.45 at 0.99. Floors
0.97-0.98 are untested.

Why tol 1e-4 (tasks 4.1; 40 E13 windows, S2 and S3, with tol 1e-4 / 1e-5 / 1e-6):
- tightening to 1e-6 changes no HP CS, false-CS count or detection, and moves PIPs by at most 1.0e-3;
- tol 1e-6 is reached by only 10/40 fits within 50 sweeps (the diffuse empty effects keep moving by ~1e-5 per sweep),
  at ~13x the runtime.
So 1e-4 does not stop too early, and a stricter tol only adds runtime. Confirmation on S0null / S1 / S1w is running.

## D8. Candidate principled floor: `point_prior_update = "fixed_scale"` (commit 4314c83)

Goal: an update that is an exact M step (so the ELBO is monotone) and in which the slab cannot widen to compensate
for the floor.

1. **ECM alone does not achieve this.** Alternating pi0 and the slab sd under pi0 >= floor converges to the constrained
   optimum, the same point as `"constrained"`, so the slab widens again.
2. **Fix the slab sd as a hyperparameter instead.** It is held at the initial prior of each (outcome, scale): the ebnm
   fit to the lead SNP's marginal effects, made before the IBSS loop.
3. **Each effect updates only the slab mass,** by the exact alpha-weighted M step under the floor:
   - the objective sum_j w_j log((1 - m) N(x_j; 0, s_j^2) + m N(x_j; 0, s_j^2 + sd^2)) is concave in m;
   - so the constrained optimum is the unconstrained one clipped at 1 - floor (bounded Brent search, no `optim` over
     sd).
4. **Status:**
   - tests: helper equals a brute-force grid optimum, the floor caps the mass, sd unchanged; full fits recover the
     signal with a non-decreasing ELBO;
   - ELBO stopping is allowed with it;
   - `per_scale_normal` only;
   - benchmark on the E14 grid (200 SNPs, 5 scenarios x 10 windows, floor 0.99) running.
5. **Open:** the slab sd no longer adapts per effect, which may cost power for effects whose size differs from the lead
   SNP's.

## D9. Combined with PR #22; residual noise default is "constant"

PR #22 (83dba32) adds `residual_noise = "per_coefficient"` as the default. This change is applied on top of PR #22
(branch `combined/pr21-pr22-fix`) and keeps that noise model as an option. The default is `"constant"`, one residual
variance per outcome.

1. **Convergence state.** Under `"per_coefficient"` the residual variances keep moving after alpha settles, so the
   alpha convergence state also compares `sigma2` (9ef5fca). Without it, ELBO and PIP stopping disagreed by about 20%
   in lbf on the test fixture.
2. **Evidence for "constant"** (E13, 500 SNPs, floor 0.99; interim, 2026-12-08 20:20):
   - `"per_coefficient"` with this fix, on 121 paired fits: 9 false high-purity CS vs 5 with one variance per outcome
     (more in 4 fits, fewer in 0); 1 more / 2 fewer true effects detected.
   - `"constant"` (1108530), on 67 paired fits: identical to the fix on PR #21 in every fit (false CS, detected
     effects, sweeps).
   - PR #22 as submitted: 1,292 false CS on the same 121 fits.
3. **Status:** full 150-fit runs and 11 full-size windows for 1108530 are in progress. Final numbers:
   `inst/notes/pr21-fdr-memory-runtime.md`.
