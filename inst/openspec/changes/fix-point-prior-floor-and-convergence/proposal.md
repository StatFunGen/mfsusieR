# Restore calibration, memory and runtime of the point-normal prior path after PR #21

## Why

PR #21 (William Denault, head 7dbf9c0, "Correct variational updates and verify
single-modality reductions") makes the IBSS updates exact variational steps.
Its correctness work holds up:
- the full test suite has no new failures;
- the reduction tests pass with fsusieR #45;
- `inst/audit/matched_reductions.R` reproduces exactly.

In the production setting, however, three of its changes make the fit much worse
than main. The setting is `prior_variance_scope = "per_scale_normal"`,
`cross_iter_prior = TRUE`, `ebnm_null_prior_weight = 0.99`, 1,024 bins and
L = 20. Measurements are in `inst/notes/pr21-fdr-memory-runtime.md`.

| Symptom (PR #21 vs main) | Cause (PR #21 change) |
|---|---|
| 12-16 false CS per permuted full window (main 0). 341 false CS in 30 permuted 500-SNP windows (main 2). Simulated FDR 0.77-0.95 (main 0-0.09) | Constrained floor: the slab scale is re-optimised under pi0 >= floor, which widens the slab. This acts together with the alpha-weighted point-prior M step |
| Peak memory up to 97 GB (main <= 41) | Full-state convergence: a full copy of mu and mu2 is kept every sweep |
| No convergence on some windows; 6-50 sweeps (main 2-5) | Full-state convergence compares raw prior parameters. The slab scale of an empty effect is unidentified and moves ~2e-3 every sweep |
| 85-450 min per window (main 5-538); 130-240 min per 500-SNP fit (main 7-30) | Alpha-weighted point-prior fit: `optim` with a numerical gradient over every SNP x position row and 3 starts, 88-97% of the runtime |

Key ablation (same windows, same code apart from the switch):
- the constrained floor gives 8 false CS (alpha weights) or 1 (uniform weights);
- clip gives 0 false CS under both weightings.

PR #21's residual-variance code is unchanged in this change and calibration is
still restored, so the residual variance is not the cause.

## What changes

The changes are already implemented on branch `dev/pr21-fixes` (commits 830219b..d20f8df
on top of 7dbf9c0).

1. **New `mfsusie()` arguments.** Defaults are calibrated; PR #21's behaviour is kept as options.
   - `point_prior_update = c("ebnm", "weighted")`. `"ebnm"` (default) fits the
     point-normal prior by `ebnm` with equal weights over the alpha-thinned SNPs.
     `"weighted"` is PR #21's alpha-weighted M step.
   - `null_floor_mode = c("clip", "constrained")`. `"clip"` (default) fits without
     the floor, then raises pi0 to the floor and keeps the fitted slab scale.
     `"constrained"` is PR #21's behaviour.
   - `convergence_state = c("alpha", "full")`. `"alpha"` (default) uses the
     alpha/PIP change and stores no SNP-level moments. `"full"` is PR #21's
     full-state check. `convergence_method = "elbo"` forces `"full"`.
2. **Cycles.** PR #21's rule stays: a detected cycle is never averaged and never
   counts as convergence.
3. **ELBO stopping.** `convergence_method = "elbo"` with a point prior errors
   unless `point_prior_update = "weighted"` (and `null_floor_mode = "constrained"`
   when a floor is set). The defaults are not M steps of the ELBO. The check is
   skipped when `estimate_prior_variance = FALSE`.
4. **Weighted point-prior fit (`mf_fit_weighted_point_prior`):**
   - analytic gradient;
   - rows with weight < 1e-10 x max are dropped;
   - a new optimum is accepted only if it improves the objective by > 1e-10;
   - the slab mass is kept < 1 - 1e-12 (fixes a 0/0 gradient at mass = 1);
   - a slab mass < 1e-8 is returned as the exact null;
   - a `floor_mode` argument.
5. **Unchanged:** all other PR #21 corrections:
   - outcome-specific centring under missing data;
   - low-count masks;
   - residual-variance initialisation and masked update;
   - BF / moment / KL refresh after the inner M step;
   - exact zero prior weights.

## Impact

- **Results:** default fits move back to main's behaviour for the point-normal
  path. Mixture-prior results (`per_outcome`, `per_scale`) are unchanged from
  PR #21.
- **Validation** (details in the note):
  - test suite: no failure that main does not have;
  - full-size: 12 windows;
  - E11: 77 full-size calibration fits;
  - E13: 750 fits on 500-SNP subsets, 5 scenarios x 30 windows.
- **Cost:** windows that cycle need more sweeps than main. 6/149 E13 fits do not
  converge within 50 sweeps (main 2/149), because main stops on a lag-k cycle by
  averaging alpha. CS, FDR and power are unaffected.
- **Production setting:** `per_scale_normal`, CIP, floor 0.99, the three defaults
  above, `tol = 1e-4`. Floor 0.95 is not usable under either version (FDR
  0.19-0.63, 20-43% non-converged fits).
