# `mfsusie()` is multi-outcome functional regression using susieR's IBSS workhorse:
#   1. construct the `mf_individual` data class (wavelet decomposition,
#      X centering / scaling, prior init);
#   2. assemble the `params` list expected by `susie_workhorse`;
#   3. call `susie_workhorse(data, params)`, which dispatches
#      every per-effect / per-iteration step to the `.mf_individual` /
#      `.mfsusie` S3 methods registered by `.onLoad`;
#   4. return the resulting `mfsusie` fit.
#
# The wavelet-specific work happens at step 1 (data prep) and step 4
# (post-processors, separate API). 

#' Multi-functional, multi-outcome SuSiE
#'
#' Fit the multi-functional, multi-outcome Sum of Single Effects
#' (mfSuSiE) regression model. Each outcome `m` carries a per-sample
#' functional response `Y_m` of length `T_m`; `T_m` may differ across
#' outcomes, and either `T_m = 1` (univariate response) or `T_m > 1`
#' (functional response on a regular grid) is supported; for the latter
#' mfsusieR runs a per-outcome wavelet decomposition, then dispatches into susieR's
#' IBSS workhorse with mfsusieR-specific S3 methods that handle the
#' per-(scale, outcome) mixture-of-normals prior and residual
#' variance.
#'
#' @param X numeric matrix `n x p` of covariates (e.g., genotype dosages).
#' @param Y list of length `M`; each element a numeric matrix `n x T_m`
#'   (or a length-n vector when `T_m = 1`).
#' @param pos optional list of length `M`; each element a numeric vector
#'   of length `T_m` recording the sampling positions for that
#'   outcome. Defaults to `seq_len(T_m)` per outcome.
#' @param L integer, maximum number of single effects to fit.
#'   Default `20`. With the default `L_greedy = 5`, the IBSS
#'   workhorse grows the effect count from 5 toward this cap in
#'   steps of 5 until the fit saturates (`min(lbf) <
#'   greedy_lbf_cutoff`); set `L_greedy = NULL` to fit the full
#'   `L` effects in one round.
#' @param prior_variance_grid optional length-K vector of mixture
#'   variances for the scale-mixture-of-normals prior. When `NULL`,
#'   the data-driven path
#'   (`compute_marginal_bhat_shat` + `ash`) selects the
#'   grid per outcome.
#' @param prior_variance_scope one of `"per_outcome"` (default),
#'   `"per_scale"`, `"per_scale_normal"`, or `"per_scale_laplace"`.
#'   Controls the mixture-weight layout and the M-step solver.
#'   `"per_outcome"` collapses across scales (one weight vector per
#'   outcome) and fits the K+1-component scale-mixture-of-normals
#'   prior with `mixsqp`; this is the default because it is
#'   roughly `S_m`-fold cheaper per IBSS iter (M mixsqp calls per
#'   iter instead of M*S_m). `"per_scale"` keeps a separate K+1
#'   weight vector per (outcome, scale), still fit with `mixsqp`.
#'   `"per_scale_normal"` and `"per_scale_laplace"` switch the
#'   per-(outcome, scale) prior to a 2-component point-* spike-
#'   and-slab fit by `ebnm::ebnm_point_normal()` or
#'   `ebnm::ebnm_point_laplace()` respectively; they are the
#'   right choice when each wavelet scale has a single
#'   characteristic effect-size scale and the K+1-component
#'   mixsqp fit is under-determined on coarse scales.
#' @param null_prior_init numeric in `[0, 1]`, initial `pi[null]`
#'   for the scale-mixture prior on `b_l` at IBSS iter 1. The
#'   EM M-step overwrites it within a few iterations. Default
#'   `0`.
#' @param cross_outcome_prior optional object that controls how the
#'   per-outcome log-Bayes factors are combined into the joint
#'   log-Bayes factor used by the SER step. Each IBSS effect first
#'   computes a length-`p` log-BF per outcome `m` (one entry per
#'   variable, summed over wavelet positions); these are then
#'   reduced to a single length-`p` joint log-BF before the
#'   posterior `alpha` is taken as a softmax over variables.
#'   Defaults to outcome independence
#'   (`cross_outcome_prior_independent()`), under which the joint
#'   log-BF is the elementwise sum of the per-outcome log-BFs;
#'   equivalently, the joint BF is the product of per-outcome BFs.
#'   The argument is an extension point for non-independence
#'   combiners (e.g. modality-covariance priors) registered as S3
#'   methods on `combine_outcome_lbfs`; only the independence
#'   combiner is shipped, so most users leave this `NULL`.
#' @param prior_weights optional length-p numeric vector, the
#'   variable-selection prior. Defaults to uniform `1/p`.
#' @param residual_variance optional list of length `M`, initial
#'   residual variances. Each entry may be a positive scalar (broadcast
#'   within that outcome) or a vector matching the selected noise model.
#'   Coefficient noise initializes from the mean squared transformed response
#'   over observed samples. Set `estimate_residual_variance = FALSE` to hold
#'   these variances fixed.
#' @param residual_noise `"constant"` (default), `"per_coefficient"`, or
#'   `"per_scale"`. Estimate one variance per outcome, an independent variance
#'   per wavelet coefficient, or a variance per wavelet scale within each
#'   outcome. `"constant"` is the default because, in permutation and
#'   simulation checks with the point-normal prior, `"per_coefficient"` gave
#'   no power gain and slightly more false credible sets.
#'   Coefficient estimates use posterior expected squared residuals divided
#'   by the number of observed samples, with a floor of
#'   `sqrt(.Machine$double.eps)`. Correlations between transformed coefficients
#'   are not estimated. Masked coefficients retain their initial variances.
#'   A warm start inherits its original noise model when both noise controls
#'   are omitted; changing it requires a new fit.
#' @param residual_variance_scope Compatibility alias for `residual_noise`:
#'   `"per_outcome"` corresponds to `"constant"`; `"per_scale"` and
#'   `"per_coefficient"` have the same names in both interfaces. Default NULL
#'   uses `residual_noise`. Supplying conflicting controls is an error.
#' @param standardize logical, scale `X` columns to unit variance.
#' @param standardize_Y logical, scale each response-position column
#'   before the wavelet transform. Default TRUE preserves the historical
#'   behavior. For a scalar response in original units, use FALSE. For a
#'   functional response in original units, also set wavelet_standardize
#'   to FALSE. Centering is retained.
#' @param mixture_weights optional probabilities for the components
#'   `c(0, prior_variance_grid)`; must sum to one. Applies to per_outcome
#'   and per_scale normal mixtures. Overrides null_prior_init. Set
#'   estimate_prior_variance to FALSE to hold this ash prior fixed.
#' @param intercept logical, center `X` columns to mean zero.
#' @param max_iter integer, maximum IBSS iterations. Default `50`.
#' @param tol numeric, ELBO change tolerance for convergence.
#' @param coverage numeric in (0, 1), credible-set coverage.
#' @param min_abs_corr numeric, minimum variable-to-variable correlation
#'   inside a credible set (CS purity threshold).
#' @param L_greedy integer or `NULL`. When non-`NULL` (default `5`),
#'   run susieR's greedy outer loop, growing the effect count from
#'   `L_greedy` up to `L` in linear steps until the fit saturates
#'   (`min(lbf) < greedy_lbf_cutoff`). Set `NULL` to fit the full
#'   `L` effects in one round.
#' @param greedy_lbf_cutoff numeric saturation threshold for the
#'   greedy outer loop. Default 0.1.
#' @param estimate_prior_variance logical. When `TRUE` (default),
#'   run the per-effect empirical-Bayes update of the mixture
#'   weights `pi_V[[m]]` per (outcome, scale) using the `mixsqp`
#'   solver. When `FALSE`, hold the prior fixed at the initial
#'   `prior_variance_grid` / `null_prior_init`; useful when
#'   collapsing `mfsusie()` to `susieR::susie()` for sanity
#'   checks.
#' @param convergence_method one of `"pip"` (default) or
#'   `"elbo"`. `"pip"` stops on the state selected by
#'   `convergence_state`; `"elbo"` additionally requires a small absolute
#'   change in the penalized objective and always uses the full state.
#'   Periodic cycles are diagnosed without modifying the posterior and
#'   never count as convergence. The pip mode does not compute an ELBO.
#' @param convergence_state one of `"alpha"` (default) or `"full"`.
#'   `"alpha"` requires small changes in alpha, PIPs (susieR's pip rule)
#'   and the residual variances, and stores no SNP-level moments between
#'   sweeps. `"full"` additionally requires small relative changes in mu,
#'   mu2 and the raw prior parameters; it keeps a copy of every
#'   SNP-level moment (memory of order L x p x sum(T_m) per sweep) and can
#'   fail to stop when a slab with negligible mass has an unidentified
#'   scale or the prior optimiser returns slightly different optima.
#' @param point_prior_update one of `"ebnm"` (default), `"weighted"` or
#'   `"fixed_scale"`,
#'   for `per_scale_normal` / `per_scale_laplace` priors. `"ebnm"` fits the
#'   point prior of each (outcome, scale) by `ebnm` on the effect's
#'   marginal estimates of the alpha-thinned SNPs with equal weights.
#'   `"weighted"` maximizes the alpha-weighted normal-means likelihood
#'   (the exact M step of the per-effect objective); it is slower and,
#'   in 1,024-bin multi-outcome fits, prone to fitting the noise of the
#'   SNP an effect selects.
#'   `"fixed_scale"` holds each slab sd at its initial value (the prior
#'   fitted to the lead SNP's marginal effects before the IBSS loop) and
#'   updates only the slab mass by the exact alpha-weighted M step under
#'   the floor (`per_scale_normal` only). With the slab sd fixed, the floor
#'   cannot be offset by a wider slab, and the update is an M step of the
#'   variational objective, so ELBO stopping is allowed.
#'   Experimental: on full-size windows it needed 3-22 times the sweeps of
#'   `"ebnm"` and gave occasional extra false credible sets, so `"ebnm"`
#'   remains the default.
#' @param null_floor_mode one of `"clip"` (default) or `"constrained"`,
#'   how `ebnm_null_prior_weight` is applied. `"clip"` fits the point
#'   prior without the floor, then raises the null weight to the floor
#'   keeping the slab scale, so each coefficient's Bayes factor moves
#'   toward 1 (shrinkage of the unconstrained fit; not an M step of any
#'   objective). `"constrained"` re-optimizes the slab scale subject to the
#'   floor (with `point_prior_update = "ebnm"` this uses the package's own
#'   equal-weight optimizer instead of ebnm).
#' @param pip_stall_window integer, maximum lag for short-cycle
#'   diagnostics. Default `5`. This does not permit early stopping on a cycle.
#' @param estimate_residual_variance logical. When `TRUE`
#'   (default), update `sigma2` per IBSS iteration via
#'   `update_variance_components`. When `FALSE`, hold `sigma2`
#'   at the initial value across iterations; useful for
#'   sensitivity analysis.
#' @param verbose logical, default `TRUE`.
#' @param track_fit logical, retain a per-iteration tracking list on
#'   the fit. Default `FALSE`.
#' @param max_padded_log2 integer, log2 cap on the post-remap grid
#'   length per outcome. Default 10.
#' @param wavelet_basis_order integer; selects the wavelet basis
#'   member within `wavelet_family`. For Daubechies families this
#'   equals the number of vanishing moments (higher = smoother,
#'   longer-support filter). Forwarded to `wavethresh::wd`'s
#'   `filter.number`; see also `filter.select`. Default `10`.
#' @param wavelet_family character; selects the wavelet family.
#'   Forwarded to `wavethresh::wd`'s `family`. Default
#'   `"DaubLeAsymm"` (Daubechies least-asymmetric, a.k.a. Symmlet).
#' @param wavelet_magnitude_cutoff non-negative numeric. After
#'   the wavelet decomposition, each wavelet column `t` of the
#'   response has its median absolute value `median(|Y_wd[, t]|)`
#'   compared against this cutoff; columns at or below are zeroed
#'   in the data and treated as `Bhat = 0`, `Shat = 1` at every
#'   IBSS iteration. Useful for sparse-coverage assays where
#'   high-frequency wavelet coefficients are dominated by zeros.
#'   Default `0`; only columns with a strictly-zero absolute-value
#'   median are masked.
#' @param wavelet_qnorm logical. When `TRUE`, applies a
#'   column-wise rank-based normal quantile transform to the
#'   wavelet-domain response before the IBSS loop. Useful for
#'   non-Gaussian wavelet coefficients arising from heavy-tailed
#'   assays. Default `FALSE`.
#' @param wavelet_standardize logical. When `TRUE`, centers and
#'   scales each packed wavelet coefficient column before the IBSS
#'   loop, after the position-space DWT and before optional
#'   `wavelet_qnorm`. This mirrors the established functional
#'   fine-mapping preprocessing while preserving invertible
#'   coefficient back-transforms. Default `TRUE`.
#' @param control_mixsqp optional named list of `mixsqp` control
#'   arguments forwarded to the per-(outcome, scale) M-step.
#' @param mixture_null_weight non-negative numeric or `NULL`,
#'   ratio of null-pseudo-weight to data weight in the mixsqp
#'   M-step. Regularizes the EB mixture prior toward null. `0`
#'   is unregularized MLE. The penalized objective adds
#'   `mixture_null_weight * log(pi_0)` for each effect/outcome/prior
#'   group, without scaling by the number of outcomes. For fSuSiE,
#'   the corresponding setting is `nullweight = 1 + mixture_null_weight`.
#'   `NULL` resolves to `0.05`. Ignored on `prior_variance_scope \in
#'   {"per_scale_normal", "per_scale_laplace"}` (the spike
#'   weight `pi_0` is fit by ebnm); a non-`NULL` value passed
#'   on those paths emits a warning.
#' @param alpha_thin_eps numeric, threshold below which a
#'   variable's per-effect posterior `alpha[l, j]` is dropped
#'   from the M-step input. Applies to every M-step solver
#'   (`mixsqp` for `per_outcome` / `per_scale`, `ebnm` for
#'   `per_scale_normal` / `per_scale_laplace`). Set to `0` to
#'   use every variable. Default `5e-5`.
#' @param small_sample_correction logical. When `TRUE`, replaces
#'   the per-variable Wakefield Normal marginal Bayes factor in
#'   the SER step with a Johnson 2005 scaled Student-t marginal
#'   with `df = n - 1` degrees of freedom. Useful for small
#'   sample sizes where the Wakefield approximation
#'   under-propagates residual-variance uncertainty into the
#'   per-variable BF, inflating PIPs at null variants. The
#'   correction acts on variable selection probabilities only;
#'   posterior moments given inclusion are unchanged. Default
#'   `FALSE`.
#' @param cross_iter_prior logical. When `TRUE` (default), the fitted
#'   mixture weights `pi` for each effect `l` are stored after each
#'   SER step and reloaded as the starting point for the same effect
#'   in the next outer IBSS iteration (per-effect warm-start of the
#'   prior). When `FALSE`, each effect overwrites one shared working
#'   prior, which is inherited by the next effect. This legacy update
#'   is not a pooled empirical-Bayes M-step across effects and can cycle.
#'   It cannot be used with ELBO convergence. Use `TRUE` for the
#'   per-effect model described by the manuscript.
#' @param max_inner_em_steps integer, number of M-step + alpha-update
#'   sweeps run inside the post-loglik prior hook per (effect,
#'   outer iter), in addition to the first M-step. Thus zero means
#'   one M-step per effect per sweep. All prior families refresh the
#'   posterior moments and KL after the last M-step.
#' @param model_init optional `mfsusie` fit object from a prior
#'   call. When supplied, the IBSS loop is seeded from the
#'   supplied `alpha`, `mu`, `mu2`, `KL`, `lbf`, `V`, `pi_V`,
#'   `sigma2`, `fitted`, and `intercept` rather than the cold-
#'   start zero state. The supplied fit must have the same `L`
#'   as the requested `L`; otherwise the call errors. Useful
#'   for resuming a long-running fit after a per-call iteration
#'   budget. Default `NULL` (cold start).
#' @param attach_smoothing_inputs logical. When `TRUE` (default),
#'   the fit carries `Y_grid` (post-remap position-space Y) and
#'   `X_eff` (per-effect alpha-weighted aggregate of X) so that
#'   `mf_post_smooth(fit)` runs without re-passing the data.
#'   Complete storage also retains the processed design X_smoothing
#'   for exact residual predictions. Compact storage instead retains
#'   per-effect training predictions, with O(n * L * sum(T_m)) storage.
#'   Set `FALSE` to drop these and call
#'   `mf_post_smooth(fit, X = X, Y = Y, ...)` instead; useful
#'   when sharing fits where the per-individual data should
#'   not travel with the fit.
#' @param save_mu_method one of `"complete"` (default),
#'   `"aggregated"`, or `"lead"`. Controls the storage shape
#'   of the per-effect posterior moments `fit$mu` and `fit$mu2`
#'   after the IBSS loop finishes.
#'
#'   `"complete"` keeps the full `p x T_basis[m]` per-(effect,
#'   outcome) moments; this is the only mode that supports
#'   `model_init` warm-starts, `predict.mfsusie(newx)`, and the
#'   per-variant lfsr toggle in plots.
#'
#'   `"aggregated"` replaces each `p x T` matrix by the
#'   alpha-weighted 1 x T summary
#'   `mu[[l]][[m]] = sum_j alpha[l, j] * mu_full[l, j, ]` (and
#'   the analogous second-moment summary). Storage shrinks by
#'   roughly factor `p` for the moments, excluding cached training
#'   predictions when attach_smoothing_inputs is TRUE. The post-fit consumers `coef.mfsusie`,
#'   `mf_post_smooth`, `summary`, `print`, and the alpha-aggregated
#'   plot views are numerically equivalent to `"complete"`. To
#'   keep `coef` lossless on the raw-X scale, the fit also
#'   carries `coef_wavelet[[l]][[m]] = sum_j alpha[l, j] *
#'   mu_full[l, j, ] / csd_X[j]` as a separate 1 x T summary.
#'
#'   `"lead"` keeps only the lead variable per effect:
#'   `mu[[l]][[m]] = mu_full[l, j*, ]` where
#'   `j* = which.max(alpha[l, ])`, plus `fit$top_index[l] = j*`.
#'   This is a cheap single-variable coefficient summary, biased
#'   toward the lead. `coef.mfsusie` and `mf_post_smooth` work but
#'   are not the alpha-weighted posterior mean; document accordingly.
#'
#'   Both 1D modes (`"aggregated"`, `"lead"`) error on
#'   `predict.mfsusie(newx)`, the plot per-variant lfsr toggle,
#'   and `model_init`. Use `mf_thin()` to thin a complete fit
#'   after the fact while keeping the original for warm-starts.
#'
#' @return A list of class `c("mfsusie", "susie")` carrying:
#' \describe{
#'   \item{`alpha`}{`L x p` posterior inclusion probabilities.}
#'   \item{`mu`, `mu2`}{`list[L]` of `list[M]` of `p x T_basis[m]`
#'     matrices: per-effect, per-outcome posterior mean and second
#'     moment in the wavelet domain.}
#'   \item{`pi_V`}{`list[M]` of `S_m x K` mixture-weight matrices.}
#'   \item{`G_prior`}{`list[M]` of `list[S_m]` ash-shaped prior
#'     records (mutated by the IBSS loop).}
#'   \item{`sigma2`}{`list[M]`. By default (`residual_noise = "constant"`),
#'     element m is a scalar. Under `"per_coefficient"` it is a
#'     length-`T_basis[m]` vector in packed wavelet order, and under
#'     `"per_scale"` a length-`S_m` vector. Scalar outcomes have one variance in all modes.}
#'   \item{`residual_noise`, `residual_variance_scope`}{The selected noise model
#'     and its compatibility name.}
#'   \item{`elbo`}{numeric vector of ELBO values per iteration.}
#'   \item{`niter`, `converged`}{IBSS termination metadata.}
#'   \item{`pip`}{length-p posterior inclusion probabilities.}
#'   \item{`sets`}{credible sets via `susie_get_cs`.}
#'   \item{`fitted`}{`list[M]` of running per-outcome fits in the
#'     wavelet domain. Used by `model_init` to warm-start a
#'     follow-up call.}
#'   \item{`Y_grid`}{`list[M]`, the post-remap position-space
#'     response on the padded grid. Attached when
#'     `attach_smoothing_inputs = TRUE` (default).}
#'   \item{`X_eff`}{`list[L]` of per-effect alpha-weighted X
#'     aggregates. Attached when `attach_smoothing_inputs = TRUE`.}
#'   \item{`lbf_variable_outcome`}{`L x p x M` array of per-(effect, variant,
#'     outcome) log Bayes factors. Parallels `lbf_variable` (which is
#'     `L x p`, the joint composite summed across scales and outcomes);
#'     `lbf_variable_outcome` keeps the M axis intact. Always attached;
#'     consumed by `susie_post_outcome_configuration(fit, by = "outcome")`.}
#' }
#'
#' @references
#' Manuscript: methods/online_method.tex (mfsusieR algorithm).
#' @export
mfsusie <- function(X, Y,
                    pos                       = NULL,
                    L                         = 20,
                    prior_variance_grid       = NULL,
                    prior_variance_scope      = c("per_outcome",
                                                  "per_scale",
                                                  "per_scale_normal",
                                                  "per_scale_laplace"),
                    null_prior_init           = 0,
                    cross_outcome_prior       = NULL,
                    prior_weights             = NULL,
                    residual_variance         = NULL,
                    residual_variance_scope   = NULL,
                    standardize               = TRUE,
                    intercept                 = TRUE,
                    max_iter                  = 50,
                    tol                       = 1e-4,
                    coverage                  = 0.95,
                    min_abs_corr              = 0.5,
                    L_greedy                  = 5,
                    greedy_lbf_cutoff          = 0.1,
                    estimate_prior_variance   = TRUE,
                    convergence_method        = c("pip", "elbo"),
                    convergence_state         = c("alpha", "full"),
                    pip_stall_window          = 5L,
                    estimate_residual_variance = TRUE,
                    verbose                   = TRUE,
                    track_fit                 = FALSE,
                    max_padded_log2           = 10,
                    wavelet_basis_order       = 10,
                    wavelet_family            = "DaubLeAsymm",
                    wavelet_magnitude_cutoff  = 0,
                    wavelet_standardize       = TRUE,
                    wavelet_qnorm             = FALSE,
                    control_mixsqp            = NULL,
                    mixture_null_weight               = NULL,
                    alpha_thin_eps            = 5e-5,
                    model_init                = NULL,
                    small_sample_correction   = FALSE,
                    cross_iter_prior          = TRUE,
                    max_inner_em_steps            = 5L,
                    min_bins_per_ebnm_group   = 1L,
                    ebnm_null_prior_weight    = NULL,
                    point_prior_update        = c("ebnm", "weighted", "fixed_scale"),
                    null_floor_mode           = c("clip", "constrained"),
                    cs_min_lead_pip           = 0,
                    attach_smoothing_inputs   = TRUE,
                    save_mu_method            = c("complete",
                                                  "aggregated",
                                                  "lead"),
                    standardize_Y             = TRUE,
                    mixture_weights           = NULL,
                    residual_noise            = c("constant", "per_coefficient", "per_scale")) {
  if (!is.logical(small_sample_correction) ||
      length(small_sample_correction) != 1L ||
      is.na(small_sample_correction)) {
    stop("`small_sample_correction` must be `TRUE` or `FALSE`.")
  }
  prior_variance_scope    <- match.arg(prior_variance_scope)
  if (!is.logical(standardize_Y) || length(standardize_Y) != 1L || is.na(standardize_Y))
    stop("standardize_Y must be TRUE or FALSE")
  noise_controls <- mf_residual_noise_controls(
    if (missing(residual_noise)) NULL else match.arg(residual_noise),
    residual_variance_scope, model_init)
  residual_noise <- noise_controls$noise
  residual_variance_scope <- noise_controls$scope
  save_mu_method          <- match.arg(save_mu_method)

  # Reject thinned fits as model_init: the IBSS warm-start needs the
  # full p x T_basis[m] mu / mu2, and 1D modes have already discarded
  # the per-variant axis. The error references the storage mode of
  # the supplied fit, not the new call's requested mode.
  if (!is.null(model_init)) {
    init_mode <- attr(model_init, "save_mu_method") %||% "complete"
    if (init_mode != "complete") {
      stop_save_mu_method_combo("model_init", init_mode)
    }
  }

  if (!is.null(mixture_null_weight) &&
      prior_variance_scope %in% c("per_scale_normal",
                                  "per_scale_laplace")) {
    warning_message(sprintf(
      "`mixture_null_weight` is ignored when `prior_variance_scope = \"%s\"`; the spike weight `pi_0` is fit from data by ebnm.",
      prior_variance_scope), style = "hint")
  }
  convergence_method      <- match.arg(convergence_method)
  convergence_state       <- match.arg(convergence_state)
  if (convergence_method == "elbo") convergence_state <- "full"
  point_prior_update      <- match.arg(point_prior_update)
  null_floor_mode         <- match.arg(null_floor_mode)
  # The ELBO is monotone only under an exact (constrained) M step. The ebnm
  # update (equal SNP weights) and the clip floor are not M steps of the
  # per-effect objective, so ELBO-based stopping is not meaningful with them.
  # With estimate_prior_variance = FALSE the prior is never updated, so the
  # update rule is irrelevant and the guard does not apply.
  if (convergence_method == "elbo" && isTRUE(estimate_prior_variance) &&
      prior_variance_scope %in% c("per_scale_normal", "per_scale_laplace") &&
      point_prior_update != "fixed_scale" &&
      (point_prior_update != "weighted" ||
       (!is.null(ebnm_null_prior_weight) && ebnm_null_prior_weight > 0 &&
        null_floor_mode != "constrained")))
    stop("convergence_method = 'elbo' with a point prior requires ",
         "point_prior_update = 'fixed_scale', or 'weighted' with ",
         "null_floor_mode = 'constrained' when ebnm_null_prior_weight is set ",
         "(the default updates are not M steps of the variational objective). ",
         "Use convergence_method = 'pip'.")
  if (point_prior_update == "fixed_scale" && prior_variance_scope == "per_scale_laplace")
    stop("point_prior_update = 'fixed_scale' supports per_scale_normal only.")
  if (!is.null(mixture_null_weight) &&
      (!is.numeric(mixture_null_weight) || length(mixture_null_weight) != 1L ||
       !is.finite(mixture_null_weight) || mixture_null_weight < 0))
    stop("mixture_null_weight must be NULL or a finite non-negative number")
  if (!is.null(prior_weights)) {
    if (!is.numeric(prior_weights) || length(prior_weights) != ncol(X) ||
        any(!is.finite(prior_weights)) || any(prior_weights < 0) ||
        !is.finite(sum(prior_weights)) || sum(prior_weights) <= 0)
      stop("`prior_weights` must have one finite nonnegative weight per SNP and a positive sum.")
    prior_weights <- prior_weights / sum(prior_weights)
  }
  if (!is.null(ebnm_null_prior_weight)) {
    if (!is.numeric(ebnm_null_prior_weight) || length(ebnm_null_prior_weight) != 1L ||
        !is.finite(ebnm_null_prior_weight) || ebnm_null_prior_weight < 0 ||
        ebnm_null_prior_weight > 1)
      stop("`ebnm_null_prior_weight` must be NULL or a finite number in [0, 1].")
    if (!prior_variance_scope %in% c("per_scale_normal", "per_scale_laplace"))
      stop("`ebnm_null_prior_weight` requires a per_scale_normal or per_scale_laplace prior.")
  }
  if (convergence_method == "elbo" && (!isTRUE(cross_iter_prior) || small_sample_correction))
    stop("ELBO convergence requires cross_iter_prior = TRUE and small_sample_correction = FALSE.")

  # The wavelet basis needs at least 4 sampled positions per curve.
  # 1 position routes to the scalar (degenerate) path; 2 or 3
  # positions sit in a no-man's-land that fits per-position
  # scalars without smoothing benefit.
  ncol_Y <- vapply(Y,
    function(Ym) if (is.matrix(Ym)) ncol(Ym) else length(Ym),
    integer(1))
  short_Y <- which(ncol_Y > 1L & ncol_Y <= 3L)
  if (length(short_Y) > 0L) {
    detail <- paste(sprintf("Y[[%d]] has %d columns",
                            short_Y, ncol_Y[short_Y]),
                    collapse = "; ")
    warning_message(sprintf(
      "%s. Each Y[[m]] is a response matrix with one column per sampled position; the wavelet basis needs at least 4 columns to add power. Either collapse the response to a single column (treat it as a scalar phenotype) or measure more positions before calling mfsusie().",
      detail), style = "hint")
  }

  # 1. Construct the data class.
  data <- create_mf_individual(
    X                        = X,
    Y                        = Y,
    pos                      = pos,
    max_padded_log2          = max_padded_log2,
    wavelet_basis_order      = wavelet_basis_order,
    wavelet_family           = wavelet_family,
    standardize              = standardize,
    intercept                = intercept,
    wavelet_magnitude_cutoff = wavelet_magnitude_cutoff,
    wavelet_standardize      = wavelet_standardize,
    standardize_Y            = standardize_Y,
    wavelet_qnorm            = wavelet_qnorm,
    verbose                  = verbose
  )

  # 2. Build the prior (scale-mixture-of-normals + cross-outcome
  #    combiner). The G_prior carried on the fit is mutated per
  #    effect by `optimize_prior_variance.mf_individual`.
  prior <- mf_prior_scale_mixture(
    data,
    prior_variance_grid     = prior_variance_grid,
    prior_variance_scope    = prior_variance_scope,
    null_prior_init         = null_prior_init,
    mixture_weights        = mixture_weights,
    min_bins_per_ebnm_group = as.integer(min_bins_per_ebnm_group)
  )
  # Make the first E step feasible too; this also canonicalizes pure-slab
  # and pure-null ebnm records before later constrained weighted updates.
  if (prior_variance_scope %in% c("per_scale_normal", "per_scale_laplace")) {
    for (m in seq_along(prior$G_prior)) {
      for (s in seq_along(prior$G_prior[[m]])) {
        g <- mf_constrain_point_prior(prior$G_prior[[m]][[s]]$fitted_g,
                                      ebnm_null_prior_weight %||% 0)
        prior$G_prior[[m]][[s]]$fitted_g <- g
        prior$pi[[m]][s, ] <- g$pi
      }
    }
  }

  # 3. Assemble params for `susie_workhorse`.
  params <- list(
    L                          = L,
    prior_weights              = prior_weights,
    prior                      = prior,
    cross_outcome_prior        = cross_outcome_prior,
    residual_variance          = residual_variance,
    residual_variance_scope    = residual_variance_scope,
    residual_noise             = residual_noise,
    estimate_residual_variance = isTRUE(estimate_residual_variance),
    estimate_prior_variance    = isTRUE(estimate_prior_variance),
    estimate_prior_method      = "EM",  # placeholder; placement is via post_loglik_prior_hook.mf_individual
    convergence_method         = convergence_method,
    convergence_state          = convergence_state,
    point_prior_update         = point_prior_update,
    null_floor_mode            = null_floor_mode,
    pip_stall_window           = pip_stall_window,
    check_null_threshold       = 0,
    prior_tol                  = 1e-9,
    max_iter                   = max_iter,
    tol                        = tol,
    coverage                   = coverage,
    min_abs_corr               = min_abs_corr,
    n_purity                   = 100,
    intercept                  = intercept,
    standardize                = standardize,
    # Collect snapshots through our convergence hook. The backbone finalizer
    # makes an additional scalar-only sigma2 snapshot, which cannot accept a
    # single outcome containing a coefficient variance vector.
    track_fit                  = FALSE,
    mf_track_fit               = isTRUE(track_fit),
    verbose                    = verbose,
    mixture_null_weight        = mixture_null_weight,
    alpha_thin_eps             = alpha_thin_eps,
    control_mixsqp             = control_mixsqp,
    L_greedy                   = L_greedy,
    greedy_lbf_cutoff                    = greedy_lbf_cutoff,
    refine                     = FALSE,
    unmappable_effects         = "none",
    # susieR's `get_objective.default` short-circuits on `params$use_NIG`
    # before reaching the standard ELBO branch; we don't use the
    # NIG / shrinkage prior in mfsusieR, so wire it explicitly to FALSE
    # rather than leaving it NULL (NULL would trip an `&& nrow(...) == 1`
    # short-circuit when use_NIG is undefined).
    use_NIG                    = FALSE,
    residual_variance_lowerbound = if (residual_noise == "per_coefficient") sqrt(.Machine$double.eps) else 0,
    residual_variance_upperbound = Inf,
    model_init                 = model_init,
    small_sample_correction    = small_sample_correction,
    small_sample_df            = if (small_sample_correction) data$n - 1L
                                 else NULL,
    cross_iter_prior           = isTRUE(cross_iter_prior),
    max_inner_em_steps         = as.integer(max_inner_em_steps),
    ebnm_null_prior_weight     = ebnm_null_prior_weight
  )

  # 4. Run the susieR workhorse. All per-effect and per-iteration
  #    work dispatches to the .mf_individual / .mfsusie S3 methods
  #    registered by `.onLoad`.
  fit <- susie_workhorse(data, params)
  if (isTRUE(track_fit)) {
    fit$trace <- track_ibss_fit.mf_individual(
      data, list(track_fit=TRUE), fit, fit$mf_tracking %||% list(),
      fit$niter + 1L, fit$elbo)
    fit$trace <- make_susie_track_history(fit)
    fit$mf_tracking <- NULL
  }

  # Fix 3: filter CS whose lead-SNP PIP falls below cs_min_lead_pip.
  # Targets spurious extra CS formed by null effects in per_scale_normal
  # where alpha is diffuse and no single SNP is well-supported.
  if (cs_min_lead_pip > 0 && !is.null(fit$sets$cs) && length(fit$sets$cs) > 0L) {
    pip  <- fit$pip
    keep <- vapply(fit$sets$cs,
                   function(s) max(pip[s]) >= cs_min_lead_pip,
                   logical(1L))
    if (!all(keep)) {
      # Subset every field aligned with `cs`. The names (`L<effect>`)
      # and `cs_index` carry the effect index, so they are kept, not
      # renumbered by list position.
      fit$sets$cs <- fit$sets$cs[keep]
      if (!is.null(fit$sets$purity) && nrow(fit$sets$purity) == length(keep))
        fit$sets$purity <- fit$sets$purity[keep, , drop = FALSE]
      for (f in c("cs_index", "coverage")) {
        if (length(fit$sets[[f]]) == length(keep))
          fit$sets[[f]] <- fit$sets[[f]][keep]
      }
    }
  }

  # Preserve every computed objective; do not hide an initial decrease.

  # 5. Attach the smoothing inputs unless the caller opted out.
  #    `Y_grid[[m]]` is the post-remap, position-space Y on the
  #    padded n x T_basis[m] grid (raw, no centring or scaling).
  #    `X_eff[[l]]` is the alpha-weighted aggregate raw-X column
  #    `X_raw %*% alpha[l, ]` and serves as the per-effect
  #    regression predictor for `mf_post_smooth()`.
  if (attach_smoothing_inputs) {
    fit$X_smoothing <- data$X
    fit$Y_grid <- vector("list", data$M)
    for (m in seq_len(data$M)) {
      fit$Y_grid[[m]] <- data$Y[[m]]
    }
    # Use the post-greedy effect count from the fit; in the
    # L-greedy outer loop the workhorse may return fewer effects
    # than the requested `L`.
    L_eff <- nrow(fit$alpha)
    fit$X_eff <- vector("list", L_eff)
    for (l in seq_len(L_eff)) {
      # data$X is centered + standardized; multiply by data$csd
      # (X_scale) to get the raw-X column equivalent of the
      # alpha-weighted aggregate.
      fit$X_eff[[l]] <- as.numeric(
        data$X %*% (fit$alpha[l, ] * data$csd))
    }
  }

  # 6. Stash the wavelet pipeline metadata + X scaling on the fit so
  #    `predict.mfsusie`, `coef.mfsusie`, `fitted.mfsusie` can
  #    project posterior coefficients back to the original Y scale
  #    without the user passing `data` again.
  fit$dwt_meta <- list(
    M               = data$M,
    pos             = data$pos,
    T_basis        = data$T_basis,
    scale_index     = data$scale_index,
    csd           = data$csd,
    X_center        = data$wavelet_meta$X_center,
    X_center_by_outcome = data$wavelet_meta$X_center_by_outcome,
    X_scale         = data$wavelet_meta$X_scale,
    column_center   = data$wavelet_meta$column_center,
    column_scale    = data$wavelet_meta$column_scale,
    wavelet_center  = data$wavelet_meta$wavelet_center,
    wavelet_scale   = data$wavelet_meta$wavelet_scale,
    wavelet_filter  = data$wavelet_meta$filter_number,
    wavelet_family  = data$wavelet_meta$family,
    outcome_names   = names(data$D) %||% names(Y)
  )

  # 7. Apply save_mu_method storage policy. Default "complete" leaves
  #    fit unchanged. Non-complete modes shrink mu/mu2 by factor p
  #    and disable predict(newx), per-variant lfsr, and model_init.
  if (attach_smoothing_inputs && save_mu_method != "complete") {
    # Compact SNP moments cannot recover E[X_j b_j]. Retain the smaller
    # training-prediction representation before discarding those moments.
    fit$smoothing_fitted_wavelet <- lapply(seq_len(nrow(fit$alpha)), function(l)
      lapply(seq_len(data$M), function(m)
        mf_design(data,m) %*% (fit$alpha[l,] * fit$mu[[l]][[m]])))
    fit$X_smoothing <- NULL
  }
  fit <- mf_apply_save_mu_method(fit, save_mu_method)

  fit
}

# ---------------------------------------------------------------
# Single-outcome wrapper. Canonicalises (Y, X, pos) into
# (X, list(Y), list(pos)) and forwards to `mfsusie()`. No numerics.

#' Single-outcome functional SuSiE
#'
#' Convenience wrapper around `mfsusie()` for the single-outcome
#' case (`M = 1`). The response `Y` may be scalar (`T = 1`,
#' susieR-degenerate path) or functional (`T > 1`, wavelet-basis
#' path). Internally `fsusie(Y, X, pos, ...)` is equivalent to
#' `mfsusie(X, list(Y), list(pos), ...)`.
#'
#' Multi-outcome-only arguments (e.g. `cross_outcome_prior`) are
#' rejected with an explicit error to keep the wrapper honest about
#' its `M = 1` scope.
#'
#' @param Y numeric matrix `n x T` of functional responses on a
#'   regular position grid (or numeric vector for `T = 1`).
#' @param X numeric matrix `n x p` of covariates.
#' @param pos optional numeric vector of length `T` recording
#'   sampling positions. Defaults to `seq_len(ncol(Y))`.
#' @param ... forwarded to `mfsusie()`. See `?mfsusie` for the full
#'   parameter set; arguments that only make sense in the
#'   multi-outcome case (currently just `cross_outcome_prior`)
#'   error out.
#'
#' @return a list of class `c("mfsusie", "susie")`. See `?mfsusie`
#'   for the documented field set.
#' @export
fsusie <- function(Y, X, pos = NULL, ...) {
  args <- list(...)

  # Reject arguments that only make sense for M >= 2.
  forbidden_mv <- c("cross_outcome_prior")
  bad <- intersect(names(args), forbidden_mv)
  if (length(bad) > 0L) {
    stop(sprintf(
      "`fsusie()` is the single-outcome wrapper. The following arguments are only meaningful for multi-outcome fits and SHALL not be passed here: %s. Use `mfsusie()` directly.",
      paste(bad, collapse = ", ")))
  }

  if (!is.matrix(Y)) {
    if (is.numeric(Y)) Y <- matrix(Y, ncol = 1)
    else stop("`Y` must be a numeric matrix or numeric vector.")
  }

  pos_arg <- if (is.null(pos)) NULL else list(pos)
  do.call(mfsusie, c(list(X = X, Y = list(Y), pos = pos_arg), args))
}
