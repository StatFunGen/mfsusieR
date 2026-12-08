# A periodic orbit is not a converged variational fit. In particular, averaging
# only alpha invalidates mu/mu2, fitted values and the learned effect priors.
# Short cycles are diagnosed without mutating the posterior and never count as
# convergence.
#
# convergence_state = "alpha" (default): alpha, PIPs (susieR's pip rule) and the
# residual variances. No SNP-level moments are stored between sweeps.
# convergence_state = "full": also mu, mu2, residual variances, V and the raw
# prior parameters (relative change). This keeps a full copy of mu and mu2
# (L x p x sum(T_m) doubles each) per sweep, and it cannot stop when a slab of
# negligible mass has an unidentified scale or when the prior optimiser returns
# slightly different optima from sweep to sweep (observed on 1,024-bin fits:
# alpha change 7e-6 while raw prior parameters moved 2e-3 every sweep).
mf_convergence_state <- function(model, params) {
  if (!identical(params$convergence_method, "elbo") &&
      identical(params$convergence_state %||% "alpha", "alpha"))
    # sigma2 is identifiable and small (M x T numbers at most); with per-coefficient
    # residual noise it keeps moving after alpha has saturated and changes the
    # Bayes factors, so it is part of the default state.
    return(list(alpha = model$alpha, sigma2 = model$sigma2))
  model[c("alpha", "mu", "mu2", "sigma2", "V", "pi_V", "fitted_g_per_effect", "G_prior",
          "residual_variance_scope")]
}

mf_state_change <- function(current, previous) {
  if (is.null(previous)) return(Inf)
  alpha_change <- max(abs(current$alpha - previous$alpha))
  numeric_state <- function(s) {
    priors <- if (!is.null(s$fitted_g_per_effect)) s$fitted_g_per_effect else
      lapply(s$G_prior, function(gm) lapply(gm, function(gs) gs$fitted_g))
    unlist(c(s[c("mu", "mu2", "sigma2", "V", "pi_V")], list(priors)), use.names=FALSE)
  }
  a <- numeric_state(current); b <- numeric_state(previous)
  # convergence_state = "alpha" keeps only alpha: nothing else to compare.
  if (is.null(a) && is.null(b)) return(alpha_change)
  if (length(a) != length(b) || any(!is.finite(a)) || any(!is.finite(b))) return(Inf)
  change <- max(alpha_change, abs(a-b) / (1 + pmax(abs(a),abs(b))))
  if (identical(current$residual_variance_scope, "per_coefficient")) {
    v <- unlist(current$sigma2, use.names=FALSE)
    old <- unlist(previous$sigma2, use.names=FALSE)
    if (length(v) != length(old)) return(Inf)
    change <- max(change, abs(v-old)/pmax(old,sqrt(.Machine$double.eps)))
  }
  change
}

check_convergence.mf_individual <- function(data, params, model, elbo, iter) {
  state <- mf_convergence_state(model, params)
  history <- model$runtime$mf_state_history %||% list()
  previous <- model$runtime$mf_previous_state
  change <- mf_state_change(state, previous)
  pip <- susieR::susie_get_pip(model, prior_tol=params$prior_tol %||% 1e-9)
  previous_pip <- model$runtime$mf_previous_pip
  if (!is.null(previous_pip)) change <- max(change, abs(pip-previous_pip))
  model$converged <- iter >= 2 && change < params$tol
  model$convergence_reason <- if (model$converged) "parameter_fixed_point" else NULL
  if (identical(params$convergence_method, "elbo")) {
    delta <- elbo[iter+1] - model$runtime$prev_elbo
    model$converged <- model$converged && is.finite(delta) && abs(delta) < params$tol
    model$convergence_reason <- if (model$converged) "elbo_parameter_fixed_point" else NULL
  }
  window <- max(1L, as.integer(params$pip_stall_window %||% 5L))
  model$cycle_detected <- NULL
  compact <- state[setdiff(names(state), c("mu", "mu2"))]
  if (!model$converged && window >= 2L && length(history) >= 2L) {
    for (lag in 2:min(window, length(history))) {
      if (mf_state_change(compact, history[[length(history)-lag+1L]]) < params$tol) {
        model$cycle_detected <- lag
        model$convergence_reason <- paste0("parameter_cycle_", lag)
        break
      }
    }
  }
  model$runtime$parameter_diff <- change
  model$runtime$mf_previous_pip <- pip
  model$runtime$mf_previous_state <- state
  model$runtime$mf_state_history <- tail(c(history, list(compact)), window)
  if (isTRUE(params$mf_track_fit)) {
    model$mf_tracking <- track_ibss_fit.mf_individual(
      data, list(track_fit=TRUE), model, model$mf_tracking %||% list(),
      iter + 1L, elbo)
  }
  if (isTRUE(params$verbose))
    message(sprintf("iter %3d: max parameter/PIP change = %.3g%s", iter, change,
      if (is.null(model$cycle_detected)) "" else paste0("; cycle ",model$cycle_detected," (not converged)")))
  model
}
