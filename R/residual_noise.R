# Public residual_noise names and the older residual_variance_scope interface.
mf_residual_noise_controls <- function(noise, scope, model_init = NULL) {
  scope_for_noise <- c(per_coefficient="per_coefficient", constant="per_outcome",
                       per_scale="per_scale")
  if (!is.null(noise)) noise <- match.arg(noise, names(scope_for_noise))
  if (!is.null(scope)) scope <- match.arg(scope, unname(scope_for_noise))
  if (!is.null(noise) && !is.null(scope) && scope_for_noise[[noise]] != scope)
    stop("residual_noise and residual_variance_scope specify different noise models")
  stored <- NULL
  if (!is.null(model_init)) {
    stored <- model_init$residual_variance_scope
    if (is.null(stored)) {
      # Before coefficient noise was available, legacy fits stored scalars or
      # one vector per scale. Scalar outcomes are equivalent in every mode.
      stored <- if (all(lengths(model_init$sigma2) == 1L)) "per_outcome" else "per_scale"
    }
  }
  if (is.null(noise) && is.null(scope)) scope <- stored %||% "per_coefficient"
  if (is.null(scope)) scope <- scope_for_noise[[noise]]
  if (!is.null(stored) && scope != stored)
    stop("The residual noise model must match model_init; start a new fit to change it")
  list(noise=names(scope_for_noise)[match(scope,scope_for_noise)], scope=scope)
}

mf_validate_residual_variances <- function(sigma2, data, scope) {
  if (!is.list(sigma2) || length(sigma2) != data$M)
    stop("residual_variance must be a list with one entry per outcome")
  lapply(seq_len(data$M), function(m) {
    size <- switch(scope, per_coefficient=data$T_basis[m],
                    per_scale=length(data$scale_index[[m]]), per_outcome=1L)
    v <- sigma2[[m]]
    if (!is.numeric(v) || !length(v) %in% c(1L,size) ||
        any(!is.finite(v)) || any(v<=0))
      stop(sprintf("residual_variance[[%d]] must be positive and finite, with length 1 or %d for '%s'", m,size,scope))
    rep_len(as.numeric(v),size)
  })
}

mf_initial_coefficient_variances <- function(data) {
  lapply(seq_len(data$M), function(m) {
    observed <- data$D[[m]][data$na_idx[[m]], , drop=FALSE]
    pmax(colMeans(observed^2),sqrt(.Machine$double.eps))
  })
}
