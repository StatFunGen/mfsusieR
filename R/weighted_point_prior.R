# Weighted normal-means M step for the point-normal / point-Laplace paths.
# The observations are alternative SNP-specific estimates, not independent
# draws with equal weight: manuscript eq. 65 weights every row by alpha_j.

mf_point_prior_parameters <- function(g) {
  scale <- if (inherits(g, "laplacemix")) g$scale else g$sd
  nonnull <- which(scale > 0)
  list(mass = min(1, max(0, sum(g$pi[nonnull]))),
       scale = if (length(nonnull)) scale[nonnull[1L]] else 0)
}

mf_point_prior <- function(mass, scale, laplace = FALSE) {
  if (laplace) structure(list(pi=c(1-mass,mass), mean=c(0,0), scale=c(0,scale)),
                         class="laplacemix", row.names=c(1L,2L))
  else ashr::normalmix(c(1 - mass, mass), c(0, 0), c(0, scale))
}

mf_constrain_point_prior <- function(g, null_floor = 0) {
  pars <- mf_point_prior_parameters(g)
  mf_point_prior(min(pars$mass, 1 - null_floor), pars$scale,
                 inherits(g, "laplacemix"))
}

mf_fit_weighted_point_prior <- function(x, s, weights, g_init,
                                         null_floor = 0) {
  stopifnot(length(x) == length(s), length(x) == length(weights),
            all(is.finite(x)), all(is.finite(s)), all(s > 0),
            all(is.finite(weights)), all(weights >= 0),
            length(null_floor) == 1L, is.finite(null_floor),
            null_floor >= 0, null_floor <= 1)
  laplace <- inherits(g_init, "laplacemix")
  initial <- mf_constrain_point_prior(g_init, null_floor)
  if (!any(weights > 0) || null_floor == 1) return(initial)
  keep <- weights > 0
  x <- x[keep]; s <- s[keep]; weights <- weights[keep]
  # Normalizing weights leaves the optimizer unchanged and avoids scaling
  # the numerical stopping criterion with the number of wavelet positions.
  weights <- weights / sum(weights)
  old <- mf_point_prior_parameters(initial)
  log_null <- stats::dnorm(x, 0, s, log = TRUE)
  log_alt <- function(scale) {
    if (laplace) vloglik_point_laplace(x=x, s=s, w=1, a=1/scale, mu=0)
    else stats::dnorm(x, 0, sqrt(s^2 + scale^2), log=TRUE)
  }
  objective <- function(par) {
    # The optimizer can stray a rounding unit beyond an active bound.
    mass <- min(1 - null_floor, max(0, par[1]))
    alt <- log_alt(exp(par[2]))
    a <- log1p(-mass) + log_null
    b <- log(mass) + alt
    mx <- pmax(a, b)
    -sum(weights * (mx + log(exp(a-mx) + exp(b-mx))))
  }
  # The all-null model is an explicit boundary candidate. Multiple starts
  # and retaining the feasible previous prior make this a generalized EM
  # step: the weighted objective cannot decrease. No global-optimum claim
  # is made for the joint slab-scale / mixing-weight problem.
  best_value <- -sum(weights * log_null)
  best <- mf_point_prior(0, 0, laplace)
  upper_mass <- 1 - null_floor
  moment_scale <- sqrt(max(sum(weights * (x^2-s^2)), 0) /
                         if (laplace) 2 else 1)
  lower <- log(min(s) * 1e-4)
  upper <- log(max(abs(x), s, old$scale) * 10)
  starts <- unique(pmax(c(old$scale, moment_scale, stats::median(s)), exp(lower)))
  if (old$mass > 0 && old$scale > 0) {
    value <- objective(c(old$mass, log(old$scale)))
    if (is.finite(value) && value <= best_value) {
      best <- initial; best_value <- value
    }
  }
  for (scale in starts) {
    mass <- min(upper_mass, max(old$mass, .1))
    opt <- tryCatch(stats::optim(c(mass, log(scale)), objective,
      method="L-BFGS-B", lower=c(min(1e-12, upper_mass), lower),
      upper=c(upper_mass, upper), control=list(maxit=100, factr=1e7)),
      error=function(e) NULL)
    # A failed start cannot invalidate the feasible previous/null candidate.
    if (is.null(opt)) next
    if (is.finite(opt$value) && opt$value < best_value) {
      best_value <- opt$value
      best <- mf_point_prior(min(upper_mass,max(0,opt$par[1])), exp(opt$par[2]), laplace)
    }
  }
  best
}
