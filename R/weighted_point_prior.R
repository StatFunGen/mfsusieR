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
                                         null_floor = 0,
                                         floor_mode = c("constrained", "clip")) {
  floor_mode <- match.arg(floor_mode)
  stopifnot(length(x) == length(s), length(x) == length(weights),
            all(is.finite(x)), all(is.finite(s)), all(s > 0),
            all(is.finite(weights)), all(weights >= 0),
            length(null_floor) == 1L, is.finite(null_floor),
            null_floor >= 0, null_floor <= 1)
  laplace <- inherits(g_init, "laplacemix")
  # floor_mode = "clip": fit without the floor, then raise pi0 to the floor
  # keeping the fitted slab scale (pre-PR behaviour of the ebnm path).
  if (floor_mode == "clip" && null_floor > 0 && null_floor < 1) {
    g0 <- mf_fit_weighted_point_prior(x, s, weights, g_init, null_floor = 0)
    return(mf_constrain_point_prior(g0, null_floor))
  }
  initial <- mf_constrain_point_prior(g_init, null_floor)
  if (!any(weights > 0) || null_floor == 1) return(initial)
  # Rows with negligible weight do not change the weighted objective; with
  # alpha weights most SNPs carry ~0 mass, so dropping them is a large saving.
  keep <- weights > max(weights) * 1e-10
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
    mass <- min(1 - null_floor, 1 - 1e-12, max(0, par[1]))
    alt <- log_alt(exp(par[2]))
    a <- log1p(-mass) + log_null
    b <- log(mass) + alt
    mx <- pmax(a, b)
    -sum(weights * (mx + log(exp(a-mx) + exp(b-mx))))
  }
  # Analytic gradient (point-normal only): r = P(slab | x),
  # d/dmass = sum w [r/mass - (1-r)/(1-mass)],
  # d/dlog(scale) = sum w r scale^2 (x^2/v^2 - 1/v), v = s^2 + scale^2.
  s2 <- s^2; x2 <- x^2
  gradient <- if (laplace) NULL else function(par) {
    mass <- min(1 - null_floor, max(1e-300, min(1 - 1e-12, par[1]))); sc2 <- exp(2 * par[2])
    v <- s2 + sc2
    a <- log1p(-mass) + log_null
    b <- log(mass) - 0.5 * log(2 * pi * v) - 0.5 * x2 / v
    r <- 1 / (1 + exp(a - b))
    -c(sum(weights * (r / mass - (1 - r) / (1 - mass))),
       sum(weights * r * sc2 * (x2 / v^2 - 1 / v)))
  }
  # The all-null model is an explicit boundary candidate. Multiple starts
  # and retaining the feasible previous prior make this a generalized EM
  # step: the weighted objective cannot decrease. No global-optimum claim
  # is made for the joint slab-scale / mixing-weight problem.
  best_value <- -sum(weights * log_null)
  best <- mf_point_prior(0, 0, laplace)
  # Keep mass strictly inside (0, 1): at mass = 1 the gradient term
  # (1 - r) / (1 - mass) is 0/0 and L-BFGS-B aborts its line search.
  upper_mass <- min(1 - null_floor, 1 - 1e-12)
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
    opt <- tryCatch(stats::optim(c(mass, log(scale)), objective, gradient,
      method="L-BFGS-B", lower=c(min(1e-12, upper_mass), lower),
      upper=c(upper_mass, upper), control=list(maxit=100, factr=1e7)),
      error=function(e) NULL)
    # A failed start cannot invalidate the feasible previous/null candidate.
    if (is.null(opt)) next
    # Require a real improvement over the current best (in particular over the
    # exact-null candidate): a slab with negligible mass has an unidentified
    # scale that would otherwise drift between sweeps and block convergence.
    if (is.finite(opt$value) && opt$value < best_value - 1e-10) {
      best_value <- opt$value
      best <- mf_point_prior(min(upper_mass,max(0,opt$par[1])), exp(opt$par[2]), laplace)
    }
  }
  # Canonical exact null when the slab carries no mass.
  if (mf_point_prior_parameters(best)$mass < 1e-8) best <- mf_point_prior(0, 0, laplace)
  best
}

# Exact constrained M step for the null weight of a point-normal prior whose
# slab sd is a fixed hyperparameter (point_prior_update = "fixed_scale").
# Maximises sum_j w_j log((1 - m) N(x_j; 0, s_j^2) + m N(x_j; 0, s_j^2 + scale^2))
# over the slab mass m in [0, 1 - null_floor]. The objective is concave in m, so
# the constrained optimum is the unconstrained optimum clipped at 1 - null_floor;
# the slab sd cannot widen to compensate for the floor.
mf_fit_point_prior_fixed_scale <- function(x, s, weights, scale, null_floor = 0) {
  stopifnot(length(x) == length(s), length(x) == length(weights),
            all(is.finite(x)), all(is.finite(s)), all(s > 0),
            all(is.finite(weights)), all(weights >= 0),
            length(scale) == 1L, is.finite(scale), scale >= 0)
  upper <- 1 - null_floor
  keep <- weights > 1e-10 * max(weights, 0)
  if (scale == 0 || upper <= 0 || !any(keep)) return(mf_point_prior(0, scale))
  x <- x[keep]; s <- s[keep]; w <- weights[keep]
  la <- stats::dnorm(x, 0, s, log = TRUE)
  lb <- stats::dnorm(x, 0, sqrt(s^2 + scale^2), log = TRUE)
  d  <- lb - la                                     # log Bayes factor of slab vs null per coefficient
  obj <- function(m) sum(w * log1p(m * expm1(pmin(d, 700))))
  # derivative at 0 and at the upper bound decide boundary solutions
  g0 <- sum(w * expm1(pmin(d, 700)))
  if (g0 <= 0) return(mf_point_prior(0, scale))
  gu <- sum(w * expm1(pmin(d, 700)) / (1 + upper * expm1(pmin(d, 700))))
  if (gu >= 0) return(mf_point_prior(upper, scale))
  m <- stats::optimize(obj, c(0, upper), maximum = TRUE, tol = 1e-10)$maximum
  mf_point_prior(m, scale)
}
