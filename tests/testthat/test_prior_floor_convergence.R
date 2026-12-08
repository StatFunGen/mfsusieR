# Defaults introduced on top of the December 2026 model audit:
#   point_prior_update = "ebnm", null_floor_mode = "clip", convergence_state = "alpha".
# See inst/notes/pr21-fdr-memory-runtime.md for the measurements behind them.

.pf_case <- function() {
  set.seed(701)
  X <- matrix(rnorm(50 * 4), 50, 4)
  Y <- list(tcrossprod(X[, 1], c(2, 2, 0, 0, -1, -1, 0, 0)) + matrix(rnorm(400), 50, 8))
  d <- create_mf_individual(X, Y, verbose = FALSE)
  prior <- mf_prior_scale_mixture(d, prior_variance_scope = "per_scale_normal")
  params <- list(L = 1L, prior = prior, prior_weights = NULL, cross_iter_prior = TRUE,
    residual_variance = list(1), estimate_prior_variance = TRUE,
    alpha_thin_eps = 0, max_inner_em_steps = 0, tol = 1e-6,
    convergence_method = "pip", pip_stall_window = 5L, prior_tol = 1e-9)
  model <- initialize_susie_model.mf_individual(d, params, list(1))
  model <- compute_residuals.mf_individual(d, params, model, 1)
  ser <- compute_ser_statistics.mf_individual(d, params, model, 1)
  list(d = d, params = params, model = model, ser = ser)
}

test_that("default point-prior update uses equal SNP weights (upstream ebnm behaviour)", {
  z <- .pf_case(); a <- b <- z$model
  a$alpha[1, ] <- c(.97, .01, .01, .01)
  b$alpha[1, ] <- c(.01, .97, .01, .01)
  aa <- optimize_prior_variance.mf_individual(z$d, z$params, a, z$ser, l = 1)$model
  bb <- optimize_prior_variance.mf_individual(z$d, z$params, b, z$ser, l = 1)$model
  expect_equal(aa$G_prior, bb$G_prior)
})

test_that("default update equals ebnm on the thinned SNPs followed by the clip floor", {
  z <- .pf_case(); z$params$ebnm_null_prior_weight <- .99
  out <- optimize_prior_variance.mf_individual(z$d, z$params, z$model, z$ser, l = 1)$model
  G <- z$model$G_prior[[1]]
  for (s in seq_along(G)) {
    idx <- setdiff(G[[s]]$idx, z$d$lowc_idx[[1]])
    if (!length(idx)) next
    g0 <- G[[s]]$fitted_g; p0 <- mf_point_prior_parameters(g0)
    ref <- ebnm::ebnm_point_normal(
      x = as.vector(z$ser$betahat[[1]][, idx, drop = FALSE]),
      s = as.vector(sqrt(z$ser$shat2[[1]][, idx, drop = FALSE])),
      g_init = if (p0$mass > 0 && p0$mass < 1 && p0$scale > 0) g0 else NULL,
      fix_g = FALSE, mode = 0)$fitted_g
    ref <- mf_constrain_point_prior(ref, .99)
    if (mf_point_prior_parameters(ref)$mass < 1e-8) ref <- mf_point_prior(0, 0)
    got <- out$G_prior[[1]][[s]]$fitted_g
    expect_equal(got$pi, ref$pi, tolerance = 1e-12)
    expect_equal(got$sd, ref$sd, tolerance = 1e-12)
  }
})

test_that("clip floor keeps the unconstrained slab scale and shrinks every BF factor toward 1", {
  set.seed(3); n <- 4000; s <- runif(n, .5, 2); z <- rbinom(n, 1, .05)
  x <- rnorm(n, 0, sqrt(s^2 + z * 9)); w <- rep(1, n)
  g0 <- ashr::normalmix(c(.9, .1), c(0, 0), c(0, 1))
  free <- mf_fit_weighted_point_prior(x, s, w, g0, 0)
  clip <- mf_fit_weighted_point_prior(x, s, w, g0, .99, floor_mode = "clip")
  pf <- mf_point_prior_parameters(free); pc <- mf_point_prior_parameters(clip)
  expect_gt(pf$mass, .01)
  expect_equal(pc$mass, .01)
  expect_equal(pc$scale, pf$scale)
  factor <- function(p) log(1 - p$mass + p$mass *
    dnorm(x, 0, sqrt(s^2 + p$scale^2)) / dnorm(x, 0, s))
  lf <- factor(pf); lc <- factor(pc)
  # each coefficient's log BF factor lies between 0 and its unconstrained value
  expect_true(all(abs(lc) <= abs(lf) + 1e-12))
  expect_true(all(sign(lc) == sign(lf) | abs(lc) < 1e-12))
})

test_that("data with no excess variance give the exact null (mass 0, scale 0)", {
  # Observed variance below the sampling variance: the likelihood is maximized
  # at mass 0, where the slab scale is unidentified; the fit must return the
  # canonical exact null rather than a tiny mass with an arbitrary scale.
  set.seed(5); s <- rep(1, 2000); x <- rnorm(2000, 0, 0.7)
  g <- mf_fit_weighted_point_prior(x, s, rep(1, 2000), ashr::normalmix(c(.5, .5), c(0, 0), c(0, 1)), 0)
  p <- mf_point_prior_parameters(g)
  expect_identical(p$mass, 0)
  expect_identical(p$scale, 0)
})

test_that("pure-slab data reach mass ~1 (analytic gradient at the upper boundary)", {
  # Regression: at mass = 1 the gradient term (1 - r) / (1 - mass) was 0/0,
  # L-BFGS-B aborted and returned a fit near its start (mass 0.5).
  set.seed(1); n <- 50; s <- rep(1, n); x <- rnorm(n, 0, 5)
  g0 <- ashr::normalmix(c(.5, .5), c(0, 0), c(0, 1))
  g <- mf_fit_weighted_point_prior(x, s, rep(1, n), g0, 0)
  ll <- function(g) sum(log(g$pi[1] * dnorm(x, 0, s) +
                            g$pi[2] * dnorm(x, 0, sqrt(s^2 + g$sd[2]^2))))
  ref <- ebnm::ebnm_point_normal(x = x, s = s, mode = 0)$fitted_g
  expect_gt(mf_point_prior_parameters(g)$mass, 0.99)
  expect_gte(ll(g), ll(ref) - 1e-6)
})

test_that("ELBO stopping is refused with non-M-step prior updates", {
  set.seed(9); X <- matrix(rnorm(60 * 5), 60, 5)
  Y <- list(tcrossprod(X[, 2], rep(c(1, -1), 8)) + matrix(rnorm(60 * 16), 60, 16))
  expect_error(mfsusie(X, Y, prior_variance_scope = "per_scale_normal",
                       convergence_method = "elbo", verbose = FALSE), "point_prior_update")
  expect_error(mfsusie(X, Y, prior_variance_scope = "per_scale_normal",
                       ebnm_null_prior_weight = .9, point_prior_update = "weighted",
                       convergence_method = "elbo", verbose = FALSE), "constrained")
})

test_that("alpha convergence state: cycles are not convergence, moving mu at fixed alpha is", {
  z <- .pf_case(); mo <- z$model; mo$runtime <- list(prev_elbo = -Inf)
  a <- mo; a$alpha[1, ] <- c(.9, .1, 0, 0)
  b <- mo; b$alpha[1, ] <- c(.1, .9, 0, 0)
  for (i in 1:3) {
    now <- if (i %% 2) a else b
    now$runtime <- mo$runtime
    before <- now
    mo <- check_convergence.mf_individual(z$d, z$params, now, rep(NA, 4), i)
    expect_false(mo$converged)
    expect_identical(mo$alpha, before$alpha)   # cycles are never averaged
  }
  expect_equal(mo$cycle_detected, 2)
  # same alpha twice: converged, even though mu moved
  same <- a; same$runtime <- mo$runtime
  mo <- check_convergence.mf_individual(z$d, z$params, same, rep(NA, 5), 4)
  same2 <- a; same2$runtime <- mo$runtime; same2$mu[[1]][[1]] <- same2$mu[[1]][[1]] + .1
  mo <- check_convergence.mf_individual(z$d, z$params, same2, rep(NA, 6), 5)
  expect_true(mo$converged)
  expect_identical(mo$convergence_reason, "parameter_fixed_point")
  # no SNP-level moments are kept between sweeps
  expect_null(mo$runtime$mf_previous_state$mu)
  expect_null(mo$runtime$mf_previous_state$mu2)
})

test_that("mfsusie exposes the new options and validates them", {
  set.seed(9); X <- matrix(rnorm(60 * 5), 60, 5)
  Y <- list(tcrossprod(X[, 2], rep(c(1, -1), 8)) + matrix(rnorm(60 * 16), 60, 16))
  expect_error(mfsusie(X, Y, point_prior_update = "bad", verbose = FALSE))
  expect_error(mfsusie(X, Y, null_floor_mode = "bad", verbose = FALSE))
  expect_error(mfsusie(X, Y, convergence_state = "bad", verbose = FALSE))
  f1 <- mfsusie(X, Y, L = 3, prior_variance_scope = "per_scale_normal",
                ebnm_null_prior_weight = .9, verbose = FALSE)
  f2 <- mfsusie(X, Y, L = 3, prior_variance_scope = "per_scale_normal",
                ebnm_null_prior_weight = .9, point_prior_update = "weighted",
                null_floor_mode = "constrained", convergence_state = "full", verbose = FALSE)
  expect_true(2 %in% unlist(f1$sets$cs))
  expect_true(2 %in% unlist(f2$sets$cs))
})

test_that("ELBO guard does not apply when the prior is fixed (estimate_prior_variance = FALSE)", {
  set.seed(9); X <- matrix(rnorm(60 * 5), 60, 5)
  Y <- list(tcrossprod(X[, 2], rep(c(1, -1), 8)) + matrix(rnorm(60 * 16), 60, 16))
  expect_no_error(mfsusie(X, Y, L = 2, prior_variance_scope = "per_scale_normal",
                          estimate_prior_variance = FALSE,
                          convergence_method = "elbo", verbose = FALSE))
})

test_that("fixed_scale: exact constrained M step for the slab mass, slab sd unchanged", {
  set.seed(1); n <- 3000; s <- runif(n, .5, 2); z <- rbinom(n, 1, .05)
  x <- rnorm(n, 0, sqrt(s^2 + z * 9)); w <- rexp(n)
  f <- function(m) sum(w * log((1 - m) * dnorm(x, 0, s) + m * dnorm(x, 0, sqrt(s^2 + 9))))
  g <- mf_fit_point_prior_fixed_scale(x, s, w, 3, 0)
  grid <- seq(0, 1, by = 1e-4)
  expect_lte(abs(g$pi[2] - grid[which.max(vapply(grid, f, 1))]), 1e-4)   # within one grid step
  expect_gte(f(g$pi[2]), max(vapply(grid, f, 1)) - 1e-8)                  # at least as good as the grid
  expect_identical(mf_point_prior_parameters(g)$scale, 3)
  g99 <- mf_fit_point_prior_fixed_scale(x, s, w, 3, .99)
  expect_equal(g99$pi[2], .01)                       # concave objective: optimum clipped at the floor
  expect_identical(mf_point_prior_parameters(g99)$scale, 3)
  expect_identical(mf_fit_point_prior_fixed_scale(rnorm(n, 0, .8 * s), s, w, 3, 0)$pi[2], 0)
})

test_that("fixed_scale fits recover the signal and give a non-decreasing ELBO", {
  set.seed(9); X <- matrix(rnorm(100 * 20), 100, 20)
  Y <- list(tcrossprod(X[, 2], sin(seq(0, pi, length.out = 64))) + matrix(rnorm(100 * 64), 100, 64),
            tcrossprod(X[, 2], rep(.3, 32)) + matrix(rnorm(100 * 32), 100, 32))
  f <- mfsusie(X, Y, L = 5, prior_variance_scope = "per_scale_normal", ebnm_null_prior_weight = .99,
               point_prior_update = "fixed_scale", convergence_method = "elbo", verbose = FALSE)
  e <- f$elbo[is.finite(f$elbo)]
  expect_true(f$converged)
  expect_true(all(diff(e) > -1e-6))
  expect_true(2 %in% unlist(f$sets$cs))
  # slab mass never exceeds 1 - floor
  mass <- unlist(lapply(f$fitted_g_per_effect, function(e) lapply(e, function(o) vapply(o, function(g) g$pi[2], 1))))
  expect_true(all(mass <= .01 + 1e-12))
})

test_that("default convergence state includes the residual variances", {
  z <- .pf_case(); mo <- z$model; mo$runtime <- list(prev_elbo = -Inf)
  a <- mo; a$alpha[1, ] <- c(.9, .1, 0, 0)
  mo <- check_convergence.mf_individual(z$d, z$params, a, rep(NA, 3), 1)
  b <- a; b$runtime <- mo$runtime
  b$sigma2[[1]] <- b$sigma2[[1]] * 1.01            # alpha fixed, residual variance moved by 1%
  mo <- check_convergence.mf_individual(z$d, z$params, b, rep(NA, 4), 2)
  expect_false(mo$converged)
  c2 <- b; c2$runtime <- mo$runtime               # nothing moves: converged
  mo <- check_convergence.mf_individual(z$d, z$params, c2, rep(NA, 5), 3)
  expect_true(mo$converged)
})
