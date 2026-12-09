coefficient_noise_fixture <- function() {
  set.seed(183)
  X <- matrix(rnorm(40*5),40)
  Y <- list(matrix(rnorm(40*16),40),matrix(rnorm(40*8,sd=2),40),
            matrix(rnorm(40),40))
  Y[[1]][1:3,] <- NA
  Y[[2]][4:5,] <- NA
  data <- mfsusieR:::create_mf_individual(X,Y,standardize_Y=FALSE,
                wavelet_standardize=FALSE,wavelet_qnorm=FALSE,verbose=FALSE)
  params <- list(L=2,prior=mfsusieR:::mf_prior_scale_mixture(data),
                 residual_variance_scope='per_coefficient',
                 residual_noise='per_coefficient',
                 residual_variance=mfsusieR:::mf_initial_coefficient_variances(data))
  model <- mfsusieR:::initialize_susie_model.mf_individual(data,params,NULL)
  for (l in 1:2) {
    a <- runif(data$p); model$alpha[l,] <- a/sum(a)
    for (m in seq_len(data$M)) {
      mu <- matrix(rnorm(data$p*data$T_basis[m],sd=0.1),data$p)
      model$mu[[l]][[m]] <- mu
      model$mu2[[l]][[m]] <- mu^2+0.03
    }
  }
  for (m in seq_len(data$M)) {
    model$fitted[[m]] <- mfsusieR:::mf_design(data,m) %*%
      Reduce('+',lapply(1:2,function(l) model$alpha[l,]*model$mu[[l]][[m]]))
  }
  list(data=data,model=model,params=params)
}

test_that('coefficient noise M step includes posterior uncertainty and observed rows', {
  z <- coefficient_noise_fixture()
  d <- z$data; model <- z$model
  updated <- mfsusieR:::update_variance_components.mf_individual(d,z$params,model)
  expect_equal(lengths(updated$sigma2),d$T_basis)
  for (m in seq_len(d$M)) {
    rows <- d$na_idx[[m]]
    x <- mfsusieR:::mf_design(d,m)[rows,,drop=FALSE]
    # Calculate moments by enumerating SNP choices for each effect.
    mu <- lapply(1:2,function(l) model$mu[[l]][[m]])
    means <- lapply(1:2,function(l) x %*% (model$alpha[l,]*mu[[l]]))
    expected <- colSums((d$D[[m]][rows,,drop=FALSE]-Reduce('+',means))^2)
    for (l in 1:2) {
      expected <- expected+Reduce('+',lapply(seq_len(d$p),function(j) {
        model$alpha[l,j]*sum(x[,j]^2)*model$mu2[[l]][[m]][j,]
      })) - colSums(means[[l]]^2)
    }
    expect_equal(updated$sigma2[[m]],unname(expected/length(rows)),tolerance=1e-12)
    expect_equal(mfsusieR:::mf_sigma2_per_position(d,updated,m),updated$sigma2[[m]])
    expect_equal(updated$iter_cache$shat2[[m]],outer(1/d$xtx_diag_list[[m]],updated$sigma2[[m]]),
                 ignore_attr=TRUE)
  }
  expect_gte(mfsusieR:::Eloglik.mf_individual(d,updated),
             mfsusieR:::Eloglik.mf_individual(d,model))
})

test_that('noise shapes, aliases, and warm-start model choices are validated', {
  z <- coefficient_noise_fixture()
  f <- mfsusieR:::mf_residual_noise_controls
  expect_identical(f(NULL,NULL)$noise,'constant')
  expect_identical(f(NULL,'per_outcome')$noise,'constant')
  expect_identical(f('per_scale',NULL)$scope,'per_scale')
  expect_error(f('constant','per_coefficient'),'different noise')
  expect_identical(f(NULL,NULL,z$model)$noise,'per_coefficient')
  expect_error(f('constant',NULL,z$model),'must match model_init')
  for (bad in list(list(1),list(rep(1,15),rep(1,8),1),
                   list(c(NA,rep(1,15)),rep(1,8),1),list(0,1,1),list(Inf,1,1))) {
    expect_error(mfsusieR:::mf_validate_residual_variances(bad,z$data,'per_coefficient'),
                 'residual_variance')
  }
  expect_equal(lengths(mfsusieR:::mf_validate_residual_variances(list(1,2,3),z$data,
                           'per_coefficient')),z$data$T_basis)
})

test_that('masked coefficients retain positive noise and small variances affect convergence', {
  z <- coefficient_noise_fixture()
  z$data$lowc_idx[[1]] <- 1:2
  updated <- mfsusieR:::update_variance_components.mf_individual(z$data,z$params,z$model)
  expect_equal(updated$sigma2[[1]][1:2],z$model$sigma2[[1]][1:2])
  # the per-coefficient sigma2 check is part of the full convergence state
  current <- mfsusieR:::mf_convergence_state(updated, list(convergence_state = 'full'))
  previous <- current
  previous$sigma2[[1]][1] <- 1e-6
  current$sigma2[[1]][1] <- 2e-6
  expect_gte(mfsusieR:::mf_state_change(current,previous),1)
})

test_that('default, fixed, and resumed public coefficient-noise fits work', {
  set.seed(19)
  X <- matrix(rnorm(60*6),60)
  Y <- list(matrix(rnorm(60*16),60)+X[,1])
  # resumed == fresh sigma2 at 1e-6 needs a fixed point of the full state (sigma2 included);
  # the default alpha/PIP rule can stop while sigma2 still moves by ~1e-7.
  args <- list(X=X,Y=Y,L=1,L_greedy=NULL,verbose=FALSE,max_iter=100,tol=1e-7,
               standardize_Y=FALSE,wavelet_standardize=FALSE,convergence_state='full')
  default <- do.call(mfsusie,args)
  expect_identical(default$residual_noise,'constant')
  expect_length(default$sigma2[[1]],1)
  args$residual_noise <- 'per_coefficient'
  fit <- do.call(mfsusie,args)
  expect_identical(fit$residual_noise,'per_coefficient')
  expect_length(fit$sigma2[[1]],16)
  expect_true(fit$converged)
  tracked <- do.call(mfsusie,c(args,list(track_fit=TRUE)))
  expect_equal(tracked$sigma2,fit$sigma2)
  expect_equal(tracked$alpha,fit$alpha)
  expect_true(is.list(tracked$trace))
  expect_gt(length(tracked$trace),0)
  expect_null(tracked$mf_tracking)
  fixed <- do.call(mfsusie,c(args,list(residual_variance=list(seq(0.5,2,length.out=16)),
                                      estimate_residual_variance=FALSE)))
  expect_equal(fixed$sigma2[[1]],seq(0.5,2,length.out=16))
  partial_args <- args; partial_args$max_iter <- 2
  partial <- suppressWarnings(do.call(mfsusie,partial_args))
  resumed <- do.call(mfsusie,c(args,list(model_init=partial)))
  expect_equal(resumed$sigma2,fit$sigma2,tolerance=1e-6)
  expect_equal(resumed$alpha,fit$alpha,tolerance=1e-6)
  args$residual_noise <- NULL
  expect_error(do.call(mfsusie,c(args,list(model_init=partial,residual_noise='constant'))),
               'must match model_init')
  constant <- do.call(mfsusie,c(args,list(residual_noise='constant')))
  legacy <- do.call(mfsusie,c(args,list(residual_variance_scope='per_outcome')))
  expect_equal(constant$sigma2,legacy$sigma2)
  expect_equal(constant$alpha,legacy$alpha)
  scalar <- mfsusieR::fsusie(Y[[1]][,1],X,L=1,L_greedy=NULL,verbose=FALSE,max_iter=100)
  expect_length(scalar$sigma2[[1]],1)
})

test_that('coefficient residual moments agree with fsusieR for each modality', {
  skip_if_not_installed('fsusieR')
  skip_if_not('residual_noise' %in% names(formals(fsusieR::susiF)))
  z <- coefficient_noise_fixture()
  for (m in seq_len(z$data$M)) {
    d <- z$data; model <- z$model; rows <- d$na_idx[[m]]
    obj <- structure(list(L=2L,alpha=lapply(1:2,function(l) model$alpha[l,]),
      fitted_wc=lapply(1:2,function(l) model$mu[[l]][[m]]),
      fitted_wc2=lapply(1:2,function(l) model$mu2[[l]][[m]]-model$mu[[l]][[m]]^2),
      residual_noise='per_coefficient'),class='susiF')
    expected <- fsusieR:::estimate_residual_variance(obj,d$D[[m]][rows,,drop=FALSE],
                                         mfsusieR:::mf_design(d,m)[rows,,drop=FALSE])
    observed <- mfsusieR:::update_variance_components.mf_individual(d,z$params,model)$sigma2[[m]]
    expect_equal(observed,unname(expected),tolerance=1e-12)
  }
})
