# Independent mathematical regressions for the December 2026 model audit.
.audit_case <- function(L=1L, cip=TRUE) {
  set.seed(701)
  X <- matrix(rnorm(50*4),50,4)
  Y <- list(tcrossprod(X[,1],c(2,2,0,0,-1,-1,0,0))+matrix(rnorm(400),50,8))
  d <- create_mf_individual(X,Y,verbose=FALSE)
  prior <- mf_prior_scale_mixture(d,prior_variance_scope="per_scale_normal")
  params <- list(L=L,prior=prior,prior_weights=NULL,cross_iter_prior=cip,
    residual_variance=list(1),estimate_prior_variance=TRUE,
    alpha_thin_eps=0,max_inner_em_steps=0,tol=1e-6,
    convergence_method="pip",pip_stall_window=5L,prior_tol=1e-9)
  model <- initialize_susie_model.mf_individual(d,params,list(1))
  model <- compute_residuals.mf_individual(d,params,model,1)
  ser <- compute_ser_statistics.mf_individual(d,params,model,1)
  list(d=d,params=params,model=model,ser=ser)
}

test_that("posterior SNP weights determine the weighted point-prior M step", {
  z <- .audit_case(); a <- b <- z$model
  z$params$point_prior_update <- "weighted"
  a$alpha[1,] <- c(.97,.01,.01,.01)
  b$alpha[1,] <- c(.01,.97,.01,.01)
  aa <- optimize_prior_variance.mf_individual(z$d,z$params,a,z$ser,l=1)$model
  bb <- optimize_prior_variance.mf_individual(z$d,z$params,b,z$ser,l=1)$model
  expect_false(isTRUE(all.equal(aa$G_prior,bb$G_prior)))
})

test_that("weighted point-normal optimization agrees with replicated observations", {
  x <- c(-.2,.1,2.8,-3.1); s <- rep(.5,4); w <- c(20,30,2,1)
  g <- ashr::normalmix(c(.5,.5),c(0,0),c(0,2))
  f <- mf_fit_weighted_point_prior(x,s,w,g)
  reference <- ebnm::ebnm_point_normal(rep(x,w),rep(s,w),mode=0)$fitted_g
  loglik <- function(g) sum(w * log(rowSums(sapply(seq_along(g$pi),function(k)
    g$pi[k]*dnorm(x,0,sqrt(s^2+g$sd[k]^2))))))
  expect_equal(loglik(f),loglik(reference),tolerance=1e-5)
  split <- mf_fit_weighted_point_prior(rep(x,each=2),rep(s,each=2),
                                       rep(w/2,each=2),g)
  expect_equal(loglik(f),loglik(split),tolerance=1e-8)
})

test_that("floor is a feasible constraint, including pure-slab and boundary priors", {
  set.seed(132)
  x <- c(rnorm(40,0,.5),rnorm(10,0,3)); s <- rep(.5,50)
  g <- ashr::normalmix(1,0,2)
  for (floor in c(0,.95,.99,1)) {
    fit <- mf_fit_weighted_point_prior(x,s,rep(1,50),g,floor)
    expect_gte(fit$pi[1],floor)
    expect_equal(sum(fit$pi),1)
    expect_equal(fit$sd[1],0)
  }
  eb <- ebnm::ebnm_point_normal(x,s,mode=0)$fitted_g
  clipped <- mf_constrain_point_prior(eb,.95)
  f <- mf_fit_weighted_point_prior(x,s,rep(1,50),clipped,.95)
  ll <- function(g) sum(log(g$pi[1]*dnorm(x,0,s)+g$pi[2]*dnorm(x,0,sqrt(s*s+g$sd[2]^2))))
  expect_gte(ll(f)+1e-8,ll(clipped))
  lap <- mf_fit_weighted_point_prior(x,s,rep(1,50),mf_point_prior(1,2,TRUE),.99)
  expect_gte(lap$pi[1],.99)
  expect_true(all(is.finite(lap$scale)))
})

test_that("inner cap leaves prior, alpha, moments and KL synchronized", {
  for (cip in c(TRUE,FALSE)) {
    z <- .audit_case(cip=cip); p <- z$params; p$ebnm_null_prior_weight <- .95
    mo <- loglik.mf_individual(z$d,p,z$model,1,z$ser,1)
    mo <- calculate_posterior_moments.mf_individual(z$d,p,mo,1,1)
    mo <- compute_kl.mf_individual(z$d,p,mo,1)
    result <- post_loglik_prior_hook.mf_individual(z$d,p,mo,z$ser,1,1)
    old <- result$model
    fresh <- loglik.mf_individual(z$d,p,old,1,z$ser,1)
    fresh <- calculate_posterior_moments.mf_individual(z$d,p,fresh,1,1)
    fresh <- compute_kl.mf_individual(z$d,p,fresh,1)
    expect_equal(old$alpha,fresh$alpha,tolerance=1e-12)
    expect_equal(old$mu,fresh$mu,tolerance=1e-12)
    expect_equal(old$mu2,fresh$mu2,tolerance=1e-12)
    expect_equal(old$KL,fresh$KL,tolerance=1e-12)
    variance <- mean(vapply(old$G_prior[[1]],function(g) sum(g$fitted_g$pi*g$fitted_g$sd^2),0))
    expect_equal(result$V,variance)
  }
})

test_that("zero prior excludes even a strong SNP and weights are validated", {
  z <- .audit_case(); z$model$pi <- c(0,1/3,1/3,1/3)
  result <- loglik.mf_individual(z$d,z$params,z$model,1,z$ser,1)
  expect_identical(result$alpha[1,1],0)
  X <- z$d$X; Y <- z$d$Y
  for (w in list(rep(0,4),c(-1,1,1,1),c(NA,1,1,1),c(1,2)))
    expect_error(mfsusie(X,Y,prior_weights=w,verbose=FALSE),"prior_weights")
  for (floor in list(-.1,1.1,NaN,c(.9,.99)))
    expect_error(mfsusie(X,Y,ebnm_null_prior_weight=floor,verbose=FALSE),"ebnm_null_prior_weight")
  expect_error(mfsusie(X,Y,cross_iter_prior=FALSE,convergence_method="elbo",verbose=FALSE),"ELBO")
})

test_that("Gaussian mixture BF and second moments match direct density calculations", {
  bh <- matrix(c(-.3,.8,2),3,1); sh <- matrix(c(.2,.4,.6),3,1)
  sd <- c(0,.5,2); pi <- c(.7,.2,.1)
  dens <- sapply(seq_along(sd),function(k) pi[k]*dnorm(bh[,1],0,sqrt(sh[,1]^2+sd[k]^2)))
  resp <- dens/rowSums(dens)
  means <- sapply(sd,function(v) bh[,1]*v^2/(sh[,1]^2+v^2))
  vars <- sapply(sd,function(v) sh[,1]^2*v^2/(sh[,1]^2+v^2))
  post <- mixture_posterior_per_scale(bh,sh,sd,pi)
  expect_equal(as.numeric(post$pmean),rowSums(resp*means),tolerance=1e-12)
  expect_equal(as.numeric(post$pmean2),rowSums(resp*(vars+means^2)),tolerance=1e-12)
  expect_equal(mixture_log_bf_per_scale(bh,sh,sd,pi),
               log(rowSums(dens)/dnorm(bh[,1],0,sh[,1])),tolerance=1e-12)
})

test_that("ERSS agrees with enumeration of latent SNP configurations", {
  z <- .audit_case(L=2); d <- z$d; mo <- z$model; p <- d$p; T <- d$T_basis[1]
  set.seed(54)
  for (l in 1:2) {
    mo$alpha[l,] <- seq_len(p)^l/sum(seq_len(p)^l)
    mo$mu[[l]][[1]] <- matrix(rnorm(p*T,sd=.3),p,T)
    mo$mu2[[l]][[1]] <- mo$mu[[l]][[1]]^2+.2
  }
  mo <- update_derived_quantities.mf_individual(d,z$params,mo)
  expected <- rep(0,T)
  for (j in seq_len(p)) for (k in seq_len(p)) {
    mean <- tcrossprod(d$X[,j],mo$mu[[1]][[1]][j,])+
            tcrossprod(d$X[,k],mo$mu[[2]][[1]][k,])
    expected <- expected + mo$alpha[1,j]*mo$alpha[2,k]*(colSums((d$D[[1]]-mean)^2)+
      .2*(sum(d$X[,j]^2)+sum(d$X[,k]^2)))
  }
  expect_equal(mf_get_ER2_per_position(d,mo,1),expected,tolerance=1e-11)
})

test_that("objective dispatch preserves KL instead of reoptimizing frozen q", {
  z <- .audit_case(); mo <- z$model; p <- z$params; p$convergence_method <- "elbo"
  mo <- loglik.mf_individual(z$d,p,mo,1,z$ser,1)
  mo <- calculate_posterior_moments.mf_individual(z$d,p,mo,1,1)
  mo <- compute_kl.mf_individual(z$d,p,mo,1)
  mo <- update_derived_quantities.mf_individual(z$d,p,mo)
  objective <- susieR:::get_objective(z$d,p,mo)
  expect_equal(objective,Eloglik.mf_individual(z$d,mo)-sum(mo$KL))
  mo$KL <- mo$KL + 2
  expect_equal(susieR:::get_objective(z$d,p,mo),objective-2)
  p$convergence_method <- "pip"
  expect_true(is.na(susieR:::get_objective(z$d,p,mo)))
})

test_that("cycles and stable alpha with moving moments are not convergence (full state)", {
  z <- .audit_case(); mo <- z$model; mo$runtime <- list(prev_elbo=-Inf)
  z$params$convergence_state <- "full"
  a <- mo; a$alpha[1,] <- c(.9,.1,0,0)
  b <- mo; b$alpha[1,] <- c(.1,.9,0,0)
  for (i in 1:3) {
    now <- if (i%%2) a else b
    now$runtime <- mo$runtime
    now <- update_derived_quantities.mf_individual(z$d,z$params,now)
    before <- now
    mo <- check_convergence.mf_individual(z$d,z$params,now,rep(NA,4),i)
    expect_false(mo$converged)
    expect_identical(mo$alpha,before$alpha)
    expect_identical(mo$fitted,before$fitted)
  }
  expect_equal(mo$cycle_detected,2)
  mo$mu[[1]][[1]] <- mo$mu[[1]][[1]]+.1
  mo <- check_convergence.mf_individual(z$d,z$params,mo,rep(NA,5),4)
  expect_false(mo$converged)
})

test_that("missing-outcome design matches complete-case intercept regression", {
  set.seed(611)
  X <- cbind(seq_len(30),rnorm(30)); Y <- matrix(2*X[,1]+rnorm(30),30,1)
  Y[1:15,] <- NA
  d <- create_mf_individual(X,list(Y),standardize=FALSE)
  obs <- d$na_idx[[1]]; xm <- mf_design(d,1)
  expect_equal(colMeans(xm[obs,,drop=FALSE]),c(0,0),tolerance=1e-12)
  expect_equal(sum(xm[obs,1]*d$D[[1]][obs,1])/sum(xm[obs,1]^2),
               unname(coef(lm(d$D[[1]][obs,1]~X[obs,1]))[2]),tolerance=1e-12)
  args <- list(L=1,L_greedy=NULL,standardize=FALSE,prior_variance_scope="per_scale_normal",
    prior_variance_grid=.5,estimate_prior_variance=FALSE,
    residual_variance=list(.2),estimate_residual_variance=FALSE,verbose=FALSE)
  full <- do.call(mfsusie,c(list(X=X,Y=list(Y)),args))
  sub <- do.call(mfsusie,c(list(X=X[obs,,drop=FALSE],Y=list(Y[obs,,drop=FALSE])),args))
  expect_equal(full$alpha,sub$alpha,tolerance=1e-10)
  expect_equal(full$mu,sub$mu,tolerance=1e-10)
  expect_equal(predict(full,X)[[1]][obs,,drop=FALSE],predict(sub,X[obs,,drop=FALSE])[[1]],tolerance=1e-10)
})

test_that("an exact null Laplace prior has finite zero moments", {
  b <- matrix(c(-10,0,10,1),2); s <- matrix(.1,2,2)
  g <- mf_point_prior(0,0,TRUE)
  out <- mixture_posterior_laplace_per_scale(b,s,g)
  expect_identical(out$pmean,b*0)
  expect_identical(out$pmean2,b*0)
})

test_that("masked coefficients supply no BF, moments or residual-variance information", {
  z <- .audit_case(); z$d$lowc_idx[[1]] <- c(2L,4L)
  first <- loglik.mf_individual(z$d,z$params,z$model,1,z$ser,1)
  modified <- z$ser; modified$betahat[[1]][,c(2,4)] <- 1e4
  second <- loglik.mf_individual(z$d,z$params,z$model,1,modified,1)
  expect_identical(first$alpha,second$alpha)
  first <- calculate_posterior_moments.mf_individual(z$d,z$params,first,1,1)
  expect_equal(first$mu[[1]][[1]][,c(2,4)],matrix(0,4,2))
  expect_equal(first$mu2[[1]][[1]][,c(2,4)],matrix(0,4,2))
  first <- update_derived_quantities.mf_individual(z$d,z$params,first)
  changed <- z$d; changed$D[[1]][,c(2,4)] <- 1e4
  expect_identical(Eloglik.mf_individual(z$d,first),Eloglik.mf_individual(changed,first))
  z$params$residual_variance_scope <- "per_outcome"
  a<-update_variance_components.mf_individual(z$d,z$params,first)
  b<-update_variance_components.mf_individual(changed,z$params,first)
  expect_equal(a$sigma2,b$sigma2)
})

test_that("smoothing subtracts the joint posterior prediction under uncertain SNP identity", {
  z <- .audit_case(L=2)
  f <- mfsusie(z$d$X,z$d$Y,L=2,L_greedy=NULL,
    prior_variance_grid=.2,null_prior_init=.5,estimate_prior_variance=FALSE,
    verbose=FALSE,standardize_Y=FALSE,wavelet_standardize=FALSE)
  f$alpha[2,] <- c(.4,.3,.2,.1)
  f$mu[[2]][[1]] <- matrix(seq_len(32)/10,4,8)
  raw <- f$X_smoothing %*% (f$alpha[2,]*f$mu[[2]][[1]])
  expected <- mf_invert_dwt(raw,rep(0,8),f$dwt_meta$column_scale[[1]],
    wavelet_scale=f$dwt_meta$wavelet_scale[[1]],filter_number=10,family="DaubLeAsymm")
  expect_equal(.other_effects_pos(f,1,1),expected,tolerance=1e-12)
})
