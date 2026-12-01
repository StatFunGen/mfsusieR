# Requires the audited fsusieR API; version strings alone are insufficient.
test_that("one functional modality matches fSuSiE with the same fixed ash prior", {
  skip_if_not_installed("fsusieR")
  if (!"prior_variance_grid" %in% names(formals(fsusieR::susiF)))
    skip("Requires fsusieR codex/audit-single-modality fixed-grid API")
  set.seed(207); n<-45;p<-8;T<-8
  X<-matrix(rnorm(n*p),n,p);X[,2]<-.9*X[,1]+.3*X[,2]
  Y<-tcrossprod(X[,1],c(0,0,1,1,.5,.5,0,0))+matrix(rnorm(n*T),n,T)
  for(scope in c("per_outcome","per_scale")) {
    f<-fsusieR::susiF(Y,X,L=2,L_start=2,greedy=FALSE,backfit=FALSE,
      prior=if(scope=="per_outcome") "mixture_normal" else "mixture_normal_per_scale",
      prior_variance_grid=c(0,.1,1),mixture_weights=c(.6,.3,.1),max_step_EM=0,
      nullweight=1,e=0,cal_obj=TRUE,maxit=12,tol=0,filter_cs=FALSE,
      standardize_Y=FALSE,post_processing="none",verbose=FALSE)
    m<-suppressWarnings(mfsusie(X,list(Y),L=2,L_greedy=NULL,
      prior_variance_scope=scope,prior_variance_grid=c(.1,1),mixture_weights=c(.6,.3,.1),
      estimate_prior_variance=FALSE,convergence_method="elbo",max_iter=12,tol=0,
      standardize_Y=FALSE,wavelet_standardize=FALSE,verbose=FALSE))
    expect_equal(unname(do.call(rbind,f$alpha)),unname(m$alpha),tolerance=1e-10)
    expect_equal(f$sigma2,m$sigma2[[1]],tolerance=1e-10)
    expect_equal(f$pip,unname(m$pip),tolerance=1e-10)
    expect_equal(tail(f$ELBO,1),tail(m$elbo,1),tolerance=1e-10)
    expect_equal(unname(f$ind_fitted_func),unname(predict(m,X)[[1]]),tolerance=1e-9)
    for(l in 1:2) {
      expect_equal(unname(f$fitted_wc[[l]]),m$mu[[l]][[1]],tolerance=1e-10)
      expect_equal(unname(f$fitted_wc[[l]]^2+f$fitted_wc2[[l]]),m$mu2[[l]][[1]],tolerance=1e-10)
      ordered<-order(m$alpha[l,],decreasing=TRUE)
      k<-which(cumsum(m$alpha[l,ordered])>=.95)[1]
      expect_setequal(f$cs[[l]],ordered[seq_len(k)])
    }
  }
})
