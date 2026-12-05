# Run with installed correction branches, or pass both source directories.
# Rscript matched_reductions.R /path/to/mfsusieR /path/to/fsusieR /path/to/output
args <- commandArgs(TRUE)
if(length(args)>=2) {
  library(susieR)
  pkgload::load_all(args[1],quiet=TRUE)
  pkgload::load_all(args[2],quiet=TRUE)
} else {
  library(mfsusieR)
  library(fsusieR)
}
audit_root <- if(length(args)>=3) args[3] else getwd()
dir.create(file.path(audit_root,"evidence"),recursive=TRUE,showWarnings=FALSE)
fs <- function(name) get(name,asNamespace("fsusieR"))
v <- c(0,.02,.2,2); w <- c(.55,.15,.2,.1)
ctrl <- list(verbose=FALSE,tol.svd=0,numiter.em=40,convtol.sqp=1e-12)
results <- list()
err <- function(a,b) max(abs(unlist(a)-unlist(b)))
for(seed in c(104,709)) for(scaled in c(FALSE,TRUE)) for(estimate_s in c(FALSE,TRUE))
  for(eb in c(FALSE,TRUE)) for(scope in c("per_outcome","per_scale")) {
  set.seed(seed); n<-55; p<-12; T<-16; L<-3; it<-18
  X<-matrix(rnorm(n*p),n,p); X[,2]<-.95*X[,1]+.2*X[,2]
  # The second seed is a null fixture with correlated residual positions.
  E<-matrix(rnorm(n*T),n,T)%*%chol(outer(1:T,1:T,function(i,j) .75^abs(i-j)))
  Y<-E + if(seed==104) tcrossprod(X[,1],rep(c(0,.8),each=8))+
    tcrossprod(X[,5],sin(seq(0,2*pi,length.out=T))*.4) else 0
  f<-fsusieR::susiF(Y,X,L=L,L_start=L,greedy=FALSE,backfit=FALSE,
    prior=if(scope=="per_outcome") "mixture_normal" else "mixture_normal_per_scale",
    prior_variance_grid=v,mixture_weights=w,standardize_Y=scaled,
    # With standardization, fsusie intentionally disallows fixed raw variance.
    residual_variance=if(estimate_s || scaled) NULL else 1,
    max_step_EM=as.integer(eb),max_SNP_EM=Inf,nullweight=if(eb) 1.05 else 1,
    tol_null_prior=.001,e=0,cal_obj=TRUE,control_mixsqp=ctrl,
    maxit=it,tol=0,post_processing="none",filter_cs=FALSE,verbose=FALSE)
  m<-suppressWarnings(mfsusieR::mfsusie(X,list(Y),L=L,L_greedy=NULL,
    prior_variance_scope=scope,prior_variance_grid=v[-1],mixture_weights=w,
    standardize_Y=scaled,wavelet_standardize=scaled,
    residual_variance=if(estimate_s || scaled) NULL else list(1),
    estimate_residual_variance=estimate_s || scaled,estimate_prior_variance=eb,
    max_inner_em_steps=0,alpha_thin_eps=0,mixture_null_weight=.05,
    control_mixsqp=ctrl,max_iter=it,tol=0,convergence_method="elbo",verbose=FALSE))
  mu<-lapply(m$mu,`[[`,1); mu2<-lapply(m$mu2,`[[`,1)
  fmu2<-Map(function(a,b) a^2+b,f$fitted_wc,f$fitted_wc2)
  alpha<-do.call(rbind,f$alpha)
  row<-data.frame(kind="functional",seed,scaled,estimated_variance=estimate_s||scaled,
    eb,scope,alpha=err(alpha,m$alpha),mu=err(mu,f$fitted_wc),mu2=err(mu2,fmu2),
    pip=err(1-apply(1-alpha,2,prod),1-apply(1-m$alpha,2,prod)),
    sigma2=err(f$sigma2,m$sigma2),elbo=err(tail(f$ELBO,1),tail(m$elbo,1)),
    kl=err(f$KL,m$KL))
  results[[length(results)+1]]<-row
  cat("CASE",length(results),"max alpha",row$alpha,"sigma",row$sigma2,"\n")
}
for(seed in c(13,81,99)) for(estimate_s in c(FALSE,TRUE)) for(L in c(1,4)) {
  set.seed(seed); n<-80;p<-15
  X<-matrix(rnorm(n*p),n,p);X[,2]<-.9*X[,1]+.3*X[,2]
  y<-2*X[,1]+.3*X[,6]+rnorm(n,sd=2)
  so<-susieR::susie(X,y,L=L,prior_variance_grid=pmax(v,1e-300),mixture_weights=w,
    residual_variance=if(estimate_s) NULL else 4,estimate_residual_variance=estimate_s,
    max_iter=25,tol=0,verbose=FALSE,init_only=TRUE)
  so$params$prior_variance_grid<-v
  s<-suppressWarnings(susieR:::susie_workhorse(so$data,so$params))
  m<-suppressWarnings(mfsusieR::mfsusie(X,list(matrix(y,ncol=1)),L=L,L_greedy=NULL,
    prior_variance_grid=v[-1],mixture_weights=w,standardize_Y=FALSE,wavelet_standardize=FALSE,
    residual_variance=if(estimate_s) NULL else list(4),estimate_residual_variance=estimate_s,
    estimate_prior_variance=FALSE,max_iter=25,tol=0,convergence_method="elbo",verbose=FALSE))
  # Native SuSiE adds sqrt(eps) to each SNP prior in lBF. Correct only its
  # known constant objective offset for uniform SNP priors; do not alter fits.
  shift<-L*log1p(p*sqrt(.Machine$double.eps))
  row<-data.frame(kind="scalar",seed,scaled=FALSE,estimated_variance=estimate_s,
    eb=FALSE,scope=paste0("L",L),alpha=err(s$alpha,m$alpha),
    mu=err(s$mu,do.call(rbind,lapply(m$mu,function(x) as.numeric(x[[1]])))),
    mu2=err(s$mu2,do.call(rbind,lapply(m$mu2,function(x) as.numeric(x[[1]])))),
    pip=err(s$pip,m$pip),sigma2=err(s$sigma2,m$sigma2),
    elbo=abs(tail(m$elbo,1)-tail(s$elbo,1)+shift),
    kl=max(abs(m$KL-s$KL-shift/L)))
  results[[length(results)+1]]<-row
}
out<-do.call(rbind,results)
write.csv(out,file.path(audit_root,"evidence/matched_validation.csv"),row.names=FALSE)
print(aggregate(out[c("alpha","mu","mu2","pip","sigma2","elbo","kl")],out[c("kind","eb")],max))
stopifnot(all(out$alpha[!out$eb]<1e-10),all(out$mu[!out$eb]<1e-10),
          all(out$mu2[!out$eb]<1e-10),all(out$sigma2[!out$eb]<1e-10),
          all(out$elbo[!out$eb]<1e-9),all(out$alpha[out$eb]<1e-5),
          all(out$mu[out$eb]<1e-5),all(out$sigma2[out$eb]<1e-5))
capture.output(sessionInfo(),file=file.path(audit_root,"evidence/sessionInfo.txt"))
