# Run with the updated packages installed or source-loaded. Optional arguments:
# Rscript inst/bench/coefficient-noise.R [replicates=10] [output=tmp/coefficient-noise] [tol=1e-4]
args <- commandArgs(TRUE)
reps <- if(length(args)) as.integer(args[1]) else 10L
out <- if(length(args)>1) args[2] else 'tmp/coefficient-noise'
tol <- if(length(args)>2) as.numeric(args[3]) else 1e-4
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rows <- list()
for (seed in seq_len(reps)) for (grid in c('regular','uneven')) {
  set.seed(7100+seed)
  n <- 80; p <- 12
  X <- matrix(rnorm(n*p),n)
  pos <- if(grid=='regular') 1:16 else sort(sample(1:32,13))
  Y <- tcrossprod(X[,3],0.5*sin(pos/4))+matrix(rnorm(n*length(pos)),n)
  time_sf <- system.time(sf <- fsusieR::susiF(Y,X,L=1,pos=pos,
         residual_noise='per_coefficient',standardize_Y=FALSE,nullweight=1,
         verbose=FALSE,greedy=FALSE,backfit=FALSE,filter_cs=FALSE,tol=tol,
         maxit=150,post_processing='smash'))[['elapsed']]
  time_mf <- system.time(mf <- mfsusieR::mfsusie(X,list(Y),L=1,pos=list(pos),
         residual_noise='per_coefficient',standardize_Y=FALSE,wavelet_standardize=FALSE,
         wavelet_qnorm=FALSE,mixture_null_weight=0,max_inner_em_steps=1,
         verbose=FALSE,L_greedy=NULL,max_iter=150,tol=tol))[['elapsed']]
  rows[[length(rows)+1L]] <- data.frame(seed,grid,
    mfs_lead=which.max(mf$alpha[1,]),fs_lead=which.max(sf$alpha[[1]]),
    tolerance=tol,mfs_converged=mf$converged,fs_converged=sf$check<=tol,
    max_alpha_difference=max(abs(mf$alpha[1,]-sf$alpha[[1]])),
    max_noise_difference=max(abs(mf$sigma2[[1]]-sf$sigma2)),
    relative_noise_difference=max(abs(mf$sigma2[[1]]/sf$sigma2-1)),
    mfs_elapsed=time_mf,fs_elapsed=time_sf)
  write.csv(do.call(rbind,rows),file.path(out,'comparison.csv'),row.names=FALSE)
  cat('Completed',seed,grid,'\n'); flush.console()
}
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
