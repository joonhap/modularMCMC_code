library(dplyr)
library(magrittr)

source('sparseBayes.R') ## load the model definition for sparse Bayesian regression model with a spike-and-slab prior

nreps <- 20
niter <- 20000

probs <- sapply(1:nreps, function(repno) {
    filename <- paste0('data/sparseBayes/sparseBayes_nobs=',nobs,',ncvr=',ncvr,',nTcvr=',nTcvr,',niter=',niter,',repno=',repno,'.rdata')
    
    load(filename)
    
    unnorm_probs <- out$compart_probs[,dim(out$compart_probs)[2]] #unnormalized estimated probabilities for two modes

    unnorm_probs / sum(unnorm_probs)
})

se_est <- sapply(1:nreps, function(repno) {
    filename <- paste0('data/sparseBayes/sparseBayes_nobs=',nobs,',ncvr=',ncvr,',nTcvr=',nTcvr,',niter=',niter,',repno=',repno,'.rdata')
    
    load(filename)
    
    out$se_compprob[1] # estimated standard error of compartment probabilities
})

mean(probs[1,])
sd(probs[1,])
mean(se_est)

mean(probs[1,-17]) # the 17th replication gave a negative estimated weight for pi(A_2)
sd(probs[1,-17])
mean(se_est[-17])

temps <- lapply(1:nreps, function(repno) {
    filename <- paste0('data/sparseBayes/sparseBayes_nobs=',nobs,',ncvr=',ncvr,',nTcvr=',nTcvr,',niter=',niter,',repno=',repno,'.rdata')
    
    load(filename)
    
    out$beta
})

ntemps <- sapply(temps, function(x) length(x))

est_coefs <- lapply(1:nreps, function(repno) {
    filename <- paste0('data/sparseBayes/sparseBayes_nobs=',nobs,',ncvr=',ncvr,',nTcvr=',nTcvr,',niter=',niter,',repno=',repno,'.rdata')
    
    load(filename)
    
    Rinv %*% out$constr_expec[,c(-1,0)+dim(out$constr_expec)[2]]
})

sum_est_coefs <- matrix(0, 30, 2)
sum_est_coefs_sq <- matrix(0, 30, 2)
for (repno in 1:nreps) {
    sum_est_coefs <- sum_est_coefs + est_coefs[[repno]]
    sum_est_coefs_sq <- sum_est_coefs_sq + est_coefs[[repno]]^2
}
mean_est_coefs <- sum_est_coefs/nreps
sd_est_coefs <- (sum_est_coefs_sq - sum_est_coefs^2/nreps)/(nreps-1)

mean_est_coefs[1:6,]
sd_est_coefs[1:6,]
