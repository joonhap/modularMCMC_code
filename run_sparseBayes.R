source('sparseBayes.R') ## load the model definition for sparse Bayesian regression model with a spike-and-slab prior

x.d <- ncvr # number of covariates

source('modefinder.R')

oracle_beta <- rbind( # most likely posterior beta values (approximately) based on the model knowledge
    c(betaT[1]+betaT[2], 0, betaT[3:ncvr]),
    c(0, betaT[1]+betaT[2], betaT[3:ncvr])
)
oracle_param <- oracle_beta %*% t(R) # parameter transformation (R %*% beta)
    
set.seed(234)
initpts <- oracle_param
    
modefound <- modefinder(initpts, target, gd.target, distinguish=1) # identified mon_modes <- dim(modefound$modes)[1]
mode_beta <- modefound$modes %*% Rinvt ## the found modes are parameterized in terms of R %*% beta (where R^T R = Omega, see sparseBayes.R for model details)
n_modes <- dim(modefound$modes)[1]

source('partition.R')
partition_fun <- function(x) {
    beta <- c(Rinv %*% x) # transform x = R %*% beta back to beta
    get_partition(beta, mode_beta, modefound$mapping)
}

source('mohmc_st.R')

nsubset <- n_modes # number of compartments
xinit <- lapply(1:nsubset, function(ns) { modefound$modes[ns,] })
jsize <- 0.5
njumps <- 10
niter <- 20000

sigma_base <- 20 # the base distribution for simulated tempering is N(0, sigma_base^2)
dbase <- function(x) { -0.5 * x.d * log(2*pi) - x.d * log(sigma_base) - 0.5 * sum(x * x) / sigma_base^2 }
grad_dbase <- function(x) { -x / sigma_base^2 }
base_jsize <- 10
## beta_sequence <- c(0, exp(seq(-log(x.d*base_jsize^2/jsize^2), log(0.1), length.out=5)), seq(0.1, 1, length.out=5)[-1])
## beta_sequence <- c(0, 10^(-6:-1), seq(0.1, 1, length.out=5)[-1])
beta_sequence <- c(0, -1/(target(rep(0,x.d)) - dbase(rep(0,x.d))), 1)

nreps <- 20

sapply(1:nreps, function(repno) { ## SECOND RUN with repno from 11 to 20
    run.seed <- 1983547 + 15467*repno
    set.seed(run.seed)
    out <- mohmc_st(nsubset, partition_fun, xinit, jsize, njumps, logtarget=target, gradlt=gd.target, niter=niter, beta=beta_sequence, dbase=dbase, grad_dbase=grad_dbase, base_jsize=base_jsize, tune=TRUE, fun_exp=identity, parallel=TRUE, ncores=12, verbose=FALSE, se_est=TRUE)
    filename <- paste0('data/sparseBayes/sparseBayes_nobs=',nobs,',ncvr=',ncvr,',nTcvr=',nTcvr,',niter=',niter,',repno=',repno,'.rdata')
    save(nobs, ncvr, nTcvr, sigma1, sigma2, betaT, errsig, X, ydata, niter, run.seed, out, file=filename)
})
