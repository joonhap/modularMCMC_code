## Run modularized Hamiltonian Monte Carlo with simulated tempering

## x.d: dimension of the space
## scarat: scale ratio
## seed: random seed for simulations

## x.d: 1, 5, 10,  100
## scarat: 1, 10, 100, 1000

for (x.d in c(1, 5, 10, 100)) { 
    for (scarat in c(1, 10, 100, 1000)) { 
        setting.seed <- 82987234 ## not used (the seed for model generation is set in mixture_normal.R)

        Nmixture <- 2
        comp.sd <- 0.1 * c(1, scarat^(1/x.d))

        source('mixture_normal.R', local=TRUE)

        partition_fun <- function(x) {
            lpdfs <- sapply(1:Nmixture, function(ii) -sum((modes[ii,]-x)^2)/(2*comp.sd[ii]^2) - x.d/2*log(2*pi) - x.d*log(comp.sd[ii]))
            return(which.max(lpdfs))
        }

        nsubset <- Nmixture # number of compartments
        xinit <- lapply(1:nsubset, function(ns) { modes[ns,] })
        jsize <- 0.1
        njumps <- 10
        source('mohmc_st.R', local=TRUE)

        sigma_base <- 20 # the base distribution for simulated tempering is N(0, sigma_base^2)
        dbase <- function(x) { -0.5 * x.d * log(2*pi) - x.d * log(sigma_base) - 0.5 * sum(x * x) / sigma_base^2 }
        grad_dbase <- function(x) { -x / sigma_base^2 }
        base_jsize <- 10
        niter <- 20000
        beta_sequence <- c(0, -1/(target(rep(0,x.d)) - dbase(rep(0,x.d))), 1)

        nreps <- 40
        sapply(1:nreps, function(repno) {
            run.seed <- 293058 + 9871*repno + 9837*x.d + 902834*Nmixture
            set.seed(run.seed)
            out <- mohmc_st(nsubset, partition_fun, xinit, jsize, njumps, logtarget=target, gradlt=gd.target, niter=niter, beta=beta_sequence, dbase=dbase, grad_dbase=grad_dbase, base_jsize=base_jsize, tune=TRUE, pilot_len=3000, pilot_burnin=500, fun_exp=identity, parallel=TRUE, se_est=TRUE, verbose=FALSE)
            filename <- paste0('data/mixGaussian/mixGaussian_minlogMH_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',niter=',niter,',repno=',repno,'.rdata')
            save(x.d, scarat, Nmixture, modes, comp.sd, niter, setting.seed, run.seed, out, file=filename)
        })
    }
}
