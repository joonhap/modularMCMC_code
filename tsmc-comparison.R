library(ggplot2)
library(gridExtra)
library(tidyr)
library(dplyr)
library(mvtnorm)
library(magrittr)
library(parallel)
theme_set(theme_bw()) # white ggplot background
sourcedir <- '' # change as needed

## run TSMC for the same set of settings
source(paste0(sourcedir, 'leapfrog.R'))
source(paste0(sourcedir, 'ATHMC.R'))
source(paste0(sourcedir, 'TSMC.R'))
x.d_vals <- c(1, 5, 10, 100)
scarat_vals <- c(1, 10, 100, 1000)
avail_cores <- detectCores()
filenamecore_tsmc <- 'data/tsmc/tsmc_'
nparticle <- 20000
for (scarat in 100) { ## scarat_vals) {  ### NOTE: CHANGE THIS BACK
    for (x.d in 5) { ## x.d_vals) {  ### NOTE: CHANGE THIS BACK
        Nmixture <- 2
        comp.sd <- .1 * c(1, scarat^(1/x.d))

        source('mixture_normal.R', local=TRUE)

        sigma_base <- 20 # the base distribution for simulated tempering is N(0, sigma_base^2)
        base_gen <- function() { rnorm(x.d, 0, sd=sigma_base) }
        dbase <- function(x) { -0.5 * x.d * log(2*pi) - x.d * log(sigma_base) - 0.5 * sum(x * x) / sigma_base^2 }
        grad_dbase <- function(x) { -x / sigma_base^2 }

        nreps <- 40 # number of replications
        sapply(1:nreps, function(repno) { 
            run.seed <- 698753+29372*x.d+29847*repno+98092*Nmixture
            set.seed(run.seed)
            tsmc_out <- ATSMC(target, gd.target, sumstat=closest_mode, base_gen=base_gen, base_lpdf=dbase, base_glpdf=grad_dbase, nparticle=nparticle, adaptune=TRUE, targetESSratio=0.5, lfstepsize=10, n_lfsteps=10, MCMCsteps=5, return_all=FALSE, verbose=FALSE, parallel=TRUE) 
            filename <- paste0('data/tsmc/tsmc_mixGaussian_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',nparticle=',nparticle,',repno=',repno,'.rdata')
            save(x.d, scarat, Nmixture, modes, comp.sd, nparticle, run.seed, tsmc_out, file=filename)
        })
    }
}
