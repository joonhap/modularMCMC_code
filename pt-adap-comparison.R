## Numerical experiments of parallel tempering using a new adaptive tuning scheme for the number of parallel chains
library(ggplot2)
library(gridExtra)
library(tidyr)
library(dplyr)
library(mvtnorm)
library(magrittr)
library(parallel)
theme_set(theme_bw()) # white ggplot background
sourcedir <- '' # change as needed

source(paste0(sourcedir, "leapfrog.R"))
source(paste0(sourcedir, "ATHMC.R"))
source(paste0(sourcedir, "pt.R"))

x.d_vals <- c(1, 5, 10, 100)
scarat_vals <- c(1, 10, 100, 1000)
avail_cores <- detectCores()
niter <- 20000
for (scarat in scarat_vals) {
    for (x.d in x.d_vals) {
        Nmixture <- 2
        comp.sd <- .1 * c(1, scarat^(1/x.d))

        source('mixture_normal.R', local=TRUE)

        nreps <- 40 # number of replications
        mclapply(1:nreps, function(repno) { 
            run.seed <- 698753+29372*x.d+29847*repno+98092*Nmixture
            set.seed(run.seed)
            xinit <- modes[1,] + rnorm(x.d) # start from a neighborhood of the first mode
            search_center <- rep(0, x.d)
            search_scale <- 20
            ntemp <- 15 # initial number of temperature levels (parallel chains)
            maxtemp <- 10 # initial value of the highest temperature
            pt_out <- apt(xinit, target, gd.target, niter, maxtemp, ntemp, sumstat_fun=closest_mode, search_center=search_center, search_scale=search_scale, span=100, verbose=FALSE)
            filename <- paste0('data/pt/pt_mixGaussian_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',niter=',niter,',repno=',repno,'.rdata')
            save(x.d, scarat, Nmixture, modes, comp.sd, niter, run.seed, pt_out, file=filename)
        }, mc.cores=min(avail_cores, 20))
    }
}

