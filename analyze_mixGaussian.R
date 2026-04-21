library(dplyr)
library(magrittr)

Nmixture <- 2
niter <- 20000
nparticle <- 20000
nreps <- 40

x.d_vals <- factor(c(1, 5, 10, 100))
scarat_vals <- factor(c(1, 10, 100, 1000))
method_list <- factor(c("modular ST", "PT", "TSMC"))
settings <- expand.grid(repno=1:nreps, x.d=x.d_vals, scarat=scarat_vals, method=method_list)

estimates <- settings %>% mutate(est=NA, lfsteps=NA, ntemps=NA) # est gives the probability that a draw is closer to mode 1 than to mode 2

## for modular simulated tempering
rowno <- 0
for (scarat in scarat_vals) {
    for (x.d in x.d_vals) {
        for (repno in 1:nreps) {
            rowno <- rowno + 1
        
            filename <- paste0('data/mixGaussian/mixGaussian_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',niter=',niter,',repno=',repno,'.rdata')
            load(filename)
            unnormalized <- out$compart_probs[,dim(out$compart_probs)[2]]
            
            modST_njumps <- 10 # number of leapfrog steps for each MCMC iteration for each chain
            modST_nbeta <- length(out$beta)
            prob <- unnormalized[1] / sum(unnormalized) # estimated mixture probability for mode 1

            comp.sd <- .1 * c(1, scarat^(1/x.d))
            source('mixture_normal.R')

            if (x.d==1 && scarat%in%c(100,1000)) { # cases where two modes have non-negligible overlap
                estimates[rowno, "est"] <- prob + (1-prob) * pnorm(mean(modes), mean=modes[2,], sd=comp.sd[2], lower.tail=(modes[1,]<modes[2,]))
            } else { # in all other cases, the two modes are well separated
                estimates[rowno, "est"] <- prob
            }
            estimates[rowno, "lfsteps"] <- Nmixture * modST_nbeta * niter * modST_njumps
            estimates[rowno, "ntemps"] <- length(out$beta)
        }
    }
}

## for adaptive parallel tempering
for (scarat in scarat_vals) {
    for (x.d in x.d_vals) {
        for (repno in 1:nreps) {
            rowno <- rowno + 1

            filename <- paste0('data/pt/pt_mixGaussian_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',niter=',niter,',repno=',repno,'.rdata')
            load(filename)
            sumstat_bottomchain <- sapply(pt_out$sumstat, function(x) x[1])

            estimates[rowno, "est"] <- mean(sumstat_bottomchain==1)
            estimates[rowno, "lfsteps"] <- pt_out$cumnjump[length(pt_out$cumnjump)]
            estimates[rowno, "ntemps"] <- pt_out$tempseq[[length(pt_out$tempseq)]] |> length()
        }
    }
}

## for tempered SMC
for (scarat in scarat_vals) {
    for (x.d in x.d_vals) {
        for (repno in 1:nreps) {
            rowno <- rowno + 1

            filename <- paste0('data/tsmc/tsmc_mixGaussian_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',nparticle=',nparticle,',repno=',repno,'.rdata')
            load(filename)
            TSMC_nlfsteps <- 10 # number of leapfrog steps per MCMC step per temp level per particle
            TSMC_MCMCsteps <- 5 # number of MCMC steps per temp level per particle
            TSMC_nbeta <- length(tsmc_out$invtemp_schedule) # number of temp levels

            estimates[rowno, "est"] <- sum(tsmc_out$weights[tsmc_out$particles==1])
            estimates[rowno, "lfsteps"] <- niter * TSMC_nlfsteps * TSMC_MCMCsteps * (TSMC_nbeta-2)
            estimates[rowno, "ntemps"] <- tsmc_out$invtemp_schedule |> length()
        }
    }
}

## save(estimates, file="data/prob_estimates_mixGaussian.rdata")

load(file="data/prob_estimates_mixGaussian.rdata")

summaries <- estimates |> group_by(method, x.d, scarat) |> summarize(mean=mean(est), sd=sd(est), meanLFsteps=mean(lfsteps), mean_ntemps=mean(ntemps), sd_ntemps=sd(ntemps))

library(ggplot2)

## Main comparison plot

exact_estimates <- expand.grid(x.d=x.d_vals, scarat=scarat_vals) %>% mutate(val=0.5)
x.d <- 1
for (scarat in c(100,1000)) {
    comp.sd <- .1 * c(1, scarat^(1/x.d))
    source('mixture_normal.R')
    exact_estimates[exact_estimates$x.d==1 & exact_estimates$scarat==scarat,"val"] <- 0.5 * (1+pnorm(mean(modes), mean=modes[2,], sd=comp.sd[2], lower.tail=(modes[1,]<modes[2,])))
}

x.d_names <- paste0("d = ", x.d_vals)
names(x.d_names) <- x.d_vals
scarat_names <- paste0("scale ratio = ", scarat_vals)
names(scarat_names) <- scarat_vals

g <- ggplot(data=estimates) + geom_boxplot(aes(x=method, y=est), linewidth=0.3, outlier.size=0.5) + geom_hline(data=exact_estimates, aes(yintercept=val), linetype="dashed", linewidth=0.3) + facet_grid(rows=vars(x.d), cols=vars(scarat), labeller=labeller(x.d=x.d_names, scarat=scarat_names)) + ylab("Estimated expectation")

ggsave(filename="../report/figure/comparison_mixGaussian.pdf", g, width=8, height=7)


