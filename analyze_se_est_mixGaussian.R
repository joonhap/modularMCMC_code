## Run modularized Hamiltonian Monte Carlo with simulated tempering

## x.d: dimension of the space
## scarat: scale ratio

library(dplyr)
library(magrittr)

x.d_vals <- c(1, 5, 10, 100)
scarat_vals <- c(1, 10, 100, 1000)
settings <- expand.grid(x.d=x.d_vals, scarat=scarat_vals)

summaries <- settings %>% mutate(mean=NA, sd=NA, se=NA)

rowno <- 0
for (scarat in c(1, 10, 100, 1000)) {
    for (x.d in c(1, 5, 10, 100)) {
        rowno <- rowno + 1

        Nmixture <- 2
        niter <- 20000
        nreps <- 40

        probs <- sapply(1:nreps, function(repno) {
            filename <- paste0('data/mixGaussian/mixGaussian_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',niter=',niter,',repno=',repno,'.rdata')
            load(filename)
            unnormalized <- out$compart_probs[,dim(out$compart_probs)[2]]
            unnormalized / sum(unnormalized)
        })

        se_compprob <- sapply(1:nreps, function(repno) {
            filename <- paste0('data/mixGaussian/mixGaussian_x.d=',x.d,',Nmixture=',Nmixture,',scarat=',scarat,',niter=',niter,',repno=',repno,'.rdata')
            load(filename)
            out$se_compprob[1]
        })

        cat("x.d=",x.d,", scarat=",scarat, ", mean(probs)", mean(probs[1,]), ", sd(probs)", sd(probs[1,]), ", se_compprob", mean(se_compprob), "\n")

        summaries[rowno, "mean"] <- mean(probs[1,])
        summaries[rowno, "sd"] <- sd(probs[1,])
        summaries[rowno, "se"] <- mean(se_compprob)
    }
}

summaries <- summaries %>% mutate(x.d=factor(x.d, levels=x.d_vals), scarat=factor(scarat, levels=scarat_vals))

library(ggplot2)

<<<<<<< HEAD
gg_se_sd <- ggplot(summaries, aes(x=x.d)) + geom_line(aes(y=se, group=scarat)) + geom_point(aes(y=se)) + geom_line(aes(y=sd, group=scarat), linetype='dotted') + geom_point(aes(y=sd)) + facet_grid(cols=vars(scarat)) + ggtitle("Scale ratio") + xlab("dimension (d)") + ylab("Standard error") + theme_bw() + theme(plot.title=element_text(size=10))
=======
gg_se_sd <- ggplot(summaries, aes(x=x.d)) + geom_line(aes(y=se, group=scarat)) + geom_point(aes(y=se)) + geom_line(aes(y=sd, group=scarat), linetype='dotted') + geom_point(aes(y=sd)) + facet_grid(cols=vars(scarat)) + ggtitle("Scale ratio") + xlab("dimension (d)") + ylab("Standard error") + theme_bw() + theme(plot.title=element_text(size=10)) + ylim(0,NA)
>>>>>>> 74989204a4bf53aac8b8887c58bbafc094af1914

ggsave("../report/figure/mixGaussian_se.pdf", gg_se_sd, width=8, height=2.5)


