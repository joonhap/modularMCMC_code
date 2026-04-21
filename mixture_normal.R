## a probability distribution with a mixture of N normal distributions on an arbitrary dimension
## The following variables should be defined in advance.
## x.d : the dimension of the target density
## Nmixture : the number of mixture component
## comp.sd: the sd of each mixture component of the target density (a vector of length Nmixture)
set.seed(1849812)
modes <- matrix(runif(x.d*Nmixture, min=-10, max=10), Nmixture, x.d)
# the standard deviation of each component is scaled such that the average squared ...
# ... between the modes remains the same across various values of x.d
target <- function(x, give_log=TRUE) { # target denstiy
    if (x.d != length(x)) {
        stop("the length of x does not equal the specificed dimension (x.d)") }
    lpdfs <- sapply(1:Nmixture, function(ii) -sum((modes[ii,]-x)^2)/(2*comp.sd[ii]^2) - x.d/2*log(2*pi) - x.d*log(comp.sd[ii]))
    maxlpdf <- max(lpdfs)
    lmixpdf <- maxlpdf + log(sum(exp(lpdfs-maxlpdf))) - log(Nmixture)
    return(ifelse(give_log, lmixpdf, exp(lmixpdf)))
}

gd.target <- function(x) { # gradient of the log of the target density
    if (x.d != length(x)) stop("the length of x does not equal the specificed dimension (x.d)")
    lpdfs <- sapply(1:Nmixture, function(ii) -sum((modes[ii,]-x)^2)/(2*comp.sd[ii]^2) - x.d/2*log(2*pi) - x.d*log(comp.sd[ii]))
    return(apply(rbind(sapply(1:Nmixture, function(nm) -(x-modes[nm,])/comp.sd[nm]^2/
            sum(exp(lpdfs-lpdfs[nm])))), 1, sum))
}

## name the mode that a point is closest to
closest_mode <- function(x) {
    dists <- apply(modes, 1, function(v) sum((x-v)^2))
    return(which.min(dists))
}
