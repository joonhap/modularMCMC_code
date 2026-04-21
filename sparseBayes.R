## Sparse Bayesian regression
## Y_i = X_i beta + epsilon_i, epsilon_i ~ N(0,1), where beta \in R^d
## Spike-and-slab prior for beta: w * N(0,sigma1^2) + (1-w) * N(0,sigma2^2)
nobs <- 100 # number of observations
ncvr <- 30 # number of covariates
set.seed(872983)
X <- matrix(rnorm(nobs*ncvr), nobs, ncvr)
sddiff <- 0
X[,2] <- X[,1] + sddiff*rnorm(nobs) # create collinearity
sigma1 <- 10 # std. dev. for the "slab" component of the prior for entries of beta
sigma2 <- 1 # std. dev. for the "spike" component of the beta prior
betaT <- numeric(ncvr) # true linear coefficient vector
nTcvr <- 4 # number of true covariates
betaT[1:nTcvr] <- c(10, 15, -10, -15)
errsig <- 1 # std dev of random error, Note: 
ydata <- c(X%*%betaT + errsig*rnorm(nobs)) # observed y
XTX <- t(X)%*%X
XTy <- t(X)%*%ydata
## parameter transformation: b = R %*% beta
w <- 1e-4
Omega <- XTX/errsig^2+1/sigma1^2*diag(ncvr) # approximate Hessian matrix
OmegaEigval <- eigen(Omega)$values
OmegaEigvec <- eigen(Omega)$vectors
R <- diag(sqrt(OmegaEigval)) %*% t(OmegaEigvec) # t(R)%*%R = Omega
Rinv <- OmegaEigvec %*% diag(1/sqrt(OmegaEigval))
Rinvt <- t(Rinv)
target <- function(param, give_log=TRUE) {
    if (length(param)!=ncvr) {
        stop("The length of 'param' should be equal to the number covariates.")
    }
    beta <- Rinv %*% param
    logbetaprior <- sum(sapply(1:ncvr, function(j) {
        logd1 <- -beta[j]^2/(2*sigma1^2) - log(sigma1)
        logd2 <- -beta[j]^2/(2*sigma2^2) - log(sigma2)
        maxlogd <- max(logd1, logd2)
        log(w * exp(logd1 - maxlogd) + (1-w) * exp(logd2 - maxlogd)) + maxlogd # take exp after subtracting maxlogd for numerical stability
    }))
    logd <- logbetaprior - (1/2/errsig^2)*sum((ydata - X%*%beta)^2) 
    return(ifelse(give_log, logd, exp(logd)))
}
prior <- function(param, give_log=TRUE) {
    beta <- Rinv %*% param
    logbetaprior <- sum(sapply(1:ncvr, function(j) {
        logd1 <- -beta[j]^2/(2*sigma1^2) - log(sigma1)
        logd2 <- -beta[j]^2/(2*sigma2^2) - log(sigma2)
        maxlogd <- max(logd1, logd2)
        log(w * exp(logd1 - maxlogd) + (1-w) * exp(logd2 - maxlogd)) + maxlogd # take exp after subtracting maxlogd for numerical stability
    }))
    return(ifelse(give_log, logbetaprior, exp(logbetaprior)))
}
lik <- function(param, give_log=TRUE) {
    beta <- Rinv %*% param
    loglik <- - (1/2/errsig^2)*sum((ydata - X%*%beta)^2) 
    return(ifelse(give_log, loglik, exp(loglik)))
}
gd.target <- function(param) {
    beta <- Rinv %*% param
    gdLogbetaprior <- -sapply(1:ncvr, function(j) {
        logd1 <- -beta[j]^2/(2*sigma1^2) - log(sigma1)
        logd2 <- -beta[j]^2/(2*sigma2^2) - log(sigma2)
        maxlogd <- max(logd1, logd2)
        (w*exp(logd1-maxlogd)*beta[j]/sigma1^2 + (1-w)*exp(logd2-maxlogd)*beta[j]/sigma2^2) / (w*exp(logd1-maxlogd) + (1-w)*exp(logd2-maxlogd))
    })
    gd_l_beta <- c(XTy - XTX%*%beta)/errsig^2 + gdLogbetaprior # partial logdensity / partial beta
    return(c(Rinvt %*% gd_l_beta))
}

