source('leapfrog.R') # load the 'lf' function

HMCkernel <- function(x, jsize, njumps, gradlt, logtarget, partition) {
    # x: current state of the Markov chain
    # jsize: leapfrog step size
    # njumps: number of leapfrog jumps to obtain a candidate
    # gradlt: gradient of the log target
    # logtarget: log target density

    x.d <- length(x)
    U1 <- -logtarget(x) # initial potential energy
    v <- rnorm(x.d, 0, 1) # initial velocity
    K1 <- .5*sum(v*v)
    xvnew <- lf(x, v, gd=gradlt, jsize=jsize, njumps=njumps)
    xnew <- xvnew[1:x.d]; vnew <- xvnew[x.d+1:x.d]
    Unew <- -logtarget(xnew)
    Knew <- .5*sum(vnew*vnew)
    
    return(list(proposal = xnew, logMH = U1 + K1 - Unew - Knew))
}

