## leapfrog function with velocity reflection
## The lower and upper bound for each variable should be given (could be +-Inf if there are no constraints).
## to ensure time reversibility, the velocity reflection step is inserted between the two consecutive half-step updates of p.
lf <- function(x, p, gd, jsize, njumps, massInv=1, temperature=1, bounds=NULL) {
    ## x, p: initial position and momentum
    ## gd: gradient of log target density (R function)
    ## jsize: leapfrog step size, njumps: number of leapfrog jumps
    ## massInv: mass-inverse matrix (currently assumes it is a scalar or a vector of diagonal entries)
    ## temperature: temperature value alpha. The potential function U is replaced by (1/alpha)*U
    ## ... diagonal vector and defined as the vector of diagonal entries)
    ## bounds: each column gives the lower (first row) and the upper (second row) bounds for each variable.
    x.d <- length(x)
    if (is.null(bounds)) {
        bounds <- rbind(rep(-Inf, x.d), rep(Inf, x.d))
    }
    x <- x + .5*jsize*massInv*p
    j <- 0
    repeat {
        j <- j+1
        if (j >= njumps) break
        p <- p + .5*jsize*gd(x)/temperature
        p[which(x<bounds[1,])] <- abs(p[which(x<bounds[1,])]) # velocity reflection at the boundaries
        p[which(x>bounds[2,])] <- -abs(p[which(x>bounds[2,])])
        p <- p + .5*jsize*gd(x)/temperature
        x <- x + jsize*massInv*p
    }
    p <- p + .5*jsize*gd(x)/temperature
    p[which(x<bounds[1,])] <- abs(p[which(x<bounds[1,])]) # velocity reflection at the boundaries
    p[which(x>bounds[2,])] <- -abs(p[which(x>bounds[2,])])
    p <- p + .5*jsize*gd(x)/temperature
    x <- x + .5*jsize*massInv*p
    return(c(x,p))
}


## TODO: CHECK: A better approach could be as follows: Update in the order p-x-x-p, and insert the momentum reflection step in between the two x-updates. This modification may circumvent the issue that the gradient of log target density might not be defined outside the interval constraints. Moreover, negating the momentum in between the two x-updates ensures that at the end of each full leapfrog step, all x-coordinates are within the boundaries. (NOW IMPLEMENTED BELOW AS lf_alternative())

lf_alternative <- function(x, p, gd, jsize, njumps, massInv=1, temperature=1, bounds=NULL) {
    ## x, p: initial position and momentum
    ## gd: gradient of log target density (R function)
    ## jsize: leapfrog step size, njumps: number of leapfrog jumps
    ## massInv: mass-inverse matrix (currently assumes it is a scalar or a vector of diagonal entries)
    ## temperature: temperature value alpha. The potential function U is replaced by (1/alpha)*U
    ## ... diagonal vector and defined as the vector of diagonal entries)
    ## bounds: each column gives the lower (first row) and the upper (second row) bounds for each variable.
    x.d <- length(x)
    if (is.null(bounds)) {
        bounds <- rbind(rep(-Inf, x.d), rep(Inf, x.d))
    }
    p <- p + .5*jsize*gd(x)/temperature
    j <- 0
    repeat {
        j <- j+1
        if (j >= njumps) break
        x <- x + .5*jsize*massInv*p
        p[which(x<bounds[1,])] <- abs(p[which(x<bounds[1,])]) # velocity reflection at the boundaries
        p[which(x>bounds[2,])] <- -abs(p[which(x>bounds[2,])])
        x <- x + .5*jsize*massInv*p
        p <- p + jsize*gd(x)/temperature
    }
    x <- x + .5*jsize*massInv*p
    p[which(x<bounds[1,])] <- abs(p[which(x<bounds[1,])]) # velocity reflection at the boundaries
    p[which(x>bounds[2,])] <- -abs(p[which(x>bounds[2,])])
    x <- x + .5*jsize*massInv*p
    p <- p + .5*jsize*gd(x)/temperature
    return(c(x,p))
}



## leapfrog function without reflection
lf_vanilla <- function(x, p, gd, jsize, njumps, massInv=1, temperature=1) {
    ## x, p: initial position and momentum
    ## gd: gradient of log target density (R function)
    ## jsize: leapfrog step size, njumps: number of leapfrog jumps
    ## massInv: mass-inverse matrix (currently assumes it is a scalar or a vector of diagonal entries)
    ## temperature: temperature value alpha. The potential function U is replaced by (1/alpha)*U
    ## ... diagonal vector and defined as the vector of diagonal entries)
    x <- x + .5*jsize*massInv*p
    j <- 0
    repeat {
        j <- j+1
        if (j >= njumps) break
        p <- p + jsize*gd(x)/temperature
        x <- x + jsize*massInv*p
    }
    p <- p + jsize*gd(x)/temperature
    x <- x + .5*jsize*massInv*p
    return(c(x,p))
}
