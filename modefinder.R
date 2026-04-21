## given the log density, find the local modes via gradient ascent

modefinder <- function(initpts, obj, Dobj, algorithm, learnrate, tol=1e-5, distinguish=1e-2, maxiter=10000) {
    ## initpos: a matrix whose rows specify the points from which the gradient ascent algorithm initiates
    ## obj: the objective function to find the local modes for (the log density function)
    ## Dobj: the gradient of the objective function
    ## algorithm: search algorithm to be used. Either "Adam" or "GA" (plain gradient ascent). Default is "GA"
    ## leanrate: learning rate (default is 0.001 for Adam and 0.01 for GA)
    ## tol: the tolerance to determine convergence
    ## distinguish: if the distance between a pair of modes found is less than `distinguish`, identify them as a single mode
    ## maxiter: max iteration number for gradient ascent

    if (is.null(dim(initpts))) {
        stop("'initpts' should be a matrix with each row giving an initial condition for mode search.")
    }

    space_dim <- dim(initpts)[2]
    ninit <- dim(initpts)[1]

    GA <- function(x) {
        # gradient ascent algorithm
        n <- 0
        conv <- FALSE
        repeat{
            n <- n+1
            val <- obj(x)
            x <- x + learnrate * Dobj(x)
            if (abs(val - obj(x)) < tol) { conv <- TRUE; break }
            if (n == maxiter) { break }
        }
        return(list(x=x, conv=conv))
    }

    Adam <- function(x) {
        beta1 <- 0.9
        beta2 <- 0.999
        epsilon <- 1e-8
        momentum <- 0 
        momentum2 <- 0 # second moment of momentum
        n <- 0
        conv <- FALSE
        repeat{
            n <- n+1
            val <- obj(x)
            momentum <- beta1 * momentum + (1-beta1) * Dobj(x)
            momentum2 <- beta2 * momentum2 + (1-beta2) * Dobj(x)^2
            bc_momentum <- momentum / (1-beta1^n) # bias corrected
            bc_momentum2 <- momentum2 / (1-beta2^n) # bias corrected
            x <- x + learnrate * bc_momentum / sqrt(bc_momentum2 + epsilon)
            if (abs(val - obj(x)) < tol) { conv <- TRUE; break }
            if (n == maxiter) { break }
        }
        return(list(x=x, conv=conv))
    }

    if (missing(algorithm)) { algorithm <- "GA" }
    
    if (algorithm == "Adam") {
        alg <- Adam
    } else if (algorithm == "GA") {
        alg <- GA
    } else {
        stop("algorithm should be 'Adam' or 'GA'.")
    }

    if (missing(learnrate)) {
        if (algorithm == "Adam") {
            learnrate <- 0.001
        }
        if (algorithm == "GA") {
            learnrate <- 0.01
        }
    }

    mode_id <- 0
    mode_mapping <- rep(NA, ninit)
    modes_found <- matrix(NA, ninit, space_dim)
    for (i in 1:ninit) {
        this_mode <- alg(initpts[i,])
        if (this_mode$conv) {
            mode_id <- mode_id + 1
            modes_found[mode_id,] <- this_mode$x
            mode_mapping[mode_id] <- i
        }
    }

    if (mode_id == 0) { stop("No local modes found.") }

    n_modes_found <- mode_id # number of modes found (including possible duplicates) 
    unique_modes <- matrix(NA, n_modes_found, space_dim)
    n_unique <- 1 # number of unique modes
    unique_modes[1,] <- modes_found[1,,drop=FALSE]
    unique_mode_mapping <- rep(NA, n_modes_found)
    rowno <- 1
    unique_mode_mapping[1] <- 1
    repeat{
        rowno <- rowno + 1
        if (rowno > n_modes_found) { break }
        new_mode <- TRUE
        for (i in 1:n_unique) {
            if (sum((unique_modes[i,] - modes_found[rowno,])^2) < distinguish^2) {
                new_mode <- FALSE # the mode is not a new one
                unique_mode_mapping[rowno] <- i
                break
            }
        }
        if (new_mode) {
            n_unique <- n_unique + 1
            unique_modes[n_unique,] <- modes_found[rowno,,drop=FALSE]
            unique_mode_mapping[rowno] <- n_unique
        }
    }

    return(list(modes=unique_modes[1:n_unique,,drop=FALSE], pts_basin=initpts[mode_mapping[1:n_modes_found],,drop=FALSE], mapping=unique_mode_mapping)) # modes: unique modes found, pts_basin: initial points that led to successful search of a mode via gradient ascent, mapping: the vector of unique mode identifiers, reached by the points in pts_basin
}
