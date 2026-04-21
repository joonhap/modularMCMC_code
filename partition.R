## An algorithm that partitions the space approximately based on the basins of convergence following the gradients

get_partition <- function(x, ref_points, pts_modes_mapping) {
    ## x: the point for which the partition is to be found
    ## ref_points: reference points for defining compartments based on the distances. This should be a matrix, with each row giving the location of a point.
    ## pts_modes_mapping: the mapping from the reference points to a corresponding mode

    ## find the initpts closest to the given x
    dists <- apply(ref_points, 1, function(ipt) { sum((ipt-x)^2) })
    return(pts_modes_mapping[which.min(dists)])
}

