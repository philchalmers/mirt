# Observed information by Louis' (1982) formula from MH-RM draws at fixed parameter values: the average
# complete-data information minus the covariance of the complete-data gradient across draws.
# When persons are independent the covariance is estimated within blocks of persons and then added up,
# which has a much smaller Monte Carlo error than using the gradient of the complete sample

# data and parameter objects for each block of persons, or NULL when the sample can not be split.
# Only valid while the parameters do not change
MHRM_blocks <- function(pars, lrPars, gstructgrouppars, gtheta, J, independent, nblocks = 25L){
    N <- sapply(gtheta, nrow)
    nblocks <- min(nblocks, floor(N / 5))
    if(!independent || nblocks < 2L) return(NULL)
    ids <- lapply(N, function(n) rep_len(seq_len(nblocks), n))
    lapply(seq_len(nblocks), function(b){
        rows <- lapply(ids, function(id) which(id == b))
        for(g in seq_along(pars)){
            pars[[g]] <- crm_subset_rows(pars[[g]], rows[[g]])
            for(i in seq_len(J)){
                pars[[g]][[i]]@dat <- pars[[g]][[i]]@dat[rows[[g]], , drop=FALSE]
                if(nrow(pars[[g]][[i]]@fixed.design) > 1L)
                    pars[[g]][[i]]@fixed.design <- pars[[g]][[i]]@fixed.design[rows[[g]], , drop=FALSE]
            }
        }
        if(length(lrPars)){
            lrPars@X <- lrPars@X[rows[[1L]], , drop=FALSE]
            lrPars@mus <- lrPars@mus[rows[[1L]], , drop=FALSE]
            gstructgrouppars[[1L]]$gmeans <- gstructgrouppars[[1L]]$gmeans[rows[[1L]], , drop=FALSE]
        }
        list(rows=rows, pars=pars, lrPars=lrPars, gstructgrouppars=gstructgrouppars,
             OffTerm=matrix(0, max(lengths(rows)), J))
    })
}

# batches is a list with, for each batch of consecutive draws, the number of draws (n) and the sums of
# the information minus the squared gradients (H) and of the gradients (G, one row per block of persons)
MHRM_information <- function(batches){
    n <- sum(sapply(batches, function(x) x$n))
    G <- Reduce(`+`, lapply(batches, function(x) x$G)) / n
    Reduce(`+`, lapply(batches, function(x) x$H)) / n + crossprod(G)
}

# largest relative Monte Carlo error of the standard errors, from the variation between batches
MHRM_SE_error <- function(batches){
    n <- sum(sapply(batches, function(x) x$n))
    G <- Reduce(`+`, lapply(batches, function(x) x$G)) / n
    acov <- try(solve(MHRM_information(batches)), silent=TRUE)
    if(is(acov, 'try-error')) return(Inf)
    v <- diag(acov)
    if(any(!is.finite(v)) || any(v <= 0)) return(Inf)
    # delta method: the change in diag(acov) from a change in the information
    info <- lapply(batches, function(x) (x$H + crossprod(x$G, G) + crossprod(G, x$G)) / x$n)
    center <- Reduce(`+`, info) / length(info)
    dv <- matrix(sapply(info, function(x) rowSums((acov %*% (x - center)) * acov)), length(v))
    err <- sqrt(rowSums(dv^2) / (ncol(dv) - 1L) / ncol(dv))
    max(err / (2 * v))
}
