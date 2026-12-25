# Missing information matrix for the Oakes standard errors in one pass over the response
# patterns (see src/missing_info.cpp), instead of two E-steps per parameter in SE.Oakes(). Used
# for models with Gaussian latent traits and category response items. The derivatives of the log
# trace lines and of the log latent density are numerical, so every itemtype is supported.
# Returns NULL if these are not finite, in which case SE.Oakes() is used
missing_info_onepass <- function(pars, L, est, gTheta, Prior, Data, J, itemloc, CUSTOM.IND,
                                 omp_threads, h){
    ncats <- itemloc[J + 1L] - 1L
    item <- rep(seq_len(J), diff(itemloc))
    info <- matrix(0, ncol(L), ncol(L))
    for(g in seq_along(pars)){
        gpars <- pars[[g]]
        Theta <- gTheta[[g]]
        trace <- function(x)
            computeItemtrace(pars=x, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                             omp_threads=omp_threads)
        itemtrace <- trace(gpars)
        npars <- sapply(gpars, function(x) length(x@par))
        # the k-th parameter is moved in all of the items at once
        dlogp <- array(0, c(nrow(Theta), ncats, max(npars[seq_len(J)])))
        for(k in seq_len(dim(dlogp)[3L])){
            items <- which(sapply(gpars[seq_len(J)], function(x) isTRUE(unname(x@est[k]))))
            if(!length(items)) next
            move <- function(d){
                for(i in items) gpars[[i]]@par[k] <- gpars[[i]]@par[k] + d
                trace(gpars)
            }
            cols <- item %in% items
            dlogp[ , cols, k] <- ((move(h) - move(-h)) / (2 * h * itemtrace))[ , cols]
        }
        gp <- gpars[[J + 1L]]
        logden <- function(par){
            gp@par <- par
            gp <- ExtractGroupPars(gp)
            mirt_dmvnorm(Theta[ , seq_along(gp$gmeans), drop=FALSE], gp$gmeans, gp$gcov, log=TRUE)
        }
        dlogg <- matrix(0, nrow(Theta), length(gp@par))
        for(k in which(gp@est)){
            d <- replace(numeric(length(gp@par)), k, h)
            dlogg[ , k] <- (logden(gp@par + d) - logden(gp@par - d)) / (2 * h)
        }
        if(any(!is.finite(dlogp)) || any(!is.finite(dlogg))) return(NULL)
        first <- sapply(gpars, function(x) x@parnum[1L])
        cols <- first[1L]:max(gp@parnum)
        first <- as.integer(first - first[1L])
        info[cols, cols] <- .Call('missingInfo', itemtrace, Prior[[g]], Data$tabdatalong,
                                  as.numeric(Data$Freq[[g]]), dlogp, item - 1L,
                                  first[seq_len(J)], npars[seq_len(J)], dlogg, first[J + 1L])
    }
    L <- as.matrix(L[ , est, drop=FALSE])
    crossprod(L, info %*% L)
}
