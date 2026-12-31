# Estimate a model nruns times from different random starting values.
# fun: function(technical) that estimates the model once
# Returns the model with the highest log-likelihood (or log-posterior when priors were used), or
# a list with all of the models when return_max = FALSE
estimate_nruns <- function(fun, nruns, return_max, Call, technical = list(), pars = NULL,
                           verbose = FALSE){
    if(!is.numeric(nruns) || length(nruns) != 1L || is.na(nruns) || nruns < 1 ||
       nruns != round(nruns))
        stop('nruns must be a positive integer', call.=FALSE)
    is_model <- function(x) isS4(x) && .hasSlot(x, 'Call')
    if(nruns == 1L){
        mods <- list(fun(technical))
    } else {
        warn <- !isFALSE(technical$warn)
        if(is.data.frame(pars) && warn)
            warning('Supplied starting values in pars are not randomized, so every run in ',
                    'nruns starts from the same values', call.=FALSE)
        seed <- technical$set.seed
        mods <- myLapply(seq_len(nruns), function(run, technical, seed){
            # a fixed seed would otherwise give the same starting values in every run
            if(!is.null(seed)) technical$set.seed <- seed + run - 1L
            if(run > 1L) technical$message <- FALSE # same as in the first run
            try(fun(technical), silent=TRUE)
        }, technical=technical, seed=seed, progress=verbose)
        dim(mods) <- NULL
        failed <- vapply(mods, is, logical(1L), class2='try-error')
        if(all(failed))
            stop('None of the runs could be estimated. The error in the first run was: ',
                 conditionMessage(attr(mods[[1L]], 'condition')), call.=FALSE)
        if(any(failed) && warn)
            warning(sum(failed), ' of the ', nruns, ' runs could not be estimated and were removed',
                    call.=FALSE)
        mods <- mods[!failed]
    }
    if(!is_model(mods[[1L]])) # e.g., pars = 'values'
        return(if(return_max) mods[[1L]] else mods)
    for(i in seq_len(length(mods))) mods[[i]]@Call <- Call
    if(!return_max) return(mods)
    LL <- vapply(mods, function(x) as.numeric(x@Fit$logLik)[1L], numeric(1L))
    logPrior <- vapply(mods, function(x) sum(x@Fit$logPrior), numeric(1L))
    if(verbose && nruns > 1L){
        cat('Model log-likelihoods:\n')
        print(round(LL, 4))
    }
    best <- which.max(LL + logPrior)
    mods[[if(length(best)) best else 1L]]
}
