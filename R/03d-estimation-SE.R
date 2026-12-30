# Steps used by ESTIMATION() to compute the information matrix (see est_run_EM() for run and setup)

# ESTIMATE with the information matrix and standard errors added. The SEs of models fitted with
# MHRM.group() were already obtained by est_run_MHRM()
est_SE <- function(run, setup, Data, opts){
    ESTIMATE <- run$ESTIMATE
    stochastic <- opts$method %in% c('MHRM', 'MIXED', 'SEM')
    SEMconv <- NA
    sampling_info <- NULL
    if(opts$verbose && !stochastic && !(opts$SE.type %in% c('complete', 'Oakes')))
        catf('\n\nCalculating information matrix...\n')
    if(opts$SE.type %in% c('complete', 'Oakes') && opts$method %in% c('EM', 'QMCEM', 'AQEM')){
        opts$times$start.time.SE <- ESTIMATE$start.time.SE
        info <- -ESTIMATE$hess
        if(!is.null(ESTIMATE$meat)){
            opts$SE.type <- 'sandwich'
            acov <- try(solve(info), silent=TRUE)
            if(!is(acov, 'try-error')){
                sampling_info <- list(bread=acov, scores=attr(ESTIMATE$meat, 'scores'))
                robust <- try(solve(acov %*% ESTIMATE$meat %*% acov), silent=TRUE)
                info[] <- if(is(robust, 'try-error')) NA else (robust + t(robust)) / 2
            }
        }
        ESTIMATE <- loadESTIMATEinfo(info=info, ESTIMATE=ESTIMATE, constrain=setup$constrain,
                                     warn=opts$warn)
    } else if(opts$SE.type == 'SEM' && opts$method == 'EM'){
        tmp <- est_SE_SEM(run, setup, Data=Data, opts=opts)
        ESTIMATE <- tmp$ESTIMATE
        SEMconv <- tmp$SEMconv
    } else if(opts$SE.type == 'numerical' && opts$method == 'BL'){
        ESTIMATE <- loadESTIMATEinfo(info=-ESTIMATE$hess, ESTIMATE=ESTIMATE, constrain=setup$constrain,
                                     warn=opts$warn)
    } else if(opts$SE.type %in% c('Richardson', 'forward', 'central') &&
              !(opts$method %in% c('MHRM', 'SEM', 'MIXED'))){
        ESTIMATE <- SE.Numerical(pars=ESTIMATE$pars, Theta=ESTIMATE$Theta, theta=run$theta, PrepList=setup$PrepList, Data=Data,
                          dentype=opts$dentype, itemloc=setup$PrepList[[1L]]$itemloc, ESTIMATE=ESTIMATE,
                          constrain=setup$constrain, Ls=setup$Ls, specific=setup$oldmodel, sitems=run$sitems,
                          CUSTOM.IND=setup$CUSTOM.IND, EHPrior=ESTIMATE$Prior, warn=opts$warn, type=opts$SE.type,
                          delta=opts$delta, lrPars=ESTIMATE$lrPars, omp_threads=opts$omp_threads)
    } else if(opts$SE.type %in% c('MHRM', 'FMHRM') && opts$method == 'EM'){
        if(opts$dentype %in% c('EH', 'EHW'))
            stop('MHRM standard error methods not available when using empirical histograms', call.=FALSE)
        ESTIMATE <- MHRM.group(pars=run$pars, constrain=setup$constrain, Ls=setup$Ls,
                               PrepList=setup$PrepList, Data=Data,
                               list=est_MHRM_list(setup, opts, SE=TRUE, cand.t.var=NULL,
                                                  startlongpars=run$startlongpars),
                               DERIV=setup$DERIV, solnp_args=opts$solnp_args,
                               control=setup$control)
    } else if(any(opts$SE.type %in% c('crossprod', 'Louis', 'sandwich.Louis', 'sandwich')) &&
              !(opts$method %in% c('MHRM', 'SEM', 'MIXED'))){
        if(opts$method %in% c('QMCEM', 'MCEM')){
            if(opts$warn)
                warning(sprintf('SE.type not supported when using method = \"%s\"', opts$method),
                        call. = FALSE)
        } else {
            ESTIMATE <- SE.simple(PrepList=setup$PrepList, ESTIMATE=ESTIMATE, Theta=run$Theta, Data=Data,
                                  constrain=setup$constrain, Ls=setup$Ls, N=Data$N, type=opts$SE.type,
                                  CUSTOM.IND=setup$CUSTOM.IND, SLOW.IND=setup$SLOW.IND, warn=opts$warn,
                                  message=opts$message, complete=ESTIMATE$hess)
        }
    } else if(opts$SE.type == 'Fisher' && !(opts$method %in% c('MHRM', 'SEM', 'MIXED'))){
        if(run$logPrior != 0 && opts$warn)
            warning('Information matrix with the Fisher method does not
                        account for prior parameter distribution information', call.=FALSE)
        ESTIMATE <- SE.Fisher(PrepList=setup$PrepList, ESTIMATE=ESTIMATE, Theta=run$Theta, Data=Data,
                              constrain=setup$constrain, Ls=setup$Ls, full=opts$full,
                              CUSTOM.IND=setup$CUSTOM.IND, SLOW.IND=setup$SLOW.IND, warn=opts$warn,
                              omp_threads=opts$omp_threads)
    }
    ESTIMATE$cycles <- run$ESTIMATE$cycles
    ESTIMATE$Prior <- run$ESTIMATE$Prior
    ESTIMATE$Etable <- run$ESTIMATE$Etable
    list(ESTIMATE=ESTIMATE, opts=opts, SEMconv=SEMconv, sampling_info=sampling_info)
}

# supplemented EM algorithm
est_SE_SEM <- function(run, setup, Data, opts){
    ESTIMATE <- run$ESTIMATE
    SEMconv <- NA
    collectLL <- as.numeric(ESTIMATE$collectLL)
    collectLL <- exp(c(NA, collectLL) - c(collectLL, NA))
    from <- suppressWarnings(max(which(collectLL <= opts$SEM_from)))
    if(from < 1L) from <- 1L
    to <- min(which(collectLL >= opts$SEM_to))
    dontrun <- FALSE
    if(from == to){
        if(opts$warn)
            warning('SEM window is too small to compute information matrix.
                            Consider changing the starting values', call.=FALSE)
        dontrun <- TRUE
    }
    lengthsplit <- do.call(c, lapply(strsplit(names(ESTIMATE$correction), 'COV_'), length))
    lengthsplit <- lengthsplit + do.call(c, lapply(strsplit(names(ESTIMATE$correction), 'MEAN_'), length))
    is.latent <- lengthsplit > 2L
    if(!dontrun){
        if(ESTIMATE$cycles <= 10L)
            if(opts$warn)
                warning('Very few EM cycles performed. Consider decreasing TOL further to
                            increase EM iteration count or starting farther away from ML estimates by
                            passing the \'GenRandomPars = TRUE\' argument', call.=FALSE)
        estmat <- matrix(FALSE, length(ESTIMATE$correction), length(ESTIMATE$correction))
        DM <- estmat + 0
        diag(estmat) <- TRUE
        if(!opts$technical$parallel){
            ncores <- .mirtClusterEnv$ncores
            .mirtClusterEnv$ncores <- 1L
        }
        DM <- myLapply(1L:ncol(estmat), FUN=SE.SEM, estmat=estmat, pars=ESTIMATE$pars, constrain=setup$constrain, Data=Data,
                      list = list(NCYCLES=opts$NCYCLES, TOL=opts$SEtol, MSTEPTOL=opts$MSTEPTOL,
                                  nfactNames=setup$PrepList[[1L]]$nfactNames, theta=run$theta,
                                  itemloc=setup$PrepList[[1L]]$itemloc, keep_vcov_PD=opts$keep_vcov_PD,
                                  sitems=run$sitems, specific=run$specific, NULL.MODEL=opts$NULL.MODEL,
                                  nfact=setup$nfact, constrain=setup$constrain, verbose=opts$verbose,
                                  CUSTOM.IND=setup$CUSTOM.IND, SLOW.IND=setup$SLOW.IND, Moptim=ESTIMATE$Moptim,
                                  EHPrior=ESTIMATE$Prior, warn=opts$warn, dentype=opts$dentype,
                                  message=opts$message, full=opts$full, lrPars=run$lrPars, method=opts$method),
                      Theta=run$Theta, theta=run$theta, ESTIMATE=ESTIMATE, from=from, to=to,
                      DERIV=setup$DERIV, is.latent=is.latent, Ls=setup$Ls, PrepList=setup$PrepList,
                      solnp_args=opts$solnp_args, control=setup$control)
        SEMconv <- sapply(DM, function(x) all(attr(x, 'converged')))
        if(!all(SEMconv)){
            warning(sprintf(c('%i parameters did not converge in numerical SEM derivative.\n',
                            'Try using different starting values or passing GenRandomPars=TRUE'),
                            sum(!SEMconv)),
                    call.=FALSE)
            SEMconv <- FALSE
        } else SEMconv <- TRUE
        DM <- do.call(rbind, DM)
        if(!opts$technical$parallel)
            .mirtClusterEnv$ncores <- ncores
        ESTIMATE$pars <- reloadPars(longpars=ESTIMATE$longpars, pars=ESTIMATE$pars,
                                    ngroups=Data$ngroups, J=Data$nitems)
        DM[, is.latent] <- DM[is.latent, ]
        DM[is.latent, is.latent] <- 0
        info <- try(solve(-solve(ESTIMATE$hess) %*% solve(diag(ncol(DM)) - DM)), silent=TRUE)
        info[,is.latent] <- t(info[is.latent, ,drop=FALSE])
        if(opts$technical$symmetric) info <- (info + t(info)) / 2
        if(is(info, 'try-error')){
            if(opts$warn)
                warning('Information matrix in SEM could not be computed due to instability',
                        call.=FALSE)
        } else ESTIMATE <- loadESTIMATEinfo(info=info, ESTIMATE=ESTIMATE, constrain=setup$constrain,
                                            warn=opts$warn)
    }
    list(ESTIMATE=ESTIMATE, SEMconv=SEMconv)
}

# covariance matrix of the estimates, and checks of the information matrix
est_vcov <- function(ESTIMATE, opts){
    vcov <- matrix(NA, 1, 1)
    condnum <- secondordertest <- NA
    if(opts$SE){
        information <- ESTIMATE$info
        if(!is.null(opts$technical$infoAsVcov)){
            vcov <- information
        } else if(ESTIMATE$fail_invert_info){
            secondordertest <- FALSE
        } else {
            isna <- is.na(diag(information))
            info <- information[!isna, !isna]
            vcov <- matrix(NA, ncol(information), ncol(information))
            rownames(vcov) <- colnames(vcov) <- colnames(information)
            vcov2 <- try(solve(info), silent=TRUE)
            vcov[!isna, !isna] <- vcov2
            if(!is(vcov2, 'try-error')){
                condnum <- kappa(info, exact=TRUE)
                secondordertest <- secondOrderTest(info)
            } else secondordertest <- FALSE
        }
    }
    list(vcov=vcov, condnum=condnum, secondordertest=secondordertest)
}
