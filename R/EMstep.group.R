EM.group <- function(pars, constrain, Ls, Data, PrepList, list, Theta, DERIV, solnp_args, control,
                     nconstrain=NULL, fixedEtable=NULL)
{
    verbose <- list$verbose
    lrPars <- list$lrPars
    hyper <- list$hyper
    hyper_change <- 0
    hyper_block <- hyper_blocks(hyper, pars=pars, constrain=constrain, nconstrain=nconstrain)
    nfact <- list$nfact
    if(list$dentype %in% c('EH', 'EHW') && nfact != 1L)
        stop('empirical histogram only available for unidimensional models', call.=FALSE)
    if(list$dentype == 'Davidian'){
        if(nfact != 1L)
            stop('Davidian curves estimation only availablae for unidimensional models', call.=FALSE)
        if(list$SE)
            stop('No standard error method currently supported for Davidian curves', call.=FALSE)
        J <- length(pars[[1L]]) - 1L
        for(g in seq_len(length(pars))){ # throw error if latent mean/var estimated TODO
            if(any(pars[[g]][[J+1L]]@est[1L:2L]))
                stop('Estimating Davidian mean-variance hyper-parameters is not currently supported',
                     call.=FALSE)
        }
    }
    NCYCLES <- list$NCYCLES
    TOL <- list$TOL
    CUSTOM.IND <- list$CUSTOM.IND
    dentype <- list$dentype
    itemloc <- list$itemloc
    ngroups <- length(pars)
    specific <- list$specific
    sitems <- list$sitems
    theta <- list$theta
    full <- list$full
    J <- length(itemloc) - 1L
    nfullpars <- 0L
    estpars <- c()
    prodlist <- PrepList[[1L]]$prodlist
    method <- list$method
    QMC.type <- list$QMC.type
    QMC <- method == 'QMCEM'
    MC <- method == 'MCEM'
    AQ <- method == 'AQEM'
    qmc_reweight <- QMC && (full || dentype %in% c('mixture', 'custom', 'Davidian') ||
                            !is.null(list$customPriorFun))
    for(g in seq_len(ngroups)){
        for(i in seq_len(J+1L)){
            nfullpars <- nfullpars + length(pars[[g]][[i]]@par)
            estpars <- c(estpars, pars[[g]][[i]]@est)
        }
        if(length(lrPars)){
            nfullpars <- nfullpars + length(lrPars@par)
            estpars <- c(estpars, lrPars@est)
        }
    }
    listpars <- vector('list', ngroups)
    for(g in seq_len(ngroups)){
        listpars[[g]] <- list()
        for(i in seq_len(J + 1L)){
            listpars[[g]][[i]] <- pars[[g]][[i]]@par
        }
        if(length(lrPars))
            listpars[[g]][[i+1L]] <- lrPars@par
    }
    index <- seq_len(nfullpars)
    longpars <- rep(NA,nfullpars)
    latent_longpars <- logical(nfullpars)
    ind1 <- 1L
    for(g in seq_len(ngroups)){
        for(i in seq_len(J+1L)){
            ind2 <- ind1 + length(pars[[g]][[i]]@par) - 1L
            longpars[ind1:ind2] <- pars[[g]][[i]]@par
            if(i == (J+1L)) latent_longpars[ind1:ind2] <- TRUE
            ind1 <- ind2 + 1L
        }
        if(length(lrPars)){
            ind2 <- ind1 + length(lrPars@par) - 1L
            longpars[ind1:ind2] <- lrPars@par
            ind1 <- ind2 + 1L
        }
    }
    converge <- TRUE
    L <- Ls$L
    redun_constr <- Ls$redun_constr
    estindex_unique <- index[estpars & !redun_constr]
    if(any(attr(L, 'diag')[!estpars] > 0L) && !list$PLCI){
        redindex <- index[!estpars]
        stop('Constraint applied to fixed parameter(s) ',
             paste(paste0(redindex[attr(L, 'diag')[!estpars] > 0L]), ''), ' but should only be applied to
                 estimated parameters. Please fix!', call.=FALSE)
    }
    prior <- rlist <- r <- vector('list', ngroups)
    #make sure constrained pars are equal
    tmp <- Matrix::rowSums(L)
    tmp[tmp == 0L] <- 1L
    check <- as.numeric(L %*% longpars) / tmp
    longpars[estpars] <- check[estpars]
    LL <- LP <- 0
    LBOUND <- UBOUND <- c()
    for(g in seq_len(ngroups)){
        for(i in seq_len(J+1L)){
            LBOUND <- c(LBOUND, pars[[g]][[i]]@lbound)
            UBOUND <- c(UBOUND, pars[[g]][[i]]@ubound)
        }
        if(length(lrPars)){
            LBOUND <- c(LBOUND, lrPars@lbound)
            UBOUND <- c(UBOUND, lrPars@ubound)
        }
    }
    est <- c()
    for(g in seq_len(ngroups)){
       for(j in seq_len(J+1L))
           est <- c(est, pars[[g]][[j]]@est)
       if(length(lrPars)){
           tmp <- rep(FALSE, length(lrPars@est))
           names(tmp) <- names(lrPars@est)
           est <- c(est, tmp)
       }
    }
    lr_discrete <- length(lrPars) && list$dentype == 'discrete'
    if(lr_discrete) # updated together with the regression coefficients
        est[pars[[1L]][[J+1L]]@parnum] <- FALSE
    for(i in seq_len(length(constrain)))
        est[constrain[[i]][-1L]] <- FALSE
    if(list$dentype %in% c('Davidian', 'EHW')) # dont estimate mean/var for extrapolation
        est[names(est) %in% c('MEAN_1', 'COV_11')] <- FALSE
    est_lr <- length(lrPars) && any(lrPars@est)
    if(all(!est) && !est_lr && list$SE)
        stop('Computing ACOV matrix is meaningless when no parameters are estimated', call.=FALSE)
    names(longpars) <- names(est)
    if(list$Moptim != 'BFGS') {
        Moptim <- list$Moptim
    } else {
        Moptim <- if(all(c(LBOUND[est], UBOUND[est]) %in% c(-Inf, Inf))) 'BFGS' else 'nlminb'
    }
    # latent parameters have bounds but can be updated on their own, leaving the items to BFGS
    split_latent <- list$Moptim == 'BFGS' && Moptim == 'nlminb' && !length(control) &&
        is.null(fixedEtable) && !full && !AQ && dentype == 'Gaussian'
    if(Moptim == 'NR' && sum(est) > 300L && list$message)
        message('NR optimizer should not be used for models with a large number of parameters.
                Use the optimizer = \'BFGS\' or \'nlminb\' instead.')
    EMhistory <- matrix(NA, NCYCLES+1L, length(longpars))
    EMhistory[1L,] <- longpars
    ANY.PRIOR <- rep(FALSE, ngroups)
    if(length(prodlist) && !is.null(Theta))
        Theta <- prodterms(Theta, prodlist)
    if(dentype == 'bfactor'){
        Thetabetween <- thetaComb(theta=theta, nfact=nfact-ncol(sitems))
        for(g in seq_len(ngroups)){
            pars[[g]][[J+1L]]@BFACTOR <- TRUE
            pars[[g]][[J+1L]]@theta <- theta
            pars[[g]][[J+1L]]@Thetabetween <- Thetabetween
        }
        np <- ncol(Thetabetween)
        ns <- ncol(Theta) - np
        gp <- ExtractGroupPars(pars[[1L]][[J+1L]])
        gp$gmeans <- seq_len(length(gp$gmeans)) - 1L
        ind <- length(gp$gmeans)
        for(i in seq_len(length(gp$gmeans))){
            for(j in i:length(gp$gmeans)){
                gp$gcov[j,i] <- ind
                ind <- ind + 1L
            }
        }
        tmp <- gp$gcov[seq_len(np), seq_len(np)]
        tmp <- tmp[lower.tri(tmp, TRUE)]
        tmpmat <- matrix(0, ns, 2L)
        for(i in seq_len(ns))
            tmpmat[i, ] <- c(gp$gmeans[np + i], gp$gcov[np+i, np+i])
        for(g in seq_len(ngroups)){
            pars[[g]][[J+1L]]@bindex <- as.integer(c(gp$gmeans[seq_len(np)], tmp))
            pars[[g]][[J+1L]]@sindex = tmpmat
        }
    }
    gTheta <- gTheta0 <- vector('list', ngroups)
    if(QMC){
        qmc_Z0 <- QMC_quad(npts=list$quadpts, nfact=nfact, random.type=QMC.type)
        for(g in seq_len(ngroups)){
            ANY.PRIOR[g] <- any(sapply(pars[[g]], function(x) x@any.prior))
            gTheta0[[g]] <- qmc_Z0
        }
    } else {
        for(g in seq_len(ngroups)){
            ANY.PRIOR[g] <- any(sapply(pars[[g]], function(x) x@any.prior))
            gTheta0[[g]] <- gTheta[[g]] <- Theta
        }
    }
    if(AQ){
        # pattern-specific adaptive grids, starting from the latent density
        AQbase <- AQ_basegrid(npts=list$quadpts, nfact=nfact, prune=list$AQ_prune)
        AQrebuilt <- logical(NCYCLES)
        AQrefresh <- 0L
        AQstate <- vector('list', ngroups)
        for(g in seq_len(ngroups)){
            gp <- ExtractGroupPars(pars[[g]][[J+1L]])
            AQstate[[g]] <- AQ_initstate(gp, pat=which(Data$Freq[[g]] > 0))
            # start from the posterior modes and curvatures at the starting values
            AQstate[[g]] <- AQ_mode(AQstate[[g]], pars=pars[[g]], tabdata=Data$tabdatalong,
                                    gp=gp, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                    prodlist=prodlist, omp_threads=list$omp_threads,
                                    maxit=50L)
            gTheta[[g]] <- AQ_build(AQstate[[g]], base=AQbase, prodlist=prodlist,
                                    tabdata=Data$tabdatalong)
        }
        gTheta0 <- gTheta
    }
    gTheta <- updateTheta(npts=if(!MC) list$quadpts else list$MCEM_draws(1),
                          Theta0=gTheta0, draw=MC, method=method, nfact=nfact, pars=pars,
                          QMC.type=QMC.type, dentype=dentype, prodlist=prodlist)
    preMstep.longpars2 <- preMstep.longpars <- longpars
    is_SEM <- list$SE.type == 'SEM'
    accel <- 0; Mrate <- ifelse(is_SEM, 1, .4)
    Estep.time <- Mstep.time <- 0
    collectLL <- collectLP <- rep(NA, NCYCLES)
    hess <- matrix(0)
    Elist <- list()
    startMrate <- ifelse(Moptim == 'L-BFGS-B', 5L, 1L)
    longpars <- longpars_constrain(longpars=longpars, constrain=constrain,
                                   nconstrain=nconstrain)
    pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
    if(list$method == 'BL'){
        if(!is.null(hyper))
            stop('Hierarchical priors (HYPER = ...) are not supported for method = \'BL\'',
                 call.=FALSE)
        start <- proc.time()[3L]
        lower <- LBOUND[est]; upper <- UBOUND[est]
        Moptim <- ifelse(any(is.finite(lower) | is.finite(upper)), 'nlminb', 'BFGS')
        if(Moptim == 'BFGS'){
            control <- list(fnscale=-1, reltol=TOL)
            lower <- -Inf; upper <- Inf
        } else {
            control <- list(fnscale=-1, pgtol=TOL)
        }
        opt <- try(optim(longpars[est], BL.LL, BL.grad, est=est, longpars=longpars,
                         pars=pars, ngroups=ngroups, J=J, itemloc=itemloc,
                         Theta=Theta, PrepList=PrepList, dentype=dentype, lrPars=lrPars,
                         specific=specific, sitems=sitems, CUSTOM.IND=CUSTOM.IND,
                         constrain=constrain, nconstrain=nconstrain,
                         EHPrior=NULL, Data=Data, omp_threads=list$omp_threads,
                         method=Moptim, control=control, hessian=list$SE,
                         lower=lower, upper=upper), silent=TRUE)
        cycles <- as.integer(opt$counts[1L])
        longpars[est] <- opt$par
        longpars <- longpars_constrain(longpars=longpars, constrain=constrain,
                                       nconstrain=nconstrain)
        converge <- opt$convergence == 0
        if(list$SE) hess <- opt$hessian
        tmp <- updatePrior(pars=pars, gTheta=gTheta, MC=MC,
                           list=list, ngroups=ngroups, nfact=nfact,
                           J=J, dentype=dentype, sitems=sitems, cycles=cycles, rlist=rlist)
        prior <- tmp$prior; Prior <- tmp$Prior; Priorbetween <- tmp$Priorbetween
        LL <- LP <- 0
        pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
        for(g in seq_len(ngroups)){
            if(dentype == 'bfactor'){
                rlist[[g]] <- Estep.bfactor(pars=pars[[g]], tabdata=Data$tabdatalong, freq=Data$Freq[[g]],
                                            Theta=Theta, prior=prior[[g]], wmiss=Data$wmiss,
                                            Priorbetween=Priorbetween[[g]], specific=specific,
                                            sitems=sitems, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                            omp_threads=list$omp_threads)
            } else {
                rlist[[g]] <- Estep.mirt(pars=pars[[g]], tabdata=Data$tabdatalong, freq=Data$Freq[[g]],
                                         CUSTOM.IND=CUSTOM.IND, Theta=Theta, wmiss=Data$wmiss,
                                         prior=Prior[[g]], itemloc=itemloc, omp_threads=list$omp_threads)
            }
            LL <- LL + sum(Data$Freq[[g]]*logExpected(rlist[[g]]))
        }
        if(any(ANY.PRIOR)){
            if(length(lrPars)){
                if(lrPars@any.prior)
                    LP <- LL.Priors(x=lrPars, LL=LP)
            }
            for(g in seq_len(length(pars))){
                for(i in seq_len(length(pars[[1L]])))
                    if(pars[[g]][[i]]@any.prior)
                        LP <- LL.Priors(x=pars[[g]][[i]], LL=LP)
            }
        }
        Estep.time <- Estep.time + proc.time()[3L] - start
    } else {
        #EM
        for (cycles in seq_len(NCYCLES)){
            lastPrior <- if(cycles > 1L) Prior else NULL
            #priors
            start <- proc.time()[3L]
            if(length(lrPars)) lrPars@mus <- lrPars@X %*% lrPars@beta
            gTheta <- updateTheta(npts=if(!MC) list$quadpts else list$MCEM_draws(cycles),
                                  Theta0=gTheta0, draw=MC, method=method, nfact=nfact,
                                  pars=pars, QMC.type=QMC.type, dentype=dentype,
                                  prodlist=prodlist)
            qmc_logden <- if(qmc_reweight)
                compute_qmc_logden(pars=pars, gTheta=gTheta, nfact=nfact, J=J, dentype=dentype)
            else NULL
            tmp <- updatePrior(pars=pars, gTheta=gTheta,
                               list=list, ngroups=ngroups, nfact=nfact,
                               J=J, dentype=dentype, sitems=sitems, cycles=cycles,
                               rlist=rlist, full=full, lrPars=lrPars,
                               MC=(MC || QMC) && !qmc_reweight, qmc_logden=qmc_logden)
            prior <- tmp$prior; Prior <- tmp$Prior; Priorbetween <- tmp$Priorbetween
            if(is.na(TOL) && !is.nan(TOL)){
                for(g in seq_len(ngroups)){
                    rlist[[g]]$expected <- 1
                    rlist[[g]]$logexpected <- 0
                }
                break
            }
            if(AQ){
                tmp <- AQ_Estep_adapt(pars=pars, Data=Data, gTheta=gTheta, state=AQstate,
                                      base=AQbase, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                      omp_threads=list$omp_threads, prodlist=prodlist,
                                      tol=list$AQ_tol, type=list$AQ_type,
                                      maxit=if(cycles == 1L) 50L else list$AQ_maxit,
                                      adapt=cycles <= list$AQ_freeze)
                gTheta <- gTheta0 <- tmp$gTheta
                AQstate <- tmp$state
                AQrebuilt[cycles] <- tmp$rebuilt
                Elist <- tmp$Elist
            } else {
                Elist <- Estep(pars=pars, Data=Data, gTheta=gTheta, prior=prior, Prior=Prior,
                               Priorbetween=Priorbetween, specific=specific, sitems=sitems,
                               ngroups=ngroups, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                               dentype=dentype, rlist=rlist, full=full, Etable=list$Etable,
                               omp_threads=list$omp_threads)
            }
            if(!is.null(fixedEtable)){
                if(!(Moptim %in% c('BFGS', 'L-BFGS-B', 'nlminb')))
                    stop('Optimizer not supported when using fixedEtable input', call.=FALSE)
                for(g in 1:ngroups)
                    Elist$rlist[[g]]$r1 <- fixedEtable[[g]]
                list$accelerate <- 'none'
                TOL <- 1e-10
                if(Moptim %in% c('BFGS', 'L-BFGS-B'))
                    control$maxit <- 200
                else if(Moptim == 'nlminb'){
                    control$rel.tol <- 1e-10
                    control$iter.max <- 200
                }
            }
            rlist <- Elist$rlist; LL <- Elist$LL
            if(any(ANY.PRIOR)){
                LP <- 0
                if(length(lrPars)){
                    if(lrPars@any.prior)
                        LP <- LL.Priors(x=lrPars, LL=LP)
                }
                for(g in seq_len(length(pars))){
                    for(i in seq_len(length(pars[[1L]])))
                        if(pars[[g]][[i]]@any.prior)
                            LP <- LL.Priors(x=pars[[g]][[i]], LL=LP)
                }
            }
            collectLL[cycles] <- LL
            collectLP[cycles] <- LP + hyper_logprior(hyper)
            if(is.nan(LL))
                stop('Optimization error: Could not compute observed log-likelihood. Try
                     estimating with different starting values by passing GenRandomPars = TRUE',
                     call.=FALSE)
            if(!is_SEM){
                if(cycles > startMrate){
                    tmp <- collectLL[cycles-1L] - collectLL[cycles]
                    if(tmp < 0)
                        Mrate <- exp(tmp)
                    Mrate <- ifelse(is.finite(Mrate), Mrate, 1e-6)
                }
            }
            for(g in seq_len(ngroups)){
                for(i in seq_len(J))
                    pars[[g]][[i]]@dat <- rlist[[g]]$r1[, c(itemloc[i]:(itemloc[i+1L] - 1L)),
                                                        drop=FALSE]
                if(dentype == 'bfactor'){
                    pars[[g]][[J+1L]]@rrb <- rlist[[g]]$r2
                    pars[[g]][[J+1L]]@rrs <- rlist[[g]]$r3
                } else {
                    pars[[g]][[J+1L]]@rr <- rlist[[g]]$r1g
                    if(dentype == 'EHW' && g == 1L ||
                       (dentype == 'custom' && pars[[g]][[J+1L]]@standardize))
                        pars[[g]][[J+1L]]@rr <- standardizeQuadrature(gTheta[[g]],
                                                        nq=pars[[g]][[J+1L]]@rr,
                                                        estmean=pars[[g]][[J+1L]]@est['MEAN_1'],
                                                        estsd=pars[[g]][[J+1L]]@est['COV_11'])
                }
            }
            Estep.time <- Estep.time + proc.time()[3L] - start
            start <- proc.time()[3L]
            preMstep.longpars2 <- preMstep.longpars
            preMstep.longpars <- longpars
            if(!is.null(hyper)){
                hyper_pre2 <- if(cycles > 1L) hyper_pre else hyper_scale(hyper)
                hyper_pre <- hyper_scale(hyper)
            }
            if(all(!est) && !est_lr) break
            if(is.nan(TOL)) break
            longpars <- Mstep(pars=pars, est=est, longpars=longpars, ngroups=ngroups, J=J,
                              gTheta=gTheta, itemloc=itemloc, Prior=Prior, ANY.PRIOR=ANY.PRIOR,
                              CUSTOM.IND=CUSTOM.IND, SLOW.IND=list$SLOW.IND,
                              PrepList=PrepList, L=L, UBOUND=UBOUND, LBOUND=LBOUND, Moptim=Moptim,
                              dentype=dentype, nfact=nfact, keep_vcov_PD=list$keep_vcov_PD,
                              rlist=rlist, constrain=constrain, nconstrain=nconstrain, DERIV=DERIV, Mrate=Mrate,
                              TOL=list$MSTEPTOL, solnp_args=solnp_args, full=full, lrPars=lrPars,
                              control=control, sw=if(full) Data$sw[[1L]] else NULL,
                              split_latent=split_latent)
            if(dentype == 'EHW' && cycles > 1L){
                for(g in seq_len(ngroups)){
                    tmpparnum <- pars[[g]][[J+1L]]@parnum
                    if(pars[[g]][[J+1L]]@est[1L])
                        longpars[tmpparnum[1L]] <- attr(Prior[[g]], 'mean_var')['mean']
                    if(pars[[g]][[J+1L]]@est[2L])
                        longpars[tmpparnum[2L]] <- attr(Prior[[g]], 'mean_var')['var']
                }
            }
            if(!is.null(hyper)){
                # conditional update of the hyperparameters given the new item parameters
                pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
                tmp <- update_hyper(hyper, pars=pars, gTheta=gTheta, DERIV=DERIV,
                                    blocks=hyper_block)
                hyper_change <- max(abs(tmp$hyper$pars$value - hyper$pars$value))
                hyper <- tmp$hyper; pars <- tmp$pars
            }
            if(verbose && interactive())
                printf('\rIteration: %d, Log-Lik: %.3f, Max-Change: %.5f',
                            cycles, LL + LP, max(abs(preMstep.longpars - longpars)))

            EHsettled <- !(dentype %in% c('EH', 'EHW')) || is.null(lastPrior) ||
                max(abs(unlist(Prior) - unlist(lastPrior))) < TOL
            if(hasConverged(preMstep.longpars, longpars, TOL) && EHsettled &&
               hyper_change < TOL){
                pars <- reloadPars(longpars=longpars, pars=pars,
                                   ngroups=ngroups, J=J)
                if(length(lrPars)){
                    lrPars@par <- longpars[lrPars@parnum]
                    lrPars@beta[] <- matrix(lrPars@par, lrPars@nfixed, lrPars@nfact)
                }
                # converged on frozen adaptive grids: re-adapt them to the solution and keep
                # iterating if they had drifted (at most AQ_refresh times)
                if(AQ && cycles > list$AQ_freeze && AQrefresh < list$AQ_refresh){
                    tmp <- AQ_Estep_adapt(pars=pars, Data=Data, gTheta=gTheta, state=AQstate,
                                          base=AQbase, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                          omp_threads=list$omp_threads, prodlist=prodlist,
                                          tol=list$AQ_tol, type=list$AQ_type, maxit=50L)
                    if(tmp$change > .05){
                        gTheta <- gTheta0 <- tmp$gTheta
                        AQstate <- tmp$state
                        AQrefresh <- AQrefresh + 1L
                        AQrebuilt[cycles] <- TRUE
                        next
                    }
                }
                break
            }
            if(list$accelerate != 'none' && cycles %% 3 == 0L){
                # log-likelihood of a candidate parameter vector, NaN if any pattern
                # likelihood is undefined or exactly zero at every quadrature node
                # (e.g., graded intercepts out of order). The E-step floors such
                # patterns at log(DBL_MIN) exactly; genuinely tiny likelihoods keep
                # their exact (rescaled) log value
                accelLL <- function(candidate){
                    pars <- reloadPars(longpars=candidate, pars=pars, ngroups=ngroups, J=J)
                    Elist <- Estep(pars=pars, Data=Data, gTheta=gTheta, prior=prior, Prior=Prior,
                                   Priorbetween=Priorbetween, specific=specific, sitems=sitems,
                                   ngroups=ngroups, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                   dentype=dentype, rlist=rlist, full=full, omp_threads=list$omp_threads)
                    rl <- if(dentype == 'mixture') Elist$rlist[1L] else Elist$rlist
                    logexpected <- unlist(lapply(rl, logExpected))
                    if(anyNA(logexpected) ||
                       any(logexpected == log(.Machine$double.xmin))) return(NaN)
                    Elist$LL
                }
                if(list$accelerate == 'Ramsay'){
                    if(Mrate > .01){
                        dX2 <- preMstep.longpars - preMstep.longpars2
                        dX <- longpars - preMstep.longpars
                        d2X2 <- dX - dX2
                        ratio <- as.vector(sqrt((dX %*% dX) / (d2X2 %*% d2X2)))
                        accel <- 1 - ratio
                        if(!is.finite(accel)) accel <- 0
                        if(accel < -5) accel <- -5
                        # step back toward the plain EM update if the extrapolation
                        # gives an invalid model (e.g., NaN log-likelihood)
                        for(count in 1L:3L){
                            if(accel == 0) break
                            tmp <- longpars
                            tmp[!latent_longpars] <- ((1 - accel) * longpars +
                                                          accel * preMstep.longpars)[!latent_longpars]
                            if(is.finite(accelLL(tmp))){
                                longpars <- tmp
                                # extrapolate the hyperparameters the same way
                                if(!is.null(hyper)){
                                    hyper <- hyper_rescale(hyper, (1 - accel) * hyper_scale(hyper) +
                                                               accel * hyper_pre)
                                    pars <- apply_hyper(hyper, pars)
                                }
                                break
                            }
                            accel <- accel / 2
                        }
                    }
                } else if(list$accelerate == 'squarem'){
                    r <- preMstep.longpars - preMstep.longpars2
                    v <- (longpars - preMstep.longpars) - r
                    ratio <- as.vector(sqrt((r %*% r) / (v %*% v)))
                    accel <- -ratio
                    if(!is.finite(accel) || accel > -1){
                        accel <- -1
                    } else {
                        count <- 1L
                        while(TRUE){
                            tmp <- preMstep.longpars2 - 2 * accel * r  + accel^2 * v
                            cand <- longpars
                            cand[!latent_longpars] <- tmp[!latent_longpars]
                            if(!isTRUE(accelLL(cand) > collectLL[cycles])){
                                accel <- (accel - 1) / 2
                                count <- count + 1L
                            } else break
                            if(count == 5L){
                                accel <- -1
                                break
                            }
                        }
                    }
                    tmp <- preMstep.longpars2 - 2 * accel * r  + accel^2 * v
                    longpars[!latent_longpars] <- tmp[!latent_longpars]
                    if(!is.null(hyper)){
                        hr <- hyper_pre - hyper_pre2
                        hv <- (hyper_scale(hyper) - hyper_pre) - hr
                        hyper <- hyper_rescale(hyper, hyper_pre2 - 2 * accel * hr + accel^2 * hv)
                        pars <- apply_hyper(hyper, pars)
                    }
                } else stop('acceleration option not defined', call.=FALSE)
            }
            EMhistory[cycles+1L,] <- longpars
            pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
            for(g in seq_len(ngroups)){
                if(any(pars[[g]][[J+1L]]@est) && nfact > 1L){
                    gp <- ExtractGroupPars(pars[[g]][[J+1L]])
                    ev <- eigen(gp$gcov)
                    if(any(ev$values <= sqrt(.Machine$double.eps))){
                        warning('Latent trait covariance matrix became non-positive definite. Model may be unstable', call.=FALSE)
                        sds <- diag(sqrt(diag(gp$gcov)))
                        smoothed <- cov2cor(smooth.cov(gp$gcov))
                        gcov <- sds %*% smoothed %*% sds
                        longpars[pars[[g]][[J+1]]@parnum] <- c(pars[[g]][[J+1L]]@par[1:nfact],
                                                               gcov[lower.tri(gcov, TRUE)])
                        pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
                    }
                }
            }
            if(!converge) break
            if(length(lrPars)){
                lrPars@par <- longpars[lrPars@parnum]
                lrPars@beta[] <- matrix(lrPars@par, lrPars@nfixed, lrPars@nfact)
            }
            Mstep.time <- Mstep.time + proc.time()[3L] - start
        } #END EM
        if(verbose && !list$SE) cat('\n')
        if(is.nan(TOL) || is.numeric(TOL)){
            if(length(lrPars)) lrPars@mus <- lrPars@X %*% lrPars@beta
            gTheta <- updateTheta(npts=if(!MC) list$quadpts else list$MCEM_draws(cycles),
                                  Theta0=gTheta0, draw=MC, method=method,
                                  nfact=nfact, pars=pars, QMC.type=QMC.type,
                                  dentype=dentype, prodlist=prodlist)
            qmc_logden <- if(qmc_reweight)
                compute_qmc_logden(pars=pars, gTheta=gTheta, nfact=nfact, J=J, dentype=dentype)
            else NULL
            tmp <- updatePrior(pars=pars, gTheta=gTheta,
                               list=list, ngroups=ngroups, nfact=nfact,
                               J=J, dentype=dentype, sitems=sitems, cycles=2L,
                               rlist=rlist, full=full, lrPars=lrPars,
                               MC=(MC || QMC) && !qmc_reweight, qmc_logden=qmc_logden)
            prior <- tmp$prior; Prior <- tmp$Prior; Priorbetween <- tmp$Priorbetween
            if(AQ){
                # final grids adapted to the converged posteriors; the expected counts
                # are reloaded so that the information matrix uses the same nodes
                tmp <- AQ_Estep_adapt(pars=pars, Data=Data, gTheta=gTheta, state=AQstate,
                                      base=AQbase, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                      omp_threads=list$omp_threads, prodlist=prodlist,
                                      tol=list$AQ_tol, type=list$AQ_type, maxit=50L,
                                      adapt=cycles <= list$AQ_freeze)
                gTheta <- tmp$gTheta
                Elist <- tmp$Elist
                if(list$warn && cycles > list$AQ_freeze && tmp$change > .05)
                    warning(paste0('Adaptive quadrature grids were frozen after ', list$AQ_freeze,
                                   ' EM cycles and still do not match the posteriors at the',
                                   ' solution (largest change = ', round(tmp$change, 3), '). ',
                                   'Consider increasing quadpts'), call.=FALSE)
                for(g in seq_len(ngroups)){
                    for(i in seq_len(J))
                        pars[[g]][[i]]@dat <- Elist$rlist[[g]]$r1[, c(itemloc[i]:(itemloc[i+1L] - 1L)),
                                                                  drop=FALSE]
                    pars[[g]][[J+1L]]@rr <- Elist$rlist[[g]]$r1g
                }
            } else {
                Elist <- Estep(pars=pars, Data=Data, gTheta=gTheta, prior=prior, Prior=Prior,
                               Priorbetween=Priorbetween, specific=specific, sitems=sitems,
                               ngroups=ngroups, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                               dentype=dentype, rlist=rlist, full=full, Etable=list$Etable,
                               omp_threads=list$omp_threads)
            }
            rlist <- Elist$rlist; LL <- Elist$LL
        }
        if(cycles == NCYCLES){
            if(list$method != 'MCEM' && verbose)
                message('EM cycles terminated after ', cycles, ' iterations.')
            converge <- FALSE
        } else if(cycles == 1L && !all(!est)){
            if(list$warn && !(is.nan(TOL) || is.na(TOL)) && !list$NULL.MODEL && is.null(fixedEtable))
                warning('M-step optimizer converged immediately. Estimates are either at the ML or
                     starting values are causing issues and should be adjusted. ', call.=FALSE)
        }
        if(Moptim == 'L-BFGS-B' && cycles <= 10L && !all(!est) && !list$NULL.MODEL){
            if(list$warn && !(is.nan(TOL) || is.na(TOL)) && all( abs(preMstep.longpars - longpars) < 1e-30 ))
                warning(paste0("L-BFGS-B optimizer did not change any values across successive EM cycles;",
                               " likely indicates a problem in the M-step. \nCheck with the more stable ",
                               "optimizer = \'nlminb\', or supply better starting values"), call.=FALSE)
        }
        # estimated prior SDs use a marginal update, which is not a stationary point of the
        # log-posterior, so that check does not apply to them (see hyper_check_boundary())
        if(list$warn && cycles > 3 && method != 'MCEM' && !hyper_has_est_sd(hyper)){
            # the objective is the log-posterior when priors are used
            pickLLs <- collectLL[(cycles-2):cycles] + collectLP[(cycles-2):cycles]
            AACdiff <- AAC(pickLLs)
            if(abs(AACdiff) > 1e-3 && abs(pickLLs[3] - pickLLs[2]) > 1e-3)
                warning(paste0('Observed log-likelihood/log-posterior may still be increasing.',
                               '\n  Final values were: \n  ',
                               paste0(round(pickLLs, 3), collapse=', ')), call.=FALSE)
        }
        if(cycles > 1L && list$warn && !any(ANY.PRIOR) &&
           list$method != 'MCEM' && dentype != 'EHW'){
            diff <- c(-Inf, na.omit(collectLL)) - c(na.omit(collectLL), Inf)
            # moving the adaptive grids changes the approximation, not the EM path
            if(AQ) diff[which(AQrebuilt[seq_len(length(diff) - 1L)])] <- -Inf
            if(any(diff[length(diff):ceiling(length(diff)*.9)] > .001))
                warning(c('Log-likelihood was decreasing near the ML solution. EM method may be unstable.\n',
                          'If the number of quadrature are too low (quadpts) then increasing may help'),
                        call.=FALSE)
        }
    }
    if(dentype %in% c('custom', 'discrete')){
        if(pars[[1L]][[J + 1L]]@itemclass == -1L){
            for(g in 1L:length(pars)){
                gp <- pars[[g]][[J + 1L]]
                pars[[g]][[J + 1L]]@density <- gp@safe_den(gp, gTheta[[g]])
            }
        }
    }
    infological <- estpars & !redun_constr
    correction <- numeric(length(estpars[estpars & !redun_constr]))
    names(correction) <- names(estpars[estpars & !redun_constr])
    collectLL <- as.numeric(na.omit(collectLL))
    LP <- unname(LP) + hyper_logprior(hyper)
    if(list$warn) hyper_check_boundary(hyper)
    qmc_logden_se <- if(QMC)
        compute_qmc_logden(pars=pars, gTheta=gTheta, nfact=nfact, J=J, dentype=dentype)
    else NULL
    start.time.SE <- proc.time()[3L]
    # Gaussian latent groups (not bifactor, latent regression or QMC): the E-step uses the
    # plain normal density, so the complete-data latent Hessian plus its missing information
    # is the observed information (as for mixtures)
    plain_gaussian <- dentype == 'Gaussian' && !full && !QMC &&
        list$SE.type %in% c('Oakes', 'Louis', 'sandwich.Louis')
    histogram <- if(dentype %in% c('EH', 'EHW') && list$SE &&
                    list$SE.type %in% c('Oakes', 'sandwich', 'Louis', 'sandwich.Louis', 'crossprod',
                                        'Richardson', 'forward', 'central'))
        histogram_info(pars=pars, constrain=constrain, est=est,
                       longpars=longpars, infological=infological, gTheta=gTheta, list=list,
                       ngroups=ngroups, J=J, dentype=dentype, sitems=sitems, rlist=rlist,
                       full=full, Data=Data, specific=specific, itemloc=itemloc,
                       CUSTOM.IND=CUSTOM.IND, prior=prior, Prior=Prior, Priorbetween=Priorbetween,
                       nfact=nfact, lrPars=lrPars) else NULL
    if(list$SE.type %in% c('SEM', 'Oakes', 'complete', 'sandwich', 'Louis', 'sandwich.Louis') && list$SE){
        h <- matrix(0, nfullpars, nfullpars)
        lr_gaussian <- length(lrPars) && dentype == 'Gaussian'
        ind1 <- 1L
        usefixed <- pars[[1L]][[1]]@nfixedeffects > 0
        for(group in seq_len(ngroups)){
            for (i in seq_len(J)){
                Thetas <- gTheta[[group]]
                if(usefixed)
                    Thetas <- cbind(pars[[group]][[i]]@fixed.design[rep(1, nrow(Thetas)),],
                                    Thetas)
                deriv <- Deriv(x=pars[[group]][[i]], Theta=Thetas, estHess=TRUE)
                ind2 <- ind1 + length(pars[[group]][[i]]@par) - 1L
                h[ind1:ind2, ind1:ind2] <- pars[[group]][[i]]@hessian <- deriv$hess
                ind1 <- ind2 + 1L
            }
            if(dentype == 'mixture' || plain_gaussian){
                gp <- pars[[group]][[i+1L]]
                deriv <- list(grad=numeric(length(gp@par)),
                              hess=matrix(0, length(gp@par), length(gp@par)))
                if(any(gp@est)){
                    tmp <- .Call("dgroup", gp, gTheta[[group]], matrix(0), TRUE, FALSE, TRUE, TRUE)
                    pick <- seq_len(ncol(tmp$hess))
                    deriv$hess[pick, pick] <- tmp$hess
                }
            } else if(lr_gaussian || lr_discrete){ # added below, together with the regression coefficients
                np <- length(pars[[group]][[i+1L]]@par)
                deriv <- list(grad=numeric(np), hess=matrix(0, np, np))
            } else {
                deriv <- Deriv(x=pars[[group]][[i+1L]], CUSTOM.IND=CUSTOM.IND,
                               Theta=gTheta[[group]], EM = TRUE,
                               pars=pars[[group]],
                               tabdata=if(full) Data$fulldata[[group]] else Data$tabdatalong,
                               freq=if(full) Data$sw[[group]] else Data$Freq[[group]],
                               prior=Prior[[group]],
                               itemloc=itemloc, full=full, lrPars=lrPars,
                               bfactor_info=if(dentype == 'bfactor')
                                   list(specific=specific, sitems=sitems, nfact=nfact) else NULL,
                               estHess=TRUE,
                               qmc_logden=if(QMC) qmc_logden_se[[group]] else NULL)
            }
            ind2 <- ind1 + length(deriv$grad) - 1L
            h[ind1:ind2, ind1:ind2] <- pars[[group]][[i]]@hessian <- deriv$hess
            ind1 <- ind2 + 1L
            if(lr_gaussian){
                gp <- pars[[group]][[J+1L]]
                tmp <- lr_moments(pars=pars[[group]], lrPars=lrPars, Theta=gTheta[[group]],
                                  prior=Prior[[group]], itemloc=itemloc,
                                  fulldata=Data$fulldata[[group]], CUSTOM.IND=CUSTOM.IND,
                                  sw=Data$sw[[group]], mus=lrPars@mus)
                deriv <- lr_complete_hess(gp, lrPars, tmp)
                h[gp@parnum, gp@parnum] <- deriv$group
                h[gp@parnum, lrPars@parnum] <- deriv$cross
                h[lrPars@parnum, gp@parnum] <- t(deriv$cross)
                h[lrPars@parnum, lrPars@parnum] <- deriv$beta
                est[lrPars@parnum] <- lrPars@est
            } else if(lr_discrete){
                gp <- pars[[group]][[J+1L]]
                tmp <- lr_discrete_posterior(pars=pars[[group]], Theta=gTheta[[group]],
                                             prior=Prior[[group]], itemloc=itemloc,
                                             fulldata=Data$fulldata[[group]], CUSTOM.IND=CUSTOM.IND)
                pick <- c(gp@parnum, lrPars@parnum)
                h[pick, pick] <- lr_discrete_deriv(gp, lrPars, Theta=gTheta[[group]], posterior=tmp,
                                                   w=Data$sw[[group]])$hess
                est[pick] <- c(gp@est, lrPars@est)
            }
        }
        if(dentype == 'mixture'){
            mixtype <- list(par=sapply(1L:length(pars),
                                       function(g) sum(pars[[g]][[J+1L]]@par[length(pars[[g]][[J+1L]]@par)])),
                            est=as.logical(sapply(1L:length(pars),
                                                  function(g) sum(pars[[g]][[J+1L]]@est[length(pars[[g]][[J+1L]]@est)]))),
                            parnum=sapply(1L:length(pars),
                                          function(g) sum(pars[[g]][[J+1L]]@parnum[length(pars[[g]][[J+1L]]@parnum)])),
                            any.prior=FALSE,
                            dat=matrix(sapply(1L:length(pars),
                                              function(g) sum(pars[[g]][[J+1L]]@rr)), 1L))
            deriv <- Deriv.mix(mixtype, estHess=TRUE)
            h[mixtype$parnum, mixtype$parnum] <- deriv$hess
        } else mixtype <- NULL
        hess <- updateHess(h=h, L=L)
        hess <- as.matrix(hess[estpars & !redun_constr, estpars & !redun_constr])
        # if(list$SE.type %in% c('Oakes', 'sandwich') && length(lrPars) && list$SE){
        #     warning('Oakes method not supported for models with latent regression effects', call.=FALSE)
        # } else
        if(list$SE.type %in% c('Oakes', 'sandwich') && list$SE){
            if(verbose)
                catf('\n\nCalculating information matrix...\n')
            complete_info <- hess
            # latent means/variances of empirical histograms are added by histogram_info()
            if(!is.null(histogram)) est[which(infological)[histogram$moments]] <- FALSE
            shortpars <- longpars[if(is.null(histogram)) infological else est]
            tmp <- updatePrior(pars=pars, gTheta=gTheta,
                               list=list, ngroups=ngroups, nfact=nfact,
                               J=J, dentype=dentype, sitems=sitems, cycles=cycles,
                               rlist=rlist, full=full, lrPars=lrPars,
                               MC=MC, qmc_logden=qmc_logden_se)
            prior <- tmp$prior; Prior <- tmp$Prior; Priorbetween <- tmp$Priorbetween
            # AQ, continuous items, and customized technical settings need SE.Oakes()
            onepass <- if((plain_gaussian || dentype == 'bfactor') && !AQ && list$Norder == 2L &&
                               is.null(list$customPriorFun) && !length(crm_cont_ind(pars[[1L]])))
                missing_info_onepass(pars=pars, L=L, est=est, gTheta=gTheta, Prior=Prior,
                                     Data=Data, J=J, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                     omp_threads=list$omp_threads, h=list$delta, prior=prior,
                                     Priorbetween=Priorbetween,
                                     sitems=if(dentype == 'bfactor') sitems else NULL) else NULL
            if(!is.null(onepass)){
                missing_info <- onepass
            } else if(list$Norder >= 2){
                missing_info <- mySapply(seq_len(length(shortpars)), SE.Oakes,
                                       pars=pars, L=L, constrain=constrain, delta=list$delta,
                                       est=est, shortpars=shortpars, longpars=longpars,
                                       gTheta=gTheta, list=list, ngroups=ngroups, J=J,
                                       dentype=dentype, sitems=sitems, nfact=nfact, lrPars=lrPars,
                                       rlist=rlist, full=full, Data=Data, mixtype=mixtype,
                                       specific=specific, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                       prior=prior, Priorbetween=Priorbetween, Prior=Prior,
                                       PrepList=PrepList, ANY.PRIOR=ANY.PRIOR, DERIV=DERIV,
                                       SLOW.IND=list$SLOW.IND, Norder=list$Norder,
                                       omp_threads=list$omp_threads, qmc_logden=qmc_logden_se)
            } else {
                zero_g <- SE.Oakes(0L, pars=pars, L=L, constrain=constrain, delta=0,
                                   est=est, shortpars=shortpars, longpars=longpars,
                                   gTheta=gTheta, list=list, ngroups=ngroups, J=J,
                                   dentype=dentype, sitems=sitems, nfact=nfact, lrPars=lrPars,
                                   rlist=rlist, full=full, Data=Data, mixtype=mixtype,
                                   specific=specific, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                   prior=prior, Priorbetween=Priorbetween, Prior=Prior,
                                   PrepList=PrepList, ANY.PRIOR=ANY.PRIOR, DERIV=DERIV,
                                   SLOW.IND=list$SLOW.IND, Norder=1L,
                                   omp_threads=list$omp_threads, qmc_logden=qmc_logden_se)
                missing_info <- mySapply(seq_len(length(shortpars)), SE.Oakes,
                                       pars=pars, L=L, constrain=constrain, delta=list$delta,
                                       est=est, shortpars=shortpars, longpars=longpars,
                                       gTheta=gTheta, list=list, ngroups=ngroups, J=J,
                                       dentype=dentype, sitems=sitems, nfact=nfact, lrPars=lrPars,
                                       rlist=rlist, full=full, Data=Data, mixtype=mixtype,
                                       specific=specific, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                       prior=prior, Priorbetween=Priorbetween, Prior=Prior,
                                       PrepList=PrepList, ANY.PRIOR=ANY.PRIOR, DERIV=DERIV,
                                       SLOW.IND=list$SLOW.IND, zero_g=zero_g, Norder=1L,
                                       omp_threads=list$omp_threads, qmc_logden=qmc_logden_se)
            }
            if(list$symmetric) missing_info <- (missing_info + t(missing_info))/2
            if(!is.null(histogram) && any(histogram$moments)){
                tmp <- matrix(0, nrow(complete_info), ncol(complete_info))
                tmp[!histogram$moments, !histogram$moments] <- missing_info
                missing_info <- tmp
                shortpars <- longpars[infological]
            }
            pars <- reloadPars(longpars=longpars, pars=pars,
                               ngroups=ngroups, J=J)
            is.latent <- grepl('MEAN_', names(shortpars)) | grepl('COV_', names(shortpars))
            if(dentype != 'mixture' && !plain_gaussian && !lr_gaussian)
                missing_info[is.latent, is.latent] <- 0
            hess <- complete_info + missing_info
            if(!is.null(histogram)) hess <- -add_histogram_info(-hess, histogram)
        }
        meat <- if(isTRUE(Data$sampling_weights) && list$SE.type == 'Oakes')
            sampling_meat(pars=pars, L=L, constrain=constrain, est=est, shortpars=shortpars,
                          longpars=longpars, gTheta=gTheta, list=list, ngroups=ngroups, J=J,
                          dentype=dentype, sitems=sitems, rlist=rlist, full=full, Data=Data,
                          specific=specific, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                          prior=prior, Prior=Prior, Priorbetween=Priorbetween, nfact=nfact,
                          lrPars=lrPars, estindex_unique=estindex_unique, histogram=histogram,
                          qmc_logden=qmc_logden_se) else NULL
        ret <- list(pars=pars, cycles = cycles, info=matrix(0), longpars=longpars, converge=converge,
                    logLik=LL, rlist=rlist, SElogLik=0, L=L, infological=infological, Moptim=Moptim,
                    estindex_unique=estindex_unique, correction=correction, hess=hess, meat=meat,
                    histogram=histogram[c('info', 'crossprod', 'meat', 'moments')],
                    Prior=Prior, prior=prior, Priorbetween=Priorbetween,
                    estpars=estpars & !redun_constr, redun_constr=redun_constr, ngroups=ngroups,
                    LBOUND=LBOUND, UBOUND=UBOUND, EMhistory=na.omit(EMhistory), random=list(),
                    time=c(Estep=as.numeric(Estep.time), Mstep=as.numeric(Mstep.time)),
                    collectLL=collectLL, shortpars=longpars[estpars & !redun_constr],
                    lrPars=lrPars, logPrior=LP, fail_invert_info=FALSE, Etable=Elist$rlist,
                    start.time.SE=start.time.SE, Theta=gTheta[[1L]], gTheta=gTheta,
                    qmc_logden=qmc_logden_se, sitems=sitems, hyper=hyper)
    } else {
        ret <- list(pars=pars, cycles = cycles, info=matrix(0), longpars=longpars, converge=converge,
                    logLik=LL, rlist=rlist, SElogLik=0, L=L, infological=infological, Moptim=Moptim,
                    estindex_unique=estindex_unique, correction=correction, hess=hess,
                    histogram=histogram[c('info', 'crossprod', 'meat', 'moments')],
                    random=list(),
                    Prior=Prior, time=c(Estep=as.numeric(Estep.time), Mstep=as.numeric(Mstep.time)),
                    prior=prior, Priorbetween=Priorbetween, sitems=sitems, collectLL=collectLL,
                    shortpars=longpars[estpars & !redun_constr], lrPars=lrPars, EMhistory=na.omit(EMhistory),
                    logPrior=LP, fail_invert_info=FALSE, Etable=Elist$rlist, Theta=gTheta[[1L]],
                    gTheta=gTheta, qmc_logden=qmc_logden_se, hyper=hyper)
    }
    attr(ret$EMhistory, "na.action") <- NULL
    for(g in seq_len(ngroups))
        for(i in seq_len(J))
            ret$pars[[g]][[i]]@dat <- matrix(0)
    ret
}
