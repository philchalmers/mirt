# Steps used by ESTIMATION() to estimate the model
#
# setup: list with the elements of the model that do not change after this point (pars, constrain,
#   Ls, PrepList, DERIV, CUSTOM.IND, SLOW.IND, nfact, nspec, model, oldmodel, control, lrPars,
#   hyper, random, lr.random)
# est_run_EM() and est_run_MHRM() both return a list with
#   ESTIMATE: the output from EM.group() or MHRM.group()
#   opts, pars, lrPars, hyper: updated inputs
#   Theta, theta, sitems, specific: the quadrature
#   startlongpars, rlist, Pl, logLik, SElogLik, logPrior, G2, G2group

# quadrature nodes, and the layout of the specific factors for the dimension reduction
est_quadrature <- function(setup, opts){
    pars <- setup$pars
    PrepList <- setup$PrepList
    nfact <- setup$nfact
    nspec <- setup$nspec
    nitems <- length(pars[[1L]]) - 1L
    temp <- matrix(0L,nrow=nitems,ncol=nspec)
    sitems <- matrix(0L, nrow=sum(PrepList[[1L]]$K), ncol=nspec)
    specific <- NULL
    if(opts$dentype == "discrete"){
        theta <- 0
        Theta <- opts$technical$customTheta
        opts$quadpts <- nrow(Theta)
        if(pars[[1L]][[1L]]@nfact != ncol(Theta))
            stop("mirt.model definition does not have same number of traits/attributes as customTheta input",
                 call.=FALSE)
    } else {
        if(is.null(opts$quadpts)){
            tmp <- if(opts$dentype == 'bfactor') PrepList[[1L]]$nfact - attr(setup$model, 'nspec') + 1L
                else nfact
            opts$quadpts <- if(opts$method == 'AQEM') select_AQ_quadpts(tmp)
                else select_quadpts(tmp)
        }
        if(opts$quadpts < 3 && opts$warn && opts$method != 'AQEM')
            warning('Should use more than 2 quadpts', call.=FALSE)
        theta <- 1
        if(!(opts$method %in% c('QMCEM', 'MCEM', 'AQEM')))
            theta <- as.matrix(quad_nodes(opts$theta_lim, opts$quadpts,
                                          pars[[1L]][[nitems + 1L]]))
        if(opts$dentype == 'bfactor'){
            specific <- attr(setup$oldmodel, 'specific')
            specific[is.na(specific)] <- 1L
            for(i in seq_len(nitems)) temp[i, specific[i]] <- 1L
            ind <- 1L
            for(i in seq_len(nitems)){
                for(j in seq_len(PrepList[[1L]]$K[i])){
                    sitems[ind, ] <- temp[i, ]
                    ind <- ind + 1L
                }
            }
            nfact2 <- PrepList[[1L]]$nfact - attr(setup$model, 'nspec') + 1L
            Theta <- thetaComb(theta, nfact2)
            Theta <- cbind(Theta[,1L:(nfact2-1L),drop=FALSE],
                           matrix(Theta[,nfact2], nrow=nrow(Theta), ncol=ncol(sitems)))
        } else {
            if(opts$method %in% c('QMCEM', 'MCEM', 'AQEM')){
                Theta <- NULL
            } else {
                if(opts$quadpts^nfact <= opts$MAXQUAD){
                    if(is.null(opts$technical$customTheta))
                        Theta <- thetaComb(theta, nfact)
                } else stop('Greater than ', opts$MAXQUAD, ' quadrature points.', call.=FALSE)
                if(is.null(is.null(opts$technical$customTheta)) &&
                   opts$message && nfact > 3L && !(opts$odentype %in% c('custom', 'discrete')))
                    message('EM quadrature for high dimensional models are better handled
                                 \twith the \"QMCEM\" or \"MCEM\" method')
            }
        }
        if(!is.null(opts$technical$customTheta)){
            Theta <- opts$technical$customTheta
            if(!is.matrix(Theta)) stop('customTheta input must be a matrix', call.=FALSE)
            opts$quadpts <- nrow(Theta)
        }
        pars <- loadSplinePars(pars, Theta)
    } #end Theta def
    list(opts=opts, pars=pars, theta=theta, Theta=Theta, sitems=sitems, specific=specific)
}

# return_args: return the inputs to EM.group() instead (see EM_refit())
est_run_EM <- function(setup, Data, opts, return_args = FALSE){
    PrepList <- setup$PrepList
    if(opts$method == 'AQEM')
        AQEM_check(opts=opts, lrPars=setup$lrPars, itemtype=PrepList[[1L]]$itemtype,
                   prodlist=PrepList[[1L]]$prodlist)
    opts$full <- length(setup$lrPars) > 0L
    quad <- est_quadrature(setup, opts)
    opts <- quad$opts
    EMargs <- list(pars=quad$pars, constrain=setup$constrain, Ls=setup$Ls, PrepList=PrepList, Data=Data,
                   list = list(NCYCLES=opts$NCYCLES, TOL=opts$TOL, MSTEPTOL=opts$MSTEPTOL,
                               nfactNames=PrepList[[1L]]$nfactNames, theta=quad$theta,
                               itemloc=PrepList[[1L]]$itemloc, dentype=opts$dentype,
                               sitems=quad$sitems, specific=quad$specific,
                               nfact=setup$nfact, constrain=setup$constrain, verbose=opts$verbose,
                               SE = opts$SE, SE.type=opts$SE.type, delta=opts$delta, quadpts=opts$quadpts,
                               accelerate=opts$accelerate, CUSTOM.IND=setup$CUSTOM.IND, SLOW.IND=setup$SLOW.IND,
                               customPriorFun=opts$customPriorFun, Moptim=opts$Moptim, warn=opts$warn,
                               message=opts$message, method=opts$method, full=opts$full,
                               lrPars=setup$lrPars, Etable=opts$Etable,
                               NULL.MODEL=opts$NULL.MODEL, PLCI=opts$PLCI, Norder=opts$Norder,
                               keep_vcov_PD=opts$keep_vcov_PD, symmetric=opts$technical$symmetric,
                               MCEM_draws=opts$MCEM_draws, omp_threads=opts$omp_threads,
                               QMC.type=opts$QMC.type, AQ_tol=opts$AQ_tol,
                               AQ_maxit=opts$AQ_maxit, AQ_type=opts$AQ_type,
                               AQ_prune=opts$AQ_prune, AQ_freeze=opts$AQ_freeze,
                               AQ_refresh=opts$AQ_refresh, hyper=setup$hyper),
                   Theta=quad$Theta, DERIV=setup$DERIV, solnp_args=opts$solnp_args, control=setup$control,
                   nconstrain=opts$technical$nconstrain, fixedEtable=opts$technical$fixedEtable)
    if(return_args) return(EMargs)
    ESTIMATE <- do.call(EM.group, EMargs)
    if(opts$method == 'MCEM')
        opts$quadpts <- opts$MCEM_draws(ESTIMATE$cycles)
    opts$Moptim <- ESTIMATE$Moptim
    G2group <- numeric(Data$ngroups)
    Pl <- vector('list', Data$ngroups)
    logLik <- G2 <- 0
    rlist <- ESTIMATE$rlist
    for(g in seq_len(Data$ngroups)){
        if(g > 1L && opts$dentype == 'mixture') break
        Pl[[g]] <- rlist[[g]]$expected
        logPltmp <- logExpected(rlist[[g]])
        if(opts$full){
            rg <- Data$sw[[g]]
            logPltmp <- logPltmp[rg != 0]
            rg <- rg[rg != 0]
            G2group[g] <- NaN
        } else {
            rg <- Data$Freq[[g]]
            logPltmp <- logPltmp[rg != 0]
            rg <- rg[rg != 0]
            Ng <- sum(rg)
            G2group[g] <- 2 * sum(rg * (log(rg/Ng) - logPltmp))
        }
        if(isTRUE(Data$sampling_weights))
            G2group[g] <- G2group[g] / design_effect(Data$sw[[g]])
        G2 <- G2 + G2group[g]
        logLik <- logLik + sum(rg*logPltmp)
    }
    c(quad[c('pars', 'theta', 'Theta', 'sitems', 'specific')],
      list(ESTIMATE=ESTIMATE, opts=opts, lrPars=ESTIMATE$lrPars, hyper=ESTIMATE$hyper,
           startlongpars=ESTIMATE$longpars, rlist=rlist, Pl=Pl, logLik=logLik, SElogLik=0,
           logPrior=ESTIMATE$logPrior, G2=G2, G2group=G2group))
}

# Options for MHRM.group(). By default these are for estimating the parameters; with SE = TRUE
# they are for the information matrix, starting from the estimates in startlongpars
est_MHRM_list <- function(setup, opts, SE = FALSE, startlongpars = NULL, ...){
    PrepList <- setup$PrepList
    ret <- list(NCYCLES=if(SE) opts$MHRM_SE_draws else opts$NCYCLES,
                BURNIN=if(SE) 1L else opts$BURNIN,
                SEMCYCLES=opts$SEMCYCLES, gain=opts$gain,
                KDRAWS=opts$KDRAWS, MHDRAWS=opts$MHDRAWS,
                TOL=if(SE) opts$SEtol else opts$TOL,
                SE=SE, SE.type=if(SE) opts$SE.type else 'none',
                nfactNames=PrepList[[1L]]$nfactNames, itemloc=PrepList[[1L]]$itemloc,
                nfact=setup$nfact, constrain=setup$constrain,
                verbose=if(SE) FALSE else opts$verbose,
                CUSTOM.IND=setup$CUSTOM.IND, SLOW.IND=setup$SLOW.IND,
                startlongpars=startlongpars, cand.t.var=opts$technical$MHcand,
                warn=opts$warn, message=opts$message, expl=FALSE, plausible.draws=0L,
                MSTEPTOL=opts$MSTEPTOL, Moptim=if(SE) 'NR1' else opts$Moptim,
                keep_vcov_PD=opts$keep_vcov_PD)
    args <- list(...)
    ret[names(args)] <- args
    ret
}

# MHRM, stochastic EM (SEM), and mixedmirt() models (MIXED). When plausible values are requested
# only the draws are returned
est_run_MHRM <- function(setup, Data, opts){
    mixed <- opts$method == 'MIXED'
    if(opts$method == 'SEM') opts$NCYCLES <- NA
    Theta <- matrix(0, Data$N, Data$nitems)
    if(mixed){
        if(is.null(opts$technical$RANDSTART)) opts$technical$RANDSTART <- 100L
        if(is.null(opts$technical$BURNIN) && length(setup$random)) opts$BURNIN <- 200L
    } else if(!is.null(opts$fixedTheta)){
        Theta <- opts$fixedTheta
        stopifnot("fixedTheta must have the same number of rows as response data" = nrow(Theta) == Data$N)
    }
    # random effects and latent regressions are only estimated by mixedmirt()
    estimate <- function(pars, lrPars, settings)
        MHRM.group(pars=pars, constrain=setup$constrain, Ls=setup$Ls, PrepList=setup$PrepList,
                   Data=Data, list=settings, random=if(mixed) setup$random else list(),
                   lrPars=if(mixed) lrPars else list(),
                   lr.random=if(mixed) setup$lr.random else list(), DERIV=setup$DERIV,
                   solnp_args=opts$solnp_args, control=setup$control)
    settings <- function(RANDSTART, plausible.draws, ...){
        if(mixed) est_MHRM_list(setup, opts, RANDSTART=RANDSTART, ...)
        else est_MHRM_list(setup, opts, expl=setup$PrepList[[1L]]$exploratory,
                           plausible.draws=plausible.draws, fixedTheta=opts$fixedTheta, ...)
    }
    ESTIMATE <- estimate(setup$pars, setup$lrPars,
                         settings(RANDSTART=opts$technical$RANDSTART,
                                  plausible.draws=opts$plausible.draws))
    if(!mixed && opts$plausible.draws != 0) return(ESTIMATE)
    if(opts$SE && (ESTIMATE$converge || !opts$info_if_converged)){
        if(opts$verbose)
            catf('\nCalculating information matrix...\n')
        tmp <- estimate(ESTIMATE$pars, ESTIMATE$lrPars,
                        settings(RANDSTART=1L, plausible.draws=0L, SE=TRUE,
                                 startlongpars=ESTIMATE$longpars))
        ESTIMATE$pars <- tmp$pars
        if(mixed){
            ESTIMATE$random <- tmp$random
            ESTIMATE$lrPars <- tmp$lrPars
            ESTIMATE$lr.random <- tmp$lr.random
        }
        ESTIMATE$info <- tmp$info
        ESTIMATE$fail_invert_info <- tmp$fail_invert_info
        ESTIMATE$time <- c(ESTIMATE$time, SE=sum(tmp$time))
    }
    list(ESTIMATE=ESTIMATE, opts=opts, pars=setup$pars, lrPars=setup$lrPars, hyper=setup$hyper,
         Theta=Theta, rlist=rep(list(list(expected=numeric(1L))), Data$ngroups),
         Pl=vector('list', Data$ngroups), logLik=NaN, SElogLik=NaN, logPrior=0, G2=NaN,
         G2group=numeric(Data$ngroups))
}

# the estimates are not useful if a lower bound is above the upper bound
est_check_bounds <- function(ESTIMATE, warn){
    for(g in seq_len(length(ESTIMATE$pars))){
        for(x in ESTIMATE$pars[[g]]){
            if(is(x, 'dich') && x@par[x@parnames == 'g'] > x@par[x@parnames == 'u']){
                if(warn)
                    warning('g parameter greater than u detected. Model did not converge', call.=FALSE)
                ESTIMATE$converge <- FALSE
            }
        }
    }
    ESTIMATE
}

# Nominal items have slopes a * ak_k with the first and last ak fixed. When these two categories
# have similar slopes 'a' goes to 0 and the other ak values run off, often to a local maximum
est_check_nominal <- function(ESTIMATE, itemnames, limit = 30){
    scale <- sparse <- character()
    for(g in seq_len(length(ESTIMATE$pars))){
        for(i in seq_along(itemnames)){
            x <- ESTIMATE$pars[[g]][[i]]
            if(!is(x, 'nominal')) next
            ak <- which(startsWith(x@parnames, 'ak'))
            if(!any(abs(x@par[ak][x@est[ak]]) > limit)) next
            if(x@est[ak[length(ak)]]) sparse <- c(sparse, itemnames[i])
            else scale <- c(scale, itemnames[i])
        }
    }
    if(length(scale))
        warning('Nominal item(s) with very large ak estimates (greater than |', limit, '|): ',
                paste0(unique(scale), collapse=', '),
                '.\n  The first and last categories likely have similar slopes, so the solution may be',
                ' unstable or a local maximum.\n  Consider refitting with a slope fixed to 1 and the',
                ' last ak estimated in all nominal items; see the nominal examples in help(mirt)',
                call.=FALSE)
    if(length(sparse))
        warning('Nominal item(s) with very large ak estimates (greater than |', limit, '|): ',
                paste0(unique(sparse), collapse=', '),
                '.\n  Check for categories with very few responses, and consider combining or removing them',
                call.=FALSE)
    invisible(NULL)
}
