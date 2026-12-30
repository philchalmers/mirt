# Steps used by ESTIMATION() to set up the starting values, the free parameters, and the constraints

# better start values for bifactor models with one general factor
est_bfactor_starts <- function(PrepList, nfact, nitems){
    for(g in seq_len(length(PrepList))){
        for(i in seq_len(nitems)){
            tmp <- PrepList[[g]]$pars[[i]]@par[1L:nfact]
            tmp2 <- tmp[1L]
            tmp[PrepList[[g]]$pars[[i]]@est[1L:nfact]] <-
                tmp[PrepList[[g]]$pars[[i]]@est[1L:nfact]]/2
            tmp[1L] <- tmp2
            PrepList[[g]]$pars[[i]]@par[1L:nfact] <- tmp
        }
    }
    PrepList
}

# use the parameter table supplied by the user (pars = data.frame)
est_supplied_pars <- function(PrepList, pars, hyper, constrain, itemtype, lrPars, mixed.design,
                              latent.regression, opts){
    tmp <- split_hyper_values(mirt_values_compat(pars), hyper)
    pars <- tmp$pars; hyper <- tmp$hyper
    PrepList <- UpdatePrepList(PrepList, pars, random=mixed.design$random,
                               clist=constrain, nclist=opts$technical$nconstrain,
                               itemtype=itemtype, lrPars=lrPars, lr.random=latent.regression$lr.random, MG = TRUE)
    constrain <- c(constrain, rebuild_clist(pars$parnum, pars$const))
    opts$technical$nconstrain <- c(opts$technical$nconstrain,
                                   rebuild_clist(pars$parnum, pars$nconst))
    mixed.design$random <- attr(PrepList, 'random')
    latent.regression$lr.random <- attr(PrepList, 'lr.random')
    if(any(pars$class == 'lrPars')) lrPars <- update.lrPars(pars, lrPars)
    attr(PrepList, 'random') <- NULL
    attr(PrepList, 'lr.random') <- NULL
    list(PrepList=PrepList, hyper=hyper, constrain=constrain, lrPars=lrPars,
         mixed.design=mixed.design, latent.regression=latent.regression, opts=opts)
}

# Free the latent means and variances requested with invariance, and set the starting values of
# the latent densities (unless these were supplied by the user)
est_group_pars <- function(pars, PrepList, Data, opts, invariance, nfact, supplied, GenRandomPars){
    nitems <- Data$nitems
    unknown <- setdiff(invariance, c('', 'free_mean', 'free_means', 'free_all_means',
                                     'free_var', 'free_vars', 'free_variance', 'free_variances',
                                     'free_all_vars', 'slopes', 'intercepts', 'covariances',
                                     colnames(Data$data)))
    if(length(unknown) && opts$warn)
        warning('The following invariance inputs were not recognized and have no effect: ',
                paste0(unknown, collapse=', '), call.=FALSE)
    #default MG uses configural model (independent groups but each identified)
    if(any(c('free_means', 'free_all_means') %in% invariance)){
        #Free factor means (means 0 for ref)
        pick <- ifelse('free_all_means' %in% invariance, 1, 2)
        for(g in pick:Data$ngroups)
                pars[[g]][[nitems + 1L]]@est[1L:nfact] <- TRUE
    }
    dummymat <- matrix(FALSE, pars[[1L]][[nitems + 1L]]@nfact, pars[[1L]][[nitems + 1L]]@nfact)
    if(any(c('free_means', 'free_all_means') %in% invariance) && !supplied){ #Free means (data-based starts, unless supplied)
        if(all(sapply(PrepList[[1]]$pars, function(x) class(x)) %in%
               c(ordinal_itemtypes(), 'GroupPars'))){
            TS <- rowMeans(Data$data, na.rm=TRUE)
            gmus <- tapply(TS, Data$group, mean, na.rm=TRUE)
            gsd <- sd(TS[Data$group == Data$groupNames[1L]], na.rm=TRUE)
            gmuscaled <- (gmus - gmus[Data$groupNames[1L]]) / gsd
            if(all(is.finite(gmuscaled))){
                for(i in 1L:Data$ngroups){
                    tmp <- pars[[i]][[Data$nitems+1L]]
                    tmp@par[tmp@est & grepl('MEAN_', names(tmp@est))] <- gmuscaled[i]
                    pars[[i]][[Data$nitems+1L]] <- tmp
                }
            }
        }
    }
    if(any(c('free_var', 'free_vars', 'free_all_vars') %in% invariance)){
        #Free factor vars (vars 1 for ref)
        diag(dummymat) <- TRUE
        pick <- ifelse('free_all_vars' %in% invariance, 1, 2)
        tmp <- dummymat[lower.tri(dummymat, TRUE)]
        if(opts$dentype %in% c('Davidian', 'EHW')){
            for(g in pick:Data$ngroups)
                pars[[g]][[nitems + 1L]]@est[2L] <- TRUE
        } else {
            for(g in pick:Data$ngroups){
                est <- pars[[g]][[nitems + 1L]]@est
                nf <- pars[[g]][[nitems + 1L]]@nfact
                pick_vars <- nf + seq_along(tmp)
                est[pick_vars] <- est[pick_vars] | tmp
                pars[[g]][[nitems + 1L]]@est <- est
                names(pars[[g]][[nitems + 1L]]@est) <- names(pars[[g]][[nitems + 1L]]@par)
                pars[[g]][[nitems + 1L]]@parnames <- names(pars[[g]][[nitems + 1L]]@est)
            }
        }
    }
    if(opts$dentype == 'Davidian' && !supplied && !GenRandomPars){
        # Start from a small skewed perturbation in direction of the total scores
        for(g in seq_len(Data$ngroups)){
            gp <- pars[[g]][[nitems + 1L]]
            pick <- which(grepl('PHI_', names(gp@par)) & gp@est)
            if(!length(pick)) next
            ts <- rowSums(Data$data[Data$group == Data$groupNames[g], , drop=FALSE], na.rm=TRUE)
            sgn <- if(isTRUE(mean((ts - mean(ts))^3) < 0)) -1 else 1
            if(length(pick) == 1L){
                gp@par[pick] <- sgn * (pi/2 - .2)
            } else {
                gp@par[pick[1L]] <- pi/2 - .2
                gp@par[pick[2L]] <- -sgn * pi/4
            }
            pars[[g]][[nitems + 1L]] <- gp
        }
    }
    if(opts$dentype == 'mixture' && !supplied){
        tmp <- length(pars[[1L]][[nitems + 1L]]@par)
        pars[[1L]][[nitems + 1L]]@est[tmp] <- FALSE
        for(g in 1L:Data$ngroups)
            pars[[g]][[nitems + 1L]]@par[tmp] <- g - 1
    }
    pars
}

# Degrees of freedom and number of estimated parameters. Also checks that there are enough
# degrees of freedom, and that the groups have the same response categories when unconstrained
est_count_pars <- function(pars, PrepList, Data, constrain, random, lrPars, hyper, opts,
                           invariance, structure){
    nitems <- Data$nitems
    nresp <- 0L
    for(g in seq_len(Data$ngroups)){
        if(g > 1L && opts$dentype == 'mixture') break
        nresp <- nresp + Data$Freq[[g]]
    }
    df <- if(opts$dentype == 'mixture') prod(PrepList[[1L]]$K) - 1
        else Data$ngroups * (prod(PrepList[[1L]]$K) - 1)
    if(df > 1e10) df <- 1e10
    nestpars <- nconstr <- 0L
    for(g in seq_len(Data$ngroups))
        for(i in seq_len(nitems+1L))
            nestpars <- nestpars + sum(pars[[g]][[i]]@est)
    if(!is.null(random)){
        for(i in seq_len(length(random)))
            nestpars <- nestpars + sum(random[[i]]@est)
    }
    if(length(lrPars))
        nestpars <- nestpars + sum(lrPars@est)
    if(!is.null(hyper))
        nestpars <- nestpars + sum(hyper$pars$est)
    if(!is.null(structure)) nestpars <- nestpars - 1L
    if(length(constrain) > 0L)
        for(i in seq_len(length(constrain)))
            nconstr <- nconstr + length(constrain[[i]]) - 1L
    if(Data$ngroups > 1L && !length(constrain)){
        if(opts$warn && any(invariance %in% c('free_means', 'free_var')) && is.null(opts$technical$PIRT))
            warning('Multiple-group model may not be identified without providing anchor items',
                    call.=FALSE)
        for(j in seq_len(Data$ngroups)){
            if(opts$dentype == 'mixture') break
            tmp <- apply(subset(Data$data, Data$group == Data$groupNames[j]), 2L,
                         function(x) length(unique(na.omit(x)))) == Data$K |
                sapply(PrepList[[j]]$pars[seq_len(Data$nitems)], is, 'btm') |
                sapply(PrepList[[j]]$pars[seq_len(Data$nitems)], is, 'btmspline') |
                sapply(PrepList[[j]]$pars[seq_len(Data$nitems)], is, 'countIRT')
            for(i in which(!tmp)){
                if(any(PrepList[[j]]$pars[[i]]@est) && !isTRUE(opts$technical$IGNOREWARNINGS))
                    stop(paste0('Multiple Group model will not be identified without ',
                                'proper constraints (groups contain missing data patterns ',
                                'where item responses have been completely omitted or, alternatively, ',
                                'the number of categories within each group is not equal to the ',
                                'total number of categories)'),
                         call. = FALSE)
            }
        }
    }
    nestpars <- nestpars - nconstr
    if(opts$dentype == 'EH') nestpars <- nestpars + (opts$quadpts - 1L) * Data$ngroups
    else if(opts$dentype == 'EHW') nestpars <- nestpars + (opts$quadpts - 3L) * Data$ngroups
    if(df <= nestpars && is.null(opts$technical$PIRT) && is.null(Data$contdata))
        stop('Too few degrees of freedom. There are only ', df, ' degrees of freedom but ',
             nestpars, ' parameters were freely estimated.', call.=FALSE)
    df <- df - nestpars
    list(df=df, nestpars=nestpars, nresp=nresp)
}

# lower and upper bound parameters are estimated on the logit scale
est_check_priors <- function(pars, nfact){
    wmsg <- 'Lower and upper bound parameters (g and u) should use \'norm\' (i.e., logit) prior'
    for(g in seq_len(length(pars))){
        for(i in seq_len(length(pars[[1L]]))){
            if(is(pars[[g]][[i]], 'dich')){
                pt <- pars[[g]][[i]]@prior.type
                if(!(pt[length(pt)-1L] %in% c(0L, 1L, 4L))) warning(wmsg, call.=FALSE)
                if(!(pt[length(pt)] %in% c(0L, 1L, 4L))) warning(wmsg, call.=FALSE)
                next
            } else if(is(pars[[g]][[i]], 'partcomp')){
                pt <- pars[[g]][[i]]@prior.type
                if(!(pt[length(pt)-1L] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                if(!(pt[length(pt)] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                next
            } else if(is(pars[[g]][[i]], 'nestlogit')){
                pt <- pars[[g]][[i]]@prior.type
                if(!(pt[nfact + 2L] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                if(!(pt[nfact + 3L] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                next
            }
        }
    }
    invisible(NULL)
}

est_deriv_methods <- function(pars, nitems)
    lapply(pars, function(x) lapply(x[seq_len(nitems)], function(item)
        selectMethod(Deriv, c(class(item), 'matrix'))))
