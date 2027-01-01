SE.Numerical <- function(pars, Theta, theta, dentype, itemloc, PrepList, ESTIMATE, constrain, Ls,
                  CUSTOM.IND, specific=NULL, sitems=NULL, EHPrior = NULL, warn, Data, type,
                  delta, lrPars, omp_threads){
    longpars <- ESTIMATE$longpars
    rlist <- ESTIMATE$rlist
    infological=ESTIMATE$infological
    ngroups <- length(pars)
    J <- length(pars[[1L]]) - 1L
    est <- c()
    for(g in seq_len(ngroups))
        for(j in seq_len(J+1L))
            est <- c(est, pars[[g]][[j]]@est)
    shortpars <- longpars[est]
    gstructgrouppars <- vector('list', ngroups)
    for(g in seq_len(ngroups))
        gstructgrouppars[[g]] <- ExtractGroupPars(pars[[g]][[J+1L]])
    for(g in seq_len(ngroups)){
        for(i in seq_len(J)){
            tmp <- c(itemloc[i]:(itemloc[i+1L] - 1L))
            pars[[g]][[i]]@dat <- rlist[[g]]$r1[, tmp]
        }
    }
    if(length(lrPars)){
        est <- c(est, lrPars@est)
        shortpars <- longpars[est]
    }
    hess <- numerical_deriv(shortpars, BL.LL, est=est, longpars=longpars, lrPars=lrPars,
                            pars=pars, ngroups=ngroups, J=J, itemloc=itemloc,
                            Theta=Theta, gTheta=ESTIMATE$gTheta, qmc_logden=ESTIMATE$qmc_logden,
                            PrepList=PrepList, dentype=dentype,
                            constrain=constrain,
                            specific=specific, sitems=sitems, CUSTOM.IND=CUSTOM.IND,
                            EHPrior=EHPrior, Data=Data, theta=theta, type=type,
                            delta = delta, omp_threads=omp_threads, gradient = FALSE)
    Hess <- matrix(0, length(longpars), length(longpars))
    Hess[est, est] <- -hess
    Hess <- updateHess(h=Hess, L=Ls$L)
    info <- as.matrix(Hess[infological, infological])
    info <- add_histogram_info(info, ESTIMATE$histogram)
    ESTIMATE <- loadESTIMATEinfo(info=info, ESTIMATE=ESTIMATE, constrain=constrain, warn=warn)
    return(ESTIMATE)
}

SE.SEM <- function(index, estmat, pars, constrain, Ls, PrepList, list, Theta, theta, dentype, ESTIMATE, DERIV,
                   collectLL, from, to, is.latent, Data, solnp_args, control){
    est <- estmat[,index]
    lrPars <- list$lrPars
    full <- list$full
    TOL <- list$TOL
    dentype <- list$dentype
    itemloc <- list$itemloc
    J <- length(itemloc) - 1L
    L <- Ls$L
    Moptim <- list$Moptim
    sitems <- list$sitems
    specific <- list$specific
    ngroups <- ESTIMATE$ngroups
    NCYCLES <- ESTIMATE$cycles
    if(NCYCLES <= 5L) stop('SEM can not be computed due to short EM history', call.=FALSE)
    prior <- rlist <- vector('list', ngroups)
    estpars <- ESTIMATE$estpars
    redun_constr <- ESTIMATE$redun_constr
    EMhistory <- ESTIMATE$EMhistory
    MLestimates <- EMhistory[nrow(EMhistory), ]
    UBOUND <- ESTIMATE$UBOUND
    LBOUND <- ESTIMATE$LBOUND
    estindex <- estpars
    estindex[estpars] <- est
    rij <- 1
    prodlist <- PrepList[[1L]]$prodlist
    nfact <- ncol(Theta)
    ANY.PRIOR <- rep(FALSE, ngroups)
    converged <- logical(sum(estpars & !redun_constr))
    rijfull <- rep(NA, length(converged))
    if(length(prodlist))
        Theta <- prodterms(Theta, prodlist)
    gTheta <- vector('list', ngroups)
    for(g in seq_len(ngroups)){
        ANY.PRIOR[g] <- any(sapply(pars[[g]], function(x) x@any.prior))
        gTheta[[g]] <- Theta
    }
    converged <- FALSE

    for (cycles in from:to){

        longpars <- MLestimates
        longpars[estindex] <- EMhistory[cycles, estindex]
        longpars <- longpars_constrain(longpars=longpars, constrain=constrain)
        pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
        if(length(lrPars)){
            lrPars@par <- longpars[lrPars@parnum]
            lrPars@beta[] <- matrix(lrPars@par, lrPars@nfixed, lrPars@nfact)
            lrPars@mus <- lrPars@X %*% lrPars@beta
        }
        tmp <- updatePrior(pars=pars, gTheta=gTheta, list=list, ngroups=ngroups,
                           nfact=nfact, lrPars=lrPars, J=J, dentype=dentype,
                           sitems=sitems, cycles=cycles, rlist=rlist, full=full, MC=list$method == 'QMC')
        prior <- tmp$prior; Prior <- tmp$Prior; Priorbetween <- tmp$Priorbetween
        #Estep
        for(g in seq_len(ngroups)){
            if(dentype == 'bfactor'){
                rlist[[g]] <- Estep.bfactor(pars=pars[[g]], tabdata=Data$tabdatalong, freq=Data$Freq[[g]],
                                            Theta=Theta, prior=prior[[g]], wmiss=Data$wmiss,
                                            Priorbetween=Priorbetween[[g]], specific=specific, sitems=sitems,
                                            itemloc=itemloc, CUSTOM.IND=list$CUSTOM.IND, omp_threads=1L)
            } else {
                rlist[[g]] <- Estep.mirt(pars=pars[[g]],
                                         tabdata=if(full) Data$fulldata[[g]] else Data$tabdatalong,
                                         freq=if(full) Data$sw[[g]] else Data$Freq[[g]],
                                         CUSTOM.IND=list$CUSTOM.IND, Theta=Theta, wmiss=Data$wmiss,
                                         prior=Prior[[g]], itemloc=itemloc, full=full, omp_threads=1L)
            }
        }
        for(g in seq_len(ngroups)){
            for(i in 1L:J)
                pars[[g]][[i]]@dat <- rlist[[g]]$r1[, c(itemloc[i]:(itemloc[i+1L] - 1L)),
                                                    drop=FALSE]
            if(dentype == 'bfactor'){
                pars[[g]][[J+1L]]@rrb <- rlist[[g]]$r2
                pars[[g]][[J+1L]]@rrs <- rlist[[g]]$r3
            } else pars[[g]][[J+1L]]@rr <- rlist[[g]]$r1g
        }
        longpars <- Mstep(pars=pars, est=estpars, longpars=longpars, ngroups=ngroups, J=J,
                          gTheta=gTheta, itemloc=itemloc, Prior=Prior, ANY.PRIOR=ANY.PRIOR,
                          PrepList=PrepList, L=L, UBOUND=UBOUND, LBOUND=LBOUND, nfact=nfact,
                          rlist=rlist, constrain=constrain, DERIV=DERIV, keep_vcov_PD=list$keep_vcov_PD,
                          CUSTOM.IND=list$CUSTOM.IND, SLOW.IND=list$SLOW.IND, dentype=dentype,
                          Moptim=Moptim, Mrate=1, TOL=list$MSTEPTOL, solnp_args=solnp_args, full=full,
                          lrPars=lrPars, control=control, sw=if(full) Data$sw[[1L]] else NULL)
        rijlast <- rij
        denom <- (EMhistory[cycles, estindex] - MLestimates[estindex])
        if(denom == 0){
            converged <- FALSE
            break
        }
        rij <- (longpars[estpars & !redun_constr] - MLestimates[estpars & !redun_constr]) / denom
        diff <- abs(rij - rijlast) < TOL
        converged <- diff | converged
        which <- is.na(rijfull) & converged
        rijfull[which] <- rij[which]
        if(all(!is.na(rijfull))){
            converged <- TRUE
            break
        }
    } #END EM

    rijfull[is.na(rijfull)] <- rij[is.na(rijfull)]
    attr(rijfull, 'converged') <- converged
    return(rijfull)
}

SE.simple <- function(PrepList, ESTIMATE, Theta, constrain, Ls, N, type,
                      CUSTOM.IND, SLOW.IND, warn, message, Data, complete){
    pars <- ESTIMATE$pars
    itemloc <- PrepList[[1L]]$itemloc
    ngroups <- length(pars)
    nitems <- length(pars[[1L]]) - 1L
    L <- ESTIMATE$L
    Prior <- ESTIMATE$Prior
    prior <- ESTIMATE$prior
    Priorbetween <- ESTIMATE$Priorbetween
    isbifactor <- length(Priorbetween[[1L]]) > 0L
    if(!isbifactor)
        prior <- Priorbetween <- list(matrix(0))
    sitems <- ESTIMATE$sitems
    iscross <- ifelse(type %in% c('crossprod', 'sandwich'), TRUE, FALSE)
    gitemtrace <- vector('list', ngroups)
    for(g in seq_len(ngroups)){
        gitemtrace[[g]] <- computeItemtrace(pars=pars[[g]], Theta=Theta,
                                            itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
        gp <- ExtractGroupPars(pars[[g]][[nitems+1L]])
        pars[[g]][[nitems+1L]]@mu <- gp$gmeans
        pars[[g]][[nitems+1L]]@sig <- gp$gcov
        pars[[g]][[nitems+1L]]@invsig <- solve(gp$gcov)
        pars[[g]][[nitems+1L]]@meanTheta <- colMeans(Theta)
    }
    npars <- ncol(L)
    gPrior <- t(do.call(rbind, Prior))
    rs <- do.call(rbind, Data$Freq)
    if(iscross && pars[[1L]][[nitems + 1L]]@itemclass == -1L)
        SLOW.IND <- SLOW.IND[SLOW.IND != (nitems + 1L)]
    whichitems <- unique(c(CUSTOM.IND, SLOW.IND))
    infolist <- .Call("computeInfo", pars, Theta, gPrior, prior, do.call(rbind, Priorbetween),
                      Data$tabdatalong, rs, sitems, itemloc, gitemtrace, npars, Data$wmiss,
                      isbifactor, iscross)
    Igrad <- infolist[["Igrad"]]; IgradP <- infolist[["IgradP"]]
    if(length(whichitems)){
        warning('Internal information matrix computations currently not supported for at
        least one of the supplied items. Information matrix/standard errors not computed', call.=FALSE)
        return(ESTIMATE)
    }
    if(type != 'Louis'){
        Iprior <- prior_info(pars, Ls$L, ESTIMATE$estindex_unique)
    }
    Igrad <- updateHess(Igrad, L=Ls$L)
    IgradP <- updateHess(IgradP, L=Ls$L)
    Igrad <- Igrad[ESTIMATE$estindex_unique, ESTIMATE$estindex_unique]
    IgradP <- IgradP[ESTIMATE$estindex_unique, ESTIMATE$estindex_unique]
    Ihess <- complete
    if(!is.null(ESTIMATE$histogram) && type %in% c('sandwich', 'sandwich.Louis'))
        Igrad <- ESTIMATE$histogram$meat
    if(type == 'Louis'){
        info <- add_histogram_info(-Ihess - IgradP + Igrad, ESTIMATE$histogram)
    } else if(type == 'crossprod'){
        info <- add_histogram_info(Igrad + Iprior, ESTIMATE$histogram, ESTIMATE$histogram$crossprod)
    } else if(type == 'sandwich.Louis'){
        tmp <- solve(add_histogram_info(-Ihess - IgradP + Igrad, ESTIMATE$histogram))
        info <- solve(tmp %*% (Igrad + Iprior) %*% tmp)
    } else if(type == 'sandwich'){
        tmp <- -solve(ESTIMATE$hess)
        info <- solve(tmp %*% (Igrad + Iprior) %*% tmp)
    }
    info <- as.matrix(info)
    colnames(info) <- rownames(info) <- names(ESTIMATE$correction)
    ESTIMATE <- loadESTIMATEinfo(info=info, ESTIMATE=ESTIMATE, constrain=constrain, warn=warn)
    return(ESTIMATE)
}

# information contributed by the prior parameter distributions
prior_info <- function(pars, L, estindex_unique){
    Iprior <- matrix(0, nrow(L), ncol(L))
    ind1 <- 1L
    for(group in seq_len(length(pars))){
        for (i in seq_len(length(pars[[group]]))){
            np <- length(pars[[group]][[i]]@par)
            deriv <- DerivativePriors(x=pars[[group]][[i]], grad=numeric(np),
                                      hess=matrix(0, np, np))
            ind2 <- ind1 + np - 1L
            Iprior[ind1:ind2, ind1:ind2] <- deriv$hess
            ind1 <- ind2 + 1L
        }
    }
    Iprior <- -updateHess(Iprior, L=L)
    as.matrix(Iprior[estindex_unique, estindex_unique])
}

# sum of squared sampling weights for each response pattern in the E-step
squared_freq <- function(Data, g, full){
    if(full) return(Data$sw[[g]]^2)
    Freq <- Data$Freq[[g]]
    if(length(Freq) == nrow(Data$data)) return(Freq^2) # rows were not collapsed
    key <- function(x) do.call(paste, c(as.data.frame(x), sep='/'))
    id <- match(key(Data$fulldata[[g]]), key(Data$tabdatalong))
    ws <- rowsum(Data$sw[[g]]^2, group=id)
    ret <- numeric(length(Freq))
    ret[as.integer(rownames(ws))] <- ws[,1L]
    ret
}

# Case-wise scores (parameters by row, response patterns with positive weight by column),
# computed as central differences of the marginal log-likelihood so that all item types,
# latent densities, and latent regression models are supported. With counts = TRUE the
# derivatives of the expected number of cases at each quadrature node are added as columns
casewise_scores <- function(pars, constrain, est, shortpars, longpars, gTheta, list, ngroups,
                            J, dentype, sitems, rlist, full, Data, specific, itemloc, CUSTOM.IND,
                            prior, Prior, Priorbetween, nfact, lrPars, pick, groups,
                            qmc_logden = NULL, counts = FALSE){
    logl <- function(p, d){
        longpars[which(est)[p]] <- shortpars[p] + d
        longpars <- longpars_constrain(longpars, constrain)
        pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
        if(length(lrPars)){
            lrPars@par <- longpars[lrPars@parnum]
            lrPars@beta[] <- matrix(lrPars@par, lrPars@nfixed, lrPars@nfact)
            lrPars@mus <- lrPars@X %*% lrPars@beta
        }
        if(!(dentype %in% c('EH', 'EHW') || !is.null(list$customPriorFun))){
            tmp <- updatePrior(pars=pars, gTheta=gTheta, lrPars=lrPars, list=list,
                               ngroups=ngroups, nfact=nfact, J=J, dentype=dentype,
                               sitems=sitems, cycles=100L, rlist=rlist, full=full, MC=FALSE,
                               qmc_logden=qmc_logden)
            prior <- tmp$prior; Prior <- tmp$Prior; Priorbetween <- tmp$Priorbetween
        }
        Elist <- Estep(pars=pars, Data=Data, gTheta=gTheta, prior=prior, Prior=Prior,
                       Priorbetween=Priorbetween, specific=specific, sitems=sitems,
                       ngroups=ngroups, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                       dentype=dentype, rlist=rlist, full=full, Etable=list$Etable,
                       omp_threads=list$omp_threads)
        ret <- unlist(lapply(groups, function(g) logExpected(Elist$rlist[[g]])))[pick]
        if(counts) ret <- c(ret, unlist(lapply(groups, function(g) Elist$rlist[[g]]$r1g)))
        ret
    }
    delta <- list$delta
    scores <- mySapply(seq_len(length(shortpars)), function(p)
        (logl(p, delta) - logl(p, -delta)) / (2 * delta))
    # mySapply() stacks the parameters by row
    matrix(scores, nrow=length(shortpars))
}

# Middle of the sandwich covariance for sampling weights, sum(w^2 * score %*% t(score)).
# With empirical histograms the scores are first adjusted for the estimated histogram
sampling_meat <- function(pars, L, ngroups, dentype, full, Data, estindex_unique,
                          histogram = NULL, ...){
    # mixtures have one marginal likelihood for all of the classes
    groups <- if(dentype == 'mixture') 1L else seq_len(ngroups)
    freq2 <- unlist(lapply(groups, function(g) squared_freq(Data, g, full)))
    pick <- freq2 > 0
    scores <- if(!is.null(histogram)) histogram$scores
        else casewise_scores(pars=pars, ngroups=ngroups, dentype=dentype, full=full, Data=Data,
                             pick=pick, groups=groups, ...)
    scores <- person_scores(scores, pick=pick, groups=groups, full=full, Data=Data)
    scores <- design_totals(scores, Data$survey_design)
    ret <- crossprod(scores) + prior_info(pars, L, estindex_unique)
    # used by the likelihood-ratio tests and information criteria
    attr(ret, 'scores') <- scores
    ret
}

# Combinations of the histograms' location and scale that the item parameters do not identify.
# Shifting or rescaling theta in some of the groups is not identified when the free item
# parameters can reproduce its effect on every item trace line. The columns of the returned
# matrix are the unidentified directions, with rows for the shift and the scale of group 1,
# then of group 2, and so on. Moments in 'fixed' are known and are therefore left out
histogram_unidentified <- function(pars, constrain, est, shortpars, longpars, gTheta, ngroups,
                                   J, itemloc, CUSTOM.IND, fixed, h = 1e-4){
    traces <- function(pars, Theta)
        lapply(seq_len(ngroups), function(g)
            as.vector(computeItemtrace(pars=pars[[g]], Theta=Theta[[g]], itemloc=itemloc,
                                       CUSTOM.IND=CUSTOM.IND)))
    X <- sapply(seq_len(length(shortpars)), function(p){
        tr <- lapply(c(h, -h), function(d){
            longpars[which(est)[p]] <- shortpars[p] + d
            longpars <- longpars_constrain(longpars, constrain)
            unlist(traces(reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J), gTheta))
        })
        (tr[[1L]] - tr[[2L]]) / (2 * h)
    })
    moved <- function(fn) mapply(function(up, down) (up - down) / (2 * h),
                                 traces(pars, lapply(gTheta, fn, d=h)),
                                 traces(pars, lapply(gTheta, fn, d=-h)), SIMPLIFY=FALSE)
    shift <- moved(function(Theta, d) Theta + d)
    scale <- moved(function(Theta, d) Theta * (1 + d))
    group <- rep(seq_len(ngroups), lengths(shift))
    Y <- matrix(0, length(group), 2L * ngroups)
    for(g in seq_len(ngroups)){
        Y[group == g, 2L * g - 1L] <- shift[[g]]
        Y[group == g, 2L * g] <- scale[[g]]
    }
    ret <- matrix(0, 2L * ngroups, 0L)
    if(all(fixed)) return(ret)
    size <- sqrt(colSums(Y^2))
    sv <- svd(qr.resid(qr(X), t(t(Y) / size)[ , !fixed, drop=FALSE]), nu=0L)
    null <- sv$v[ , sv$d < 1e-4, drop=FALSE]
    ret <- matrix(0, 2L * ngroups, ncol(null))
    ret[!fixed, ] <- null / size[!fixed]
    ret
}

# Effect of estimating the empirical histograms (EH and EHW) on the information matrix. With
# posterior weights p_i, a histogram direction pi * h has the case-wise score p_i'h and the
# information P'P. With C the information shared by the items and the histogram, the
# information about the item parameters that is lost is
#   C (P'P)^- C'
# where C is S'P for the cross-product of the item scores S, and otherwise minus the
# derivative of the expected number of cases at each node.
#
# The mass of each histogram is fixed, as is its mean and variance whenever the items do not
# identify them (EHW standardizes, while in EH they stay at their starting values). In the EM
# algorithm a direction with relative information e moves towards its maximum by a factor of e
# in each cycle, so directions with almost no information also stay at their starting values,
# and are excluded with 'tol'.
#
# Freely estimated latent means and variances are moments of the histograms. Their
# (co)variances follow from the delta method.
#
# Returns the additive changes to the observed information and to the cross-product of the
# scores (see add_histogram_info()), and the case-wise scores and their cross-product after
# removing the influence of the histograms (the middle of the sandwich covariance)
histogram_info <- function(pars, constrain, est, longpars, infological, gTheta, ngroups, J,
                           dentype, Data, itemloc, CUSTOM.IND, Prior, tol = .003, ...){
    parnames <- which(infological)
    gparnum <- lapply(seq_len(ngroups), function(g) pars[[g]][[J+1L]]@parnum[1L:2L])
    moments <- parnames %in% unlist(gparnum)
    est[unlist(gparnum)] <- FALSE
    shortpars <- longpars[est]
    pick <- lapply(seq_len(ngroups), function(g) Data$Freq[[g]] > 0)
    group <- rep(seq_len(ngroups), sapply(pick, sum))
    freq <- unlist(lapply(seq_len(ngroups), function(g) Data$Freq[[g]][pick[[g]]]))
    scores <- matrix(0, length(parnames), length(freq))
    counts <- matrix(0, length(parnames), sum(sapply(gTheta, nrow)))
    if(length(shortpars)){
        tmp <- casewise_scores(
            pars=pars, constrain=constrain, est=est, shortpars=shortpars, longpars=longpars,
            gTheta=gTheta, ngroups=ngroups, J=J, dentype=dentype, Data=Data, itemloc=itemloc,
            CUSTOM.IND=CUSTOM.IND, Prior=Prior, pick=unlist(pick), groups=seq_len(ngroups),
            counts=TRUE, ...)
        scores[!moments, ] <- tmp[ , seq_along(freq)]
        counts[!moments, ] <- tmp[ , -seq_along(freq)]
    }
    fixed <- if(dentype == 'EHW')
        !unlist(lapply(seq_len(ngroups), function(g) pars[[g]][[J+1L]]@est[1L:2L]))
        else logical(2L * ngroups)
    unidentified <- histogram_unidentified(pars=pars, constrain=constrain, est=est,
                                           shortpars=shortpars, longpars=longpars, gTheta=gTheta,
                                           ngroups=ngroups, J=J, itemloc=itemloc,
                                           CUSTOM.IND=CUSTOM.IND, fixed=fixed)
    unidentified <- cbind(unidentified, diag(2L * ngroups)[ , fixed, drop=FALSE])
    # directions are scaled to have an information of 1 if theta were observed
    P <- C <- restrict <- functional <- vector('list', ngroups)
    node_group <- rep(seq_len(ngroups), sapply(gTheta, nrow))
    for(g in seq_len(ngroups)){
        den <- as.vector(Prior[[g]])
        nodes <- den > 1e-12
        den <- den[nodes] / sum(den[nodes])
        N <- sum(Data$Freq[[g]])
        theta <- gTheta[[g]][nodes, 1L]
        itemtrace <- computeItemtrace(pars=pars[[g]], Theta=gTheta[[g]], itemloc=itemloc,
                                      CUSTOM.IND=CUSTOM.IND)[nodes, , drop=FALSE]
        logpost <- Data$tabdatalong[pick[[g]], , drop=FALSE] %*% t(log(pmax(itemtrace, 1e-300)))
        logpost <- t(t(logpost) + log(den))
        post <- exp(logpost - apply(logpost, 1L, max))
        P[[g]] <- matrix(0, length(freq), length(den))
        P[[g]][group == g, ] <- t(t(post / rowSums(post)) / sqrt(den * N))
        C[[g]] <- t(-counts[ , node_group == g, drop=FALSE][ , nodes, drop=FALSE]) / sqrt(den * N)
        mass <- matrix(0, length(den), ngroups)
        mass[ , g] <- 1
        restrict[[g]] <- sqrt(den * N) *
            cbind(mass, cbind(theta, theta^2) %*% unidentified[2L * g - 1:0, , drop=FALSE])
        functional[[g]] <- sqrt(den / N) *
            cbind(theta, (theta - sum(den * theta))^2) %*% t(outer(parnames[moments], gparnum[[g]], '=='))
    }
    P <- do.call(cbind, P)
    restrict <- qr(do.call(rbind, restrict))
    functional <- do.call(rbind, functional)
    basis <- qr.Q(restrict, complete=TRUE)[ , -seq_len(restrict$rank), drop=FALSE]
    P <- P %*% basis
    eig <- eigen(crossprod(sqrt(freq) * P), symmetric=TRUE)
    keep <- eig$values > tol
    basis <- basis %*% eig$vectors[ , keep, drop=FALSE]
    P <- P %*% eig$vectors[ , keep, drop=FALSE]
    C <- t(crossprod(basis, do.call(rbind, C)))
    SP <- scores %*% (freq * P)
    PPinv <- 1 / eig$values[keep]
    H <- PPinv * crossprod(basis, functional)
    Uinv <- try(solve(crossprod(H, eig$values[keep] * H)), silent=TRUE)
    if(is(Uinv, 'try-error')) Uinv <- matrix(0, ncol(H), ncol(H)) # moments not identified
    change <- function(C){
        ret <- -C %*% (PPinv * t(C))
        if(any(moments)){
            B <- diag(length(parnames))[ , moments, drop=FALSE] + C %*% H
            ret <- ret + B %*% Uinv %*% t(B)
        }
        ret
    }
    scores <- scores - C %*% (PPinv * t(P))
    if(any(moments)){
        B <- diag(length(parnames))[ , moments, drop=FALSE] + C %*% H
        scores <- scores + B %*% Uinv %*% t(P %*% H)
    }
    list(info=change(C), crossprod=change(SP), moments=moments, scores=scores,
         meat=scores %*% (freq * t(scores)))
}

# Include the histogram's part of the information, given an information matrix (or the
# cross-product of the scores) that treated the histogram as known
add_histogram_info <- function(info, histogram, change = histogram$info){
    if(is.null(histogram)) return(info)
    info[histogram$moments, ] <- info[ , histogram$moments] <- 0
    info + change
}

SE.Oakes <- function(pick, pars, L, constrain, est, shortpars, longpars,
                     gTheta, list, ngroups, J, dentype, sitems,
                     rlist, full, Data, specific, itemloc, CUSTOM.IND,
                     delta, prior, Prior, Priorbetween, nfact, mixtype,
                     PrepList, ANY.PRIOR, DERIV, SLOW.IND, Norder, omp_threads,
                     lrPars, zero_g = NULL, qmc_logden = NULL){
    r <- 1L
    Richardson <- if(Norder > 2L) TRUE else FALSE
    if(Richardson){
        delta <- delta * 10
        r <- Norder
        Norder <- 2L
        R <- array(0, dim = c(length(shortpars), r, 2L))
    }
    if(is.null(zero_g)){
        grad <- matrix(0, 2L, length(shortpars))
        signs <- c(-1, 1)
    } else {
        grad <- matrix(0, 2L, length(shortpars))
        grad[1L, ] <- zero_g
        signs <- 1
    }
    for(rr in 0L:(r-1L)){
        row <- ifelse(is.null(zero_g), 1L, 2L)
        for(sign in signs){
            longpars_old <- longpars
            lr_mus <- if(length(lrPars)) lrPars@mus
            d <- sign * delta
            longpars[which(est)[pick]] <- shortpars[pick] + d
            longpars <- longpars_constrain(longpars, constrain)
            pars <- reloadPars(longpars=longpars, pars=pars,
                               ngroups=ngroups, J=J)
            if(length(lrPars)){
                lrPars@par <- longpars[lrPars@parnum]
                lrPars@beta[] <- matrix(lrPars@par, lrPars@nfixed, lrPars@nfact)
                lrPars@mus <- lrPars@X %*% lrPars@beta
            }
            if(!(dentype %in% c('EH', 'EHW') || !is.null(list$customPriorFun))){
                tmp <- updatePrior(pars=pars, gTheta=gTheta, lrPars=lrPars,
                                   list=list, ngroups=ngroups, nfact=nfact,
                                   J=J, dentype=dentype, sitems=sitems, cycles=100L,
                                   rlist=rlist, full=full, MC=FALSE, qmc_logden=qmc_logden)
                prior <- tmp$prior; Prior <- tmp$Prior; Priorbetween <- tmp$Priorbetween
            }
            Elist <- Estep(pars=pars, Data=Data, gTheta=gTheta, prior=prior, Prior=Prior,
                           Priorbetween=Priorbetween, specific=specific, sitems=sitems,
                           ngroups=ngroups, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                           dentype=dentype, rlist=rlist, full=full, Etable=list$Etable,
                           omp_threads=omp_threads)
            rlist <- Elist$rlist
            if(length(lrPars) && dentype == 'Gaussian'){
                # posterior from the perturbed parameters, evaluated about the original means
                lr_scores <- lapply(seq_len(ngroups), function(group)
                    lr_moments(pars=pars[[group]], lrPars=lrPars, Theta=gTheta[[group]],
                               prior=Prior[[group]], itemloc=itemloc,
                               fulldata=Data$fulldata[[group]], CUSTOM.IND=CUSTOM.IND,
                               sw=Data$sw[[group]], mus=lr_mus))
            } else if(length(lrPars)){
                lr_scores <- vector('list', ngroups)
                for(group in seq_len(ngroups))
                    lr_scores[[group]] <- lr_discrete_posterior(pars=pars[[group]],
                                                                Theta=gTheta[[group]],
                                                                prior=Prior[[group]], itemloc=itemloc,
                                                                fulldata=Data$fulldata[[group]],
                                                                CUSTOM.IND=CUSTOM.IND)
            }
            longpars <- longpars_old
            pars <- reloadPars(longpars=longpars, pars=pars,
                               ngroups=ngroups, J=J)
            if(length(lrPars)){
                lrPars@par <- longpars[lrPars@parnum]
                lrPars@beta[] <- matrix(lrPars@par, lrPars@nfixed, lrPars@nfact)
                lrPars@mus <- lrPars@X %*% lrPars@beta
            }
            if(pars[[1L]][[J + 1L]]@itemclass == -1L){
                for(g in seq_len(length(pars))){
                    gp <- pars[[g]][[J + 1L]]
                    pars[[g]][[J + 1L]]@density <- gp@safe_den(gp, gTheta[[g]])
                }
            }
            for(g in seq_len(ngroups)){
                for(i in 1L:J)
                    pars[[g]][[i]]@dat <- rlist[[g]]$r1[ , c(itemloc[i]:(itemloc[i+1L] - 1L)),
                                                         drop=FALSE]
                if(dentype == 'bfactor'){
                    pars[[g]][[J+1L]]@rrb <- rlist[[g]]$r2
                    pars[[g]][[J+1L]]@rrs <- rlist[[g]]$r3
                } else pars[[g]][[J+1L]]@rr <- rlist[[g]]$r1g
            }
            usefixed <- pars[[1L]][[1]]@nfixedeffects > 0
            g <- .Call('computeDPars', pars, gTheta, matrix(0L, 1L, J), length(est), 0L,
                       usefixed, 1L, TRUE)$grad
            if(length(SLOW.IND)){
                for(group in seq_len(ngroups)){
                    for (i in SLOW.IND){
                        Thetas <- gTheta[[group]]
                        deriv <- if(i == (J + 1L)){
                            Deriv(pars[[group]][[i]], Theta=Thetas)
                        } else {
                            if(pars[[group]][[i]]@nfixedeffects > 0 && nrow(pars[[group]][[i]]@fixed.design) == 1)
                                Thetas <- cbind(pars[[group]][[i]]@fixed.design[rep(1,nrow(Thetas)),], Thetas)
                            DERIV[[group]][[i]](x=pars[[group]][[i]], Theta=Thetas)
                        }
                        g[pars[[group]][[i]]@parnum] <- deriv$grad
                    }
                }
            }
            if(dentype == 'mixture'){
                mixtype$par <- sapply(1L:length(pars),
                                      function(g) sum(pars[[g]][[J+1L]]@par[length(pars[[g]][[J+1L]]@par)]))
                mixtype$dat <- matrix(sapply(1L:length(pars),
                                             function(g) sum(pars[[g]][[J+1L]]@rr)), 1L)
                deriv <- Deriv.mix(mixtype)
                g[mixtype$parnum] <- deriv$grad
            }
            if(length(lrPars) && dentype == 'Gaussian'){
                for(group in seq_len(ngroups)){
                    gp <- pars[[group]][[J+1L]]
                    deriv <- lr_complete_grad(gp, lrPars, lr_scores[[group]])
                    g[gp@parnum] <- deriv$group
                    g[lrPars@parnum] <- deriv$beta * lrPars@est
                }
            } else if(length(lrPars)){
                for(group in seq_len(ngroups)){
                    gp <- pars[[group]][[J+1L]]
                    g[c(gp@parnum, lrPars@parnum)] <-
                        lr_discrete_deriv(gp, lrPars, Theta=gTheta[[group]],
                                          posterior=lr_scores[[group]], w=Data$sw[[group]],
                                          estHess=FALSE)$grad
                }
            }
            tmp <- g %*% L
            if(pick == 0L) return(tmp[est])
            grad[row, ] <- tmp[est]
            row <- row + 1L
        }
        cfs <- get_deriv_coefs(order=Norder)
        ret <- colSums(cfs * grad) / delta
        if(!Richardson) return(ret)
        delta <- delta / 2
        if(rr == 0L){
            R[, 1L, 1L] <- ret
        } else {
            R[ ,1L, 2L] <- ret
            for (j in 1L:rr)
                R[ ,j + 1L, 2L] <- (4^j*R[ , j, 2L] - R[, j, 1L])/(4^j - 1)
            R[ , , 1L] <- R[ , , 2L]
        }
    }
    R[ , r, 2L]
}

SE.Fisher <- function(PrepList, ESTIMATE, Theta, constrain, Ls, CUSTOM.IND,
                      SLOW.IND, warn, Data, full, omp_threads){
    pars <- ESTIMATE$pars
    Ns <- table(Data$group)
    itemloc <- PrepList[[1L]]$itemloc
    ngroups <- length(pars)
    nitems <- length(pars[[1L]]) - 1L
    L <- Ls$L
    DX <- numeric(ncol(L))
    Prior <- ESTIMATE$Prior
    tabdata <- Data$tabdatalong
    K <- Data$K
    resp <- vector('list', nitems)
    for(i in seq_len(nitems))
        resp[[i]] <- 0L:(K[i]-1L)
    resp <- expand.grid(resp)
    stringfulldata <- apply(resp, 1L, paste, sep='', collapse = '/')
    stringtabdata <- unique(stringfulldata)
    tabdata2 <- lapply(strsplit(stringtabdata, split='/'), as.integer)
    tabdata2 <- do.call(rbind, tabdata2)
    tabdata2[tabdata2 == 99999L] <- NA
    tabdata <- matrix(0L, nrow(tabdata2), sum(K))
    for(i in seq_len(nitems)){
        uniq <- sort(na.omit(unique(tabdata2[,i])))
        if(length(uniq) < K[i]) uniq <- 0L:(K[i]-1L)
        for(j in seq_len(length(uniq)))
            tabdata[,itemloc[i] + j - 1L] <- as.integer(tabdata2[,i] == uniq[j])
    }
    gTheta <- vector('list', ngroups)
    for(g in seq_len(ngroups)){
        PrepList[[g]]$tabdata <- tabdata
        gTheta[[g]] <- Theta
    }
    info_list <- vector('list', ngroups)
    for(g in seq_len(ngroups)){
        info <- 0
        # reset
        for(gg in seq_len(ngroups)){
            for(i in seq_len(nitems)){
                tmp <- c(itemloc[i]:(itemloc[i+1L] - 1L))
                pars[[gg]][[i]]@dat <- pars[[gg]][[i]]@itemtrace <-
                    matrix(0, nrow(Theta), length(tmp))
            }
            pars[[gg]][[nitems + 1L]]@rr <-
                numeric(length(pars[[gg]][[nitems + 1L]]@rr))
        }
        for(pat in seq_len(nrow(tabdata))){
            gtabdata <- PrepList[[g]]$tabdata[pat, , drop=FALSE]
            rlist <- Estep.mirt(pars=pars[[g]], tabdata=gtabdata, freq=1L,
                                CUSTOM.IND=CUSTOM.IND, full=full, wmiss=1/nitems,
                                Theta=Theta, prior=Prior[[g]], itemloc=itemloc,
                                deriv=TRUE, omp_threads=omp_threads)
            for(i in seq_len(nitems)){
                tmp <- c(itemloc[i]:(itemloc[i+1L] - 1L))
                pars[[g]][[i]]@dat <- rlist$r1[, tmp]
                pars[[g]][[i]]@itemtrace <- rlist$itemtrace[, tmp]
            }
            pars[[g]][[nitems + 1L]]@rr <- rlist$r1g
            DX <- .Call('computeDPars', pars, gTheta, matrix(0L, 1L, nitems),
                        ncol(L), 0L, 0L, 1L, TRUE)$grad
            info <- info + DX %*% t(DX) * rlist$expected
        }
        info_list[[g]] <- Ns[g] * info
    }
    info <- Reduce("+", info_list)
    info <- as.matrix(updateHess(info, L=Ls$L)[ESTIMATE$estindex_unique,
                                               ESTIMATE$estindex_unique])
    colnames(info) <- rownames(info) <- names(ESTIMATE$correction)
    ESTIMATE <- loadESTIMATEinfo(info=info, ESTIMATE=ESTIMATE,
                                 constrain=constrain, warn=warn)
    return(ESTIMATE)
}
