# log of the marginal pattern likelihoods; uses the underflow-safe values from the
# C++ E-step when available (very long tests can underflow `expected` to 0)
logExpected <- function(rlist){
    if(!is.null(rlist$logexpected)) rlist$logexpected else log(rlist$expected)
}

Estep <- function(pars, Data, gTheta, prior, Prior, Priorbetween, specific, sitems,
                  itemloc, CUSTOM.IND, dentype, ngroups, rlist, full, omp_threads,
                  Etable = TRUE){
    LL <- 0
    tabdata <- if(full) Data$fulldata[[1L]] else Data$tabdatalong
    if(dentype == 'mixture'){
        rlist <- Estep.mixture(pars=pars, tabdata=tabdata, freq=Data$Freq[[1L]],
                               CUSTOM.IND=CUSTOM.IND, Theta=gTheta[[1L]],
                               wmiss=Data$wmiss, prior=Prior, itemloc=itemloc,
                               full=full, Etable=Etable, omp_threads=omp_threads)
        LL <- sum(Data$Freq[[1L]] * logExpected(rlist[[1L]]))
    } else {
        for(g in seq_len(ngroups)){
            freq <- if(full) (if(!is.null(Data$sw)) Data$sw[[g]] else rep(1, nrow(tabdata)))
                else Data$Freq[[g]]
            if(!is.null(attr(gTheta[[g]], 'AQ'))){
                rlist[[g]] <- Estep.AQ(pars=pars[[g]], tabdata=tabdata, freq=freq,
                                       Theta=gTheta[[g]], itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                       omp_threads=omp_threads)
                rlist[[g]]$post <- NULL
            } else if(dentype == 'bfactor'){
                rlist[[g]] <- Estep.bfactor(pars=pars[[g]], tabdata=tabdata, freq=Data$Freq[[g]],
                                            Theta=gTheta[[g]], prior=prior[[g]], wmiss=Data$wmiss,
                                            Priorbetween=Priorbetween[[g]], specific=specific,
                                            sitems=sitems, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                            Etable=Etable, omp_threads=omp_threads)
            } else {
                rlist[[g]] <- Estep.mirt(pars=pars[[g]], tabdata=tabdata, freq=freq,
                                         CUSTOM.IND=CUSTOM.IND, Theta=gTheta[[g]], wmiss=Data$wmiss,
                                         prior=Prior[[g]], itemloc=itemloc, full=full, Etable=Etable,
                                         omp_threads=omp_threads)
            }
            pick_nz <- freq != 0
            LL <- LL + sum(freq[pick_nz] * logExpected(rlist[[g]])[pick_nz], na.rm = TRUE)
            rlist[[g]]$r1[is.nan(rlist[[g]]$r1)] <- 0
        }
    }
    return(list(rlist=rlist, LL=LL))
}

# Estep for mirt
Estep.mirt <- function(pars, tabdata, freq, Theta, prior, itemloc, CUSTOM.IND, wmiss,
                       full = FALSE, omp_threads, itemtrace=NULL, deriv=FALSE, Etable=TRUE)
{
    if(is.null(itemtrace))
        itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                      CUSTOM.IND=CUSTOM.IND, omp_threads=omp_threads)
    if(full && length(freq) == 1L)
        freq <- rep(as.numeric(freq), nrow(tabdata))
    cont.ind <- crm_cont_ind(pars)
    if(length(cont.ind)){
        retlist <- Estep.crm(pars=pars, tabdata=tabdata, freq=freq, Theta=Theta, prior=prior,
                             itemloc=itemloc, wmiss=wmiss, itemtrace=itemtrace,
                             cont.ind=cont.ind, Etable=Etable)
        if(deriv) retlist$itemtrace <- itemtrace
        return(retlist)
    }
    retlist <- if(full) .Call("Estep2", itemtrace, prior, tabdata, freq,
                              wmiss, Etable, omp_threads)
        else .Call("Estep", itemtrace, prior, tabdata, freq,
                   wmiss, Etable, omp_threads)
    if(deriv) retlist$itemtrace <- itemtrace
    return(retlist)
}

# Estep for bfactor
Estep.bfactor <- function(pars, tabdata, freq, Theta, prior, Priorbetween, specific, wmiss,
                          CUSTOM.IND, sitems, itemloc, omp_threads, itemtrace=NULL, Etable=TRUE)
{
    if(is.null(itemtrace))
        itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                      CUSTOM.IND=CUSTOM.IND, omp_threads=omp_threads)
    retlist <- .Call("Estepbfactor", itemtrace, prior, Priorbetween, tabdata,
                     freq, sitems, wmiss, Etable, omp_threads)
    return(retlist)
}

# Estep for mixture Gaussian
Estep.mixture <- function(pars, tabdata, freq, Theta, prior, itemloc, CUSTOM.IND, wmiss,
                          full = FALSE, omp_threads, itemtrace=NULL, deriv = FALSE, Etable=TRUE)
{
    ngroups <- length(pars)
    if(is.null(itemtrace)){
        itemtrace <- vector('list', ngroups)
        for(g in seq_len(ngroups))
            itemtrace[[g]] <- computeItemtrace(pars=pars[[g]], Theta=Theta,
                                               itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                               omp_threads=omp_threads)
    }
    tmp <- .Call("Estep", do.call(rbind, itemtrace),
                 do.call(c, prior), tabdata, freq, wmiss, Etable, omp_threads)
    retlist <- vector('list', ngroups)
    nrows <- nrow(itemtrace[[1L]])
    for(g in seq_len(ngroups))
        retlist[[g]] <- list(r1=tmp$r1[1L:nrows + (g-1)*nrows, ],
                             r1g=tmp$r1g[1L:nrows + (g-1)*nrows],
                             expected= if(g == 1) tmp$expected else NA,
                             logexpected= if(g == 1) tmp$logexpected else NA)
    return(retlist)
}

Mstep <- function(pars, est, longpars, ngroups, J, gTheta, itemloc, PrepList, L, ANY.PRIOR,
                  UBOUND, LBOUND, constrain, DERIV, Prior, rlist, CUSTOM.IND, solnp_args,
                  SLOW.IND, dentype, nfact, Moptim, Mrate, TOL, full,
                  lrPars, keep_vcov_PD, control, nconstrain = NULL, sw = NULL, split_latent = FALSE){
    # taken first because the optimizers below change pars in place
    lr_cov <- if(full && dentype != 'discrete') ExtractGroupPars(pars[[1L]][[J+1L]])$gcov
    if(full && dentype == 'discrete')
        lr_posterior <- lr_discrete_posterior(pars=pars[[1L]], Theta=gTheta[[1L]], prior=Prior[[1L]],
                                              itemloc=itemloc, fulldata=PrepList[[1L]]$fulldata,
                                              CUSTOM.IND=CUSTOM.IND)
    if(split_latent){
        tmp <- Mstep.latent(pars=pars, est=est, longpars=longpars, J=J, gTheta=gTheta,
                            constrain=constrain, nconstrain=nconstrain, LBOUND=LBOUND, UBOUND=UBOUND)
        pars <- tmp$pars; est <- tmp$est; longpars <- tmp$longpars
        if(all(c(LBOUND[est], UBOUND[est]) %in% c(-Inf, Inf))) Moptim <- 'BFGS'
    }
    p <- longpars[est]
    if(length(p)){
        if(Moptim == 'BFGS'){
            if(is.null(control$maxit))
                control$maxit <- max(ceiling(Mrate * 50), 15)
            # tighter than optim's default (sqrt(eps) relative to the full-data
            # objective), which otherwise leaves M-step noise larger than TOL
            if(is.null(control$reltol))
                control$reltol <- 1e-10
            if(is.null(control$parscale))
                control$parscale <- Mstep.parscale(pars=pars, est=est, gTheta=gTheta, J=J,
                                                   L=L, constrain=constrain)
            opt <- try(optim(p, fn=Mstep.LL, gr=Mstep.grad, method='BFGS', control=control,
                             DERIV=DERIV, rlist=rlist, CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                             est=est, longpars=longpars, pars=pars, ngroups=ngroups, J=J, gTheta=gTheta,
                             PrepList=PrepList, L=L, constrain=constrain, nconstrain=nconstrain,
                             ANY.PRIOR=ANY.PRIOR, itemloc=itemloc, keep_vcov_PD=keep_vcov_PD),
                       silent=TRUE)
        } else if(Moptim == 'L-BFGS-B'){
            if(is.null(control$maxit))
                control$maxit <- max(ceiling(Mrate * 50), 15)
            opt <- try(optim(p, fn=Mstep.LL, gr=Mstep.grad, method='L-BFGS-B', control=control,
                             DERIV=DERIV, rlist=rlist, CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                             est=est, longpars=longpars, pars=pars, ngroups=ngroups, J=J, gTheta=gTheta,
                             PrepList=PrepList, L=L, constrain=constrain, nconstrain=nconstrain,
                             ANY.PRIOR=ANY.PRIOR, itemloc=itemloc, keep_vcov_PD=keep_vcov_PD,
                             lower=LBOUND[est], upper=UBOUND[est]),
                       silent=TRUE)
        } else if(Moptim == 'Nelder-Mead'){
            opt <- try(optim(p, fn=Mstep.LL, method='Nelder-Mead', control=control,
                             DERIV=DERIV, rlist=rlist, CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                             est=est, longpars=longpars, pars=pars, ngroups=ngroups, J=J, gTheta=gTheta,
                             PrepList=PrepList, L=L, constrain=constrain, nconstrain=nconstrain,
                             ANY.PRIOR=ANY.PRIOR, itemloc=itemloc, keep_vcov_PD=keep_vcov_PD),
                       silent=TRUE)
        } else if(Moptim == 'SANN'){
            opt <- try(optim(p, fn=Mstep.LL, method='SANN', control=control,
                             DERIV=DERIV, rlist=rlist, CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                             est=est, longpars=longpars, pars=pars, ngroups=ngroups, J=J, gTheta=gTheta,
                             PrepList=PrepList, L=L, constrain=constrain, nconstrain=nconstrain,
                             ANY.PRIOR=ANY.PRIOR, itemloc=itemloc, keep_vcov_PD=keep_vcov_PD),
                       silent=TRUE)
        } else if(Moptim == 'NR'){
            opt <- try(Mstep.NR(p=p, est=est, longpars=longpars, pars=pars, ngroups=ngroups,
                                J=J, gTheta=gTheta, PrepList=PrepList, L=L,  ANY.PRIOR=ANY.PRIOR,
                                constrain=constrain, nconstrain=nconstrain, LBOUND=LBOUND,
                                UBOUND=UBOUND, SLOW.IND=SLOW.IND, itemloc=itemloc,
                                DERIV=DERIV, rlist=rlist, control=control), TRUE)
        } else if(Moptim %in% c('solnp', 'nloptr')){
            optim_args <- list(CUSTOM.IND=CUSTOM.IND, est=est, longpars=longpars, pars=pars,
                               ngroups=ngroups, J=J, gTheta=gTheta, PrepList=PrepList, L=L,
                               ANY.PRIOR=ANY.PRIOR, constrain=constrain, nconstrain=nconstrain,
                               LBOUND=LBOUND, UBOUND=UBOUND, SLOW.IND=SLOW.IND, itemloc=itemloc,
                               DERIV=DERIV, rlist=rlist, keep_vcov_PD=keep_vcov_PD)
            if(Moptim == 'solnp'){
                if(requireNamespace("Rsolnp", quietly = TRUE)){
                    opt <- try(Rsolnp::solnp(p, Mstep.LL_alt, eqfun = solnp_args$eqfun, eqB = solnp_args$eqB,
                                     ineqfun = solnp_args$ineqfun, ineqLB = solnp_args$ineqLB,
                                     ineqUB = solnp_args$ineqUB, LB = solnp_args$LB, UB = solnp_args$UB,
                                     control = solnp_args$control, optim_args=optim_args), silent=TRUE)
                    if(!is(opt, 'try-error')) opt$par <- opt$pars
                } else {
                    stop('Rsolnp package is not available. Please install.', call.=FALSE)
                }
            } else {
                if(requireNamespace("nloptr", quietly = TRUE)){
                    opt <- try(nloptr::nloptr(p, Mstep.LL_alt, Mstep.grad_alt,
                                              lb=solnp_args$lb,
                                              ub=solnp_args$ub,
                                              eval_g_ineq=solnp_args$eval_g_ineq,
                                              eval_jac_g_ineq=solnp_args$eval_jac_g_ineq,
                                              eval_g_eq=solnp_args$eval_g_eq,
                                              eval_jac_g_eq=solnp_args$eval_jac_g_eq,
                                              opts=solnp_args$opts,
                                              optim_args=optim_args),
                               silent=TRUE)
                    if(!is(opt, 'try-error')) opt$par <- opt$solution
                } else {
                    stop('nloptr package is not available. Please install.', call.=FALSE)
                }
            }
        } else if(Moptim == 'nlminb'){
            if(is.null(control$iter.max))
                control$iter.max <- max(ceiling(Mrate * 100), 25)
            opt <- try(nlminb(p, Mstep.LL, Mstep.grad,
                              DERIV=DERIV, rlist=rlist, CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                              est=est, longpars=longpars, pars=pars, ngroups=ngroups, J=J, gTheta=gTheta,
                              PrepList=PrepList, L=L, constrain=constrain, nconstrain=nconstrain,
                              ANY.PRIOR=ANY.PRIOR, itemloc=itemloc, keep_vcov_PD=keep_vcov_PD,
                              lower=LBOUND[est], upper=UBOUND[est], control=control),
                       silent=TRUE)
        } else {
            stop('M-step optimizer not supported', call.=FALSE)
        }
        if(is(opt, 'try-error'))
            stop(opt, call.=FALSE)

        longpars[est] <- opt$par
    }
    if (dentype == "Davidian") {
        optDC <- Mstep.DC.optim(pars=pars, J=J, gTheta=gTheta, constrain=constrain)
        for(g in seq_len(length(pars))){
            tmp <- pars[[g]][[J+1L]]@est
            pick <- pars[[g]][[J+1L]]@parnum[-c(1L:2L)]
            pick2 <- 1L:length(pick) + length(pick) * (g-1L)
            pick3 <- pars[[g]][[J+1L]]@parnum
            longpars[pick3[tmp]] <- c(pars[[g]][[J+1L]]@par[1L:2L], optDC$par[pick2])[tmp]
        }
    }
    if (dentype == "mixture") {
        optMix <- Mstep.mixture(pars=pars, Prior=Prior,
                                J=J, gTheta=gTheta, constrain=constrain)
        for(g in seq_len(length(pars))){
            tmp <- pars[[g]][[J+1L]]@est
            pick <- pars[[g]][[J+1L]]@parnum[length(tmp)]
            if(tmp[length(tmp)])
                longpars[pick] <- optMix[g]
        }
    }
    if(full && dentype == 'discrete'){
        gp <- pars[[1L]][[J+1L]]
        res <- lr_discrete_update(gp, lrPars=lrPars, Theta=gTheta[[1L]], posterior=lr_posterior, w=sw)
        longpars[gp@parnum] <- res$group
        longpars[lrPars@parnum] <- res$beta
    } else if(full){
        res <- Mstep.LR(Theta=gTheta[[1L]], CUSTOM.IND=CUSTOM.IND, pars=pars[[1L]], lrPars=lrPars,
                        itemloc=itemloc, fulldata=PrepList[[1L]]$fulldata, prior=Prior[[1L]], sw=sw,
                        cov=lr_cov)
        longpars[lrPars@parnum] <- res$beta
        longpars[pars[[1L]][[J+1L]]@parnum[pars[[1L]][[J+1L]]@est]] <-
            res$siglong[pars[[1L]][[J+1L]]@est]
    }
    longpars <- longpars_constrain(longpars=longpars, constrain=constrain,
                                   nconstrain=nconstrain)
    longpars
}

# Diagonal preconditioner for the BFGS M-step: parscale = 1/sqrt(|diag(H)|). The curvature is
# close to 0 for a logit(g) or logit(u) near its boundary, and for slopes of rarely used
# categories. Without a limit one step can move these to where their information is numerically
# 0, so scales are at most 10 times the median, or 2 times for the lower and upper asymptotes
Mstep.parscale <- function(pars, est, gTheta, J, L, constrain){
    h <- numeric(length(est))
    limit <- rep(10, length(est))
    usefixed <- pars[[1L]][[1L]]@nfixedeffects > 0
    for(g in seq_along(pars)){
        for(i in seq_len(J + 1L)){
            x <- pars[[g]][[i]]
            if(!any(x@est)) next
            if(i <= J) limit[x@parnum[x@parnames %in% c('g', 'u')]] <- 2
            Theta <- gTheta[[g]]
            if(usefixed && i <= J)
                Theta <- cbind(x@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
            deriv <- try(Deriv(x=x, Theta=Theta, estHess=TRUE), silent=TRUE)
            if(is(deriv, 'try-error') || !is.matrix(deriv$hess) ||
               nrow(deriv$hess) != length(x@parnum)) next
            h[x@parnum] <- abs(diag(deriv$hess))
        }
    }
    if(length(constrain)) h <- as.vector(abs(L) %*% h)
    h <- h[est]
    ok <- is.finite(h) & h > 0
    if(!any(ok)) return(rep(1, sum(est)))
    ps <- numeric(length(h))
    ps[ok] <- 1 / sqrt(h[ok])
    ps[!ok] <- median(ps[ok])
    pmin(ps, limit[est] * median(ps))
}

Mstep.LL <- function(p, est, longpars, pars, ngroups, J, gTheta, PrepList, L, CUSTOM.IND,
                     SLOW.IND, constrain, nconstrain, itemloc, DERIV, rlist, ANY.PRIOR,
                     keep_vcov_PD){
    longpars[est] <- p
    longpars <- longpars_constrain(longpars=longpars, constrain=constrain,
                                   nconstrain=nconstrain)
    pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
    LLs <- numeric(ngroups)
    for(g in seq_len(ngroups)){
        LLs[g] <- LogLikMstep(pars[[g]], Theta=gTheta[[g]], rs=rlist[[g]],
                              itemloc=itemloc, CUSTOM.IND=CUSTOM.IND, any.prior=ANY.PRIOR[g])
        if(any(pars[[g]][[J+1L]]@est))
            LLs[g] <- LLs[g] + Mstep.LL.group(pars=pars[[g]], Theta=gTheta[[g]],
                                              keep_vcov_PD=keep_vcov_PD)
    }
    return(-sum(LLs))
}

Mstep.LL_alt <- function(x0, optim_args){
    return(Mstep.LL(p=x0, est=optim_args$est, longpars=optim_args$longpars, pars=optim_args$pars,
                    ngroups=optim_args$ngroups, J=optim_args$J, gTheta=optim_args$gTheta,
                    PrepList=optim_args$PrepList, L=optim_args$L, CUSTOM.IND=optim_args$CUSTOM.IND,
                    SLOW.IND=optim_args$SLOW.IND, keep_vcov_PD=optim_args$keep_vcov_PD,
                    constrain=optim_args$constrain, nconstrain=optim_args$nconstrain,
                    itemloc=optim_args$itemloc, DERIV=optim_args$DERIV,
                    rlist=optim_args$rlist, ANY.PRIOR=optim_args$ANY.PRIOR))
}

Mstep.LL.group <- function(pars, Theta, keep_vcov_PD){
    pick <- length(pars)
    rr <- pars[[pick]]@rr
    if(pars[[pick]]@itemclass < 0L){
        gp <- pars[[pick]]
        d <- gp@safe_den(gp, Theta)
        LL <- sum(rr * log(d))
    } else {
        gp <- ExtractGroupPars(pars[[pick]])
        chl <- try(chol(gp$gcov), silent=TRUE)
        if(is(chl, 'try-error')){
            if(keep_vcov_PD && all(is.finite(gp$gcov))){
                sds <- diag(sqrt(diag(gp$gcov)))
                smoothed <- cov2cor(smooth.cov(gp$gcov))
                gp$gcov <- sds %*% smoothed %*% sds
            } else return(-1e100)
        }
        if (pars[[pick]]@BFACTOR) {
            theta <- pars[[pick]]@theta
            Thetabetween <- pars[[pick]]@Thetabetween
            nsfact <- ncol(pars[[pick]]@rrs)
            npfact <- ncol(Theta) - nsfact
            pick2 <- 1L:npfact
            LL <- sum(pars[[pick]]@rrb * mirt_dmvnorm(Thetabetween, gp$gmeans[pick2],
                                                      gp$gcov[pick2,pick2,drop=FALSE], log=TRUE))
            for(i in 1L:nsfact){
                pick2 <- npfact + i
                LL <- LL + sum(pars[[pick]]@rrs[,i] * dnorm(theta, gp$gmeans[pick2],
                                                            sqrt(gp$gcov[pick2,pick2]), log=TRUE))
            }
        } else {
            # omit columns for product terms
            LL <- sum(rr * mirt_dmvnorm(Theta[ ,seq_along(gp$gmeans), drop=FALSE],
                                        gp$gmeans, gp$gcov, log=TRUE))
        }
    }
    if(pars[[pick]]@any.prior)
        LL <- LL.Priors(x=pars[[pick]], LL=LL)
    LL
}

Mstep.DC.optim <- function(pars, J, gTheta, constrain) {
    ngroup <- length(pars)
    orgphi <- rr <- mv <- vector("list", ngroup)
    for(g in seq_len(ngroup)){
        gp <- ExtractGroupPars(pars[[g]][[J+1L]])
        orgphi[[g]] <- gp$phi
        mv[[g]] <- c(gp$gmeans, gp$gcov[1L,1L])
        rr[[g]] <- pars[[g]][[J+1L]]@rr
    }
    phi <- do.call(c, orgphi) # adjust based on constrain TODO
    optDC <- nlminb(phi, function (...) -Mstep.DC.LL_group(...),
                    gTheta=gTheta, rr = rr, constrain = constrain,
                    orgphi=orgphi, mv=mv)
    # find equivalent set equal within [-pi/2, pi/2]
    # there's likely an analytical way to do this, but it's not important
    if(!all(optDC$par >= -pi/2 & optDC$par <= pi/2)){
        phi_s <- phi_bound(optDC$par)
        tmp_LL <- 0
        all_signs <- lapply(1L:length(phi_s), function(x) c(-1,1))
        all_signs <- as.matrix(expand.grid(all_signs))
        for(i in seq_len(nrow(all_signs))){
            signs <- all_signs[i, ]
            tmp_LL <- -Mstep.DC.LL_group(phi_s * signs, gTheta=gTheta,
                                         rr = rr, constrain = constrain,
                                         orgphi=orgphi, mv=mv)
            if(isTRUE(all.equal(tmp_LL, optDC$objective))) break
        }
        optDC$par <- phi_s * signs
    }
    optDC$value <- optDC$objective
    optDC # return as long parameter vector for easier transition TODO
}

Mstep.DC.LL <- function (phi, Theta, rr, mv) {
    d <- DC_std_den(Theta, phi=phi, mean=mv[1L], var=mv[2L])
    sum(rr * log(d / sum(d)))
}

Mstep.DC.LL_group <- function (phi, gTheta, rr, constrain, orgphi, mv) {
    ind1 <- 1L
    for(g in seq_len(length(gTheta))){
        ind2 <- length(orgphi[[g]]) + ind1 - 1L
        orgphi[[g]] <- phi[ind1:ind2]
        ind1 <- ind2 + 1L
    }
    # constrain.... TODO
    LL <- 0
    for(g in seq_len(length(gTheta)))
        LL <- LL + Mstep.DC.LL(orgphi[[g]], gTheta[[g]], rr[[g]], mv[[g]])
    LL
}

Mstep.mixture <- function(pars, Prior, gTheta, J, constrain){
    rrs <- sapply(1L:length(pars),
                  function(g) sum(pars[[g]][[J+1L]]@rr))
    total <- sum(rrs)
    prop <- rrs/total
    prop <- ifelse(prop < .0001, .0001, prop)
    prop <- ifelse(prop > 1 - .0001, 1 - .0001, prop)
    lps <- log(prop)
    lps <- lps - lps[1L]
    lps
}

LogLikMstep <- function(x, Theta, itemloc, rs, any.prior, CUSTOM.IND){
    if(!is.null(attr(Theta, 'AQ'))){
        LL <- LogLikMstep.AQ(x=x, Theta=Theta, itemloc=itemloc, rs=rs, CUSTOM.IND=CUSTOM.IND)
    } else {
        suppressWarnings(log_itemtrace <- log(computeItemtrace(pars=x, Theta=Theta,
                                              itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)))
        LL <- sum(rs$r1 * log_itemtrace)
        for(i in crm_cont_ind(x))
            LL <- LL + crm_complete_LL(x[[i]], Theta=Theta,
                                       stats=rs$r1[, itemloc[i]:(itemloc[i] + 2L), drop=FALSE])
    }
    if(any.prior){
        for(i in seq_len(length(x)-1L))
            if(x[[i]]@any.prior)
                LL <- LL.Priors(x=x[[i]], LL=LL)
    }
    return(ifelse(is.finite(LL), LL, -1e100))
}

Mstep.grad <- function(p, est, longpars, pars, ngroups, J, gTheta, PrepList, L, ANY.PRIOR,
                       constrain, nconstrain, itemloc, DERIV, rlist, CUSTOM.IND, SLOW.IND, keep_vcov_PD){
    longpars[est] <- p
    longpars <- longpars_constrain(longpars=longpars, constrain=constrain,
                                   nconstrain=nconstrain)
    pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
    if(pars[[1L]][[J + 1L]]@itemclass %in% c(-1L, -999L)){
        for(g in seq_len(length(pars))){
            gp <- pars[[g]][[J + 1L]]
            pars[[g]][[J + 1L]]@density <- gp@safe_den(gp, gTheta[[g]])
        }
    }
    usefixed <- pars[[1L]][[1]]@nfixedeffects > 0
    for(g in 1:ngroups){
        gp <- ExtractGroupPars(pars[[g]][[J+1]])
        chl <- try(chol(gp$gcov), silent=TRUE)
        if(is(chl, 'try-error')){
            if(keep_vcov_PD && all(is.finite(gp$gcov))){
                sds <- diag(sqrt(diag(gp$gcov)))
                smoothed <- cov2cor(smooth.cov(gp$gcov))
                lower <- smoothed[lower.tri(smoothed)]
                smoothed[lower.tri(smoothed)] <- lower
                gp$gcov <- sds %*% smoothed %*% sds
            }
            pick <- grepl('COV_', names(pars[[g]][[J+1]]@est)) & pars[[g]][[J+1]]@est
            pars[[g]][[J+1]]@par[pick] <- c(gp$gmeans, gp$gcov[lower.tri(gp$gcov, TRUE)])[pick]
        }
    }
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
    if(length(constrain)){
        grad <- g %*% L
    } else {
        grad <- g
    }

    return(-grad[est])
}

Mstep.grad_alt <- function(x0, optim_args){
    return(Mstep.grad(p=x0, est=optim_args$est, longpars=optim_args$longpars, pars=optim_args$pars,
                      ngroups=optim_args$ngroups, J=optim_args$J, gTheta=optim_args$gTheta,
                      PrepList=optim_args$PrepList, L=optim_args$L, CUSTOM.IND=optim_args$CUSTOM.IND,
                      SLOW.IND=optim_args$SLOW.IND, keep_vcov_PD=optim_args$keep_vcov_PD,
                      constrain=optim_args$constrain, nconstrain=optim_args$nconstrain, itemloc=optim_args$itemloc,
                      DERIV=optim_args$DERIV, rlist=optim_args$rlist, ANY.PRIOR=optim_args$ANY.PRIOR))
}

Mstep.NR <- function(p, est, longpars, pars, ngroups, J, gTheta, PrepList, L, ANY.PRIOR,
                     constrain, nconstrain, LBOUND, UBOUND, itemloc, DERIV, rlist, SLOW.IND, control)
{
    plast2 <- plast <- p
    ubound <- UBOUND[est]
    lbound <- LBOUND[est]
    lastchange <- 0
    for(iter in seq_len(control$maxit)){
        longpars[est] <- p
        longpars <- longpars_constrain(longpars=longpars, constrain=constrain,
                                       nconstrain=nconstrain)
        pars <- reloadPars(longpars=longpars, pars=pars, ngroups=ngroups, J=J)
        dd <- .Call('computeDPars', pars, gTheta, matrix(0L, 1L, J), length(est), 1L, 0L, 1L, TRUE)
        if(length(SLOW.IND)){
            for(group in seq_len(ngroups)){
                for (i in SLOW.IND){
                    deriv <- if(i == (J + 1L)){
                        Deriv(pars[[group]][[i]], Theta=gTheta[[group]], estHess=TRUE)
                    } else {
                        DERIV[[group]][[i]](x=pars[[group]][[i]], Theta=gTheta[[group]], estHess=TRUE)
                    }
                    tmp <- pars[[group]][[i]]@parnum
                    dd$grad[tmp] <- deriv$grad
                    dd$hess[tmp, tmp] <- deriv$hess
                }
            }
        }
        if(length(constrain)){
            grad <- updateGrad(dd$grad, L)
            hess <- updateHess(-dd$hess, L)
        } else {
            grad <- dd$grad
            hess <- -dd$hess
        }
        g <- grad[est]
        h <- hess[est, est]
        eh <- try(eigen(h, symmetric=TRUE), TRUE)
        if(is(eh, 'try-error') || any(!is.finite(eh$values)))
            stop('Newton-Raphson Hessian could not be decomposed in the M-step', call. = FALSE)
        lam <- eh$values
        tol_lam <- max(abs(lam)) * 1e-10
        inv_lam <- ifelse(abs(lam) > tol_lam, 1 / abs(lam), 0)
        change <- as.vector(eh$vectors %*% (inv_lam * crossprod(eh$vectors, g)))
        if(all(abs(change) < control$tol) && any(lam < -tol_lam)){
            # converged at a saddle: g ~ 0, so step along the direction of most positive
            # curvature, where the log-likelihood increases to second order either way
            v <- eh$vectors[ , which.min(lam)]
            change <- .1 * v * (if(sum(v * g) < 0) -1 else 1)
        }
        change <- ifelse(change > .25, .25, change)
        change <- ifelse(change < -.25, -.25, change)
        plast2 <- plast
        plast <- p
        p <- p + change
        if(iter > 1L){
            flip <- (sign(lastchange) * sign(change)) == -1L
            p[flip] <- (plast[flip] + p[flip]) / 2
        }
        if(any(p < lbound))
            p[p < lbound] <- (plast[p < lbound] + lbound[p < lbound])/2
        if(any(p > ubound))
            p[p > ubound] <- (plast[p > ubound] + ubound[p > ubound])/2
        dif <- plast - p
        if(all(abs(dif) < control$tol)) break
        lastchange <- change
    }
    return(list(par=p))
}

BL.grad <- function(x, ...){
    numerical_deriv(x, BL.LL, ...)
}

Mstep.LR <- function(Theta, CUSTOM.IND, pars, itemloc, fulldata, prior,
                     lrPars, sw=NULL, cov=NULL){
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                  CUSTOM.IND=CUSTOM.IND)
    mu <- lrPars@mus
    X <- lrPars@X
    cont.ind <- crm_cont_ind(pars)
    ret <- if(length(cont.ind))
        crm_EAPgroup(pars, itemtrace=itemtrace, fulldata=fulldata, Theta=Theta, prior=prior,
                     mu=mu, cont.ind=cont.ind)
        else .Call('EAPgroup', itemtrace, fulldata, Theta, prior, mu)
    scores <- ret[[1L]]; vars <- ret[[2L]]
    w <- if(is.null(sw)) rep(1, nrow(X)) else as.numeric(sw)
    beta <- lr_update_beta(lrPars, XS=crossprod(X, w * scores), cov=cov,
                           absorbed=all(sapply(pars[-length(pars)], function(x) any(x@est))))
    siglong <- colSums(w * vars) / sum(w)
    return(list(beta=beta, siglong=c(rep(0, ncol(Theta)), siglong)))
}

# regression coefficients given the posterior means. When the factors have different predictors the
# update depends on their covariance matrix, as in seemingly unrelated regressions. XS is X'(scores)
lr_update_beta <- function(lrPars, XS, cov, absorbed){
    est <- matrix(lrPars@est, nrow(XS), ncol(XS))
    # the regression intercepts are absorbed by the item intercepts, unless items are fixed. Updating
    # them here as well gives the same estimates in fewer iterations
    if(absorbed) est[1L, ] <- TRUE
    if(all(est)){
        beta <- qr.coef(lrPars@qr_XX$qr, XS)
    } else {
        beta <- matrix(lrPars@par, nrow(XS), ncol(XS))
        inv <- solve(cov)
        A <- kronecker(inv, lrPars@tXX)
        rhs <- as.vector(XS %*% inv)
        beta[est] <- qr.coef(qr(A[est, est, drop=FALSE]),
                             rhs[est] - A[est, !est, drop=FALSE] %*% beta[!est])
    }
    beta[!lrPars@est] <- lrPars@par[!lrPars@est]
    beta
}
