LoadPars <- function(itemtype, itemloc, lambdas, zetas, guess, upper, fulldata, J, K, nfact,
                     parprior, parnumber, estLambdas, BFACTOR = FALSE, mixed.design, customItems,
                     key, gpcm_mats, spline_args, itemnames, monopoly.k, customItemsData, item.Q,
                     factorNames, item_args = list())
{
    definitions <- lapply(itemtype, itemtype_definition)
    is_custom <- vapply(definitions, is.null, logical(1L))
    if(!all(itemtype[is_custom] %in% names(customItems)))
        stop(paste("Unknown itemtype:", paste(itemtype[is_custom], collapse=" ")), call.=FALSE)
    if(length(gpcm_mats)){
        tmp <- unlist(lapply(gpcm_mats, ncol)) # items may be NULL
        if(!all(tmp == nfact))
            stop(paste0('Matricies in gpcm_mats should only have ', nfact, ' column(s)'), call.=FALSE)
    }
    nfixedeffects <- if(is.null(mixed.design)) 0 else ncol(mixed.design$fixed)
    check_itemtypes(definitions, itemtype=itemtype, K=K, nfact=nfact, nfixedeffects=nfixedeffects,
                    mixedmirt=identical(mixed.design$from, 'mixedmirt'))
    item_args <- resolve_item_args(item_args, itemnames=itemnames, itemtype=itemtype)

    #start values and free parameters
    test <- list(itemnames=itemnames, itemtype=itemtype, itemloc=itemloc, K=K, nfact=nfact,
                 factorNames=factorNames, lambdas=lambdas, estLambdas=estLambdas, zetas=zetas,
                 guess=logit(guess), upper=logit(upper), fulldata=fulldata, key=key,
                 gpcm_mats=gpcm_mats, monopoly.k=monopoly.k, item.Q=item.Q,
                 spline_args=spline_args, item_args=item_args)
    setup <- list()
    for(type in unique(itemtype[!is_custom])){
        FUN <- itemtype_definition(type)$setup
        if(!is.null(FUN)) setup[[type]] <- FUN(test)
    }
    items <- lapply(seq_len(J), function(i) item_input(i, test=test, setup=setup[[itemtype[i]]]))
    starts <- vector('list', J)
    for(i in seq_len(J)){
        if(is.null(definitions[[i]]$start)) next
        starts[[i]] <- definitions[[i]]$start(items[[i]])
        names(starts[[i]]$est) <- names(starts[[i]]$par)
    }

    #augment start values and free parameters for mixed effects
    fixed.design.list <- vector('list', J)
    for(i in seq_len(J)) fixed.design.list[[i]] <- matrix(0)
    if(!is.null(mixed.design)){
        fixed.design <- mixed.design$fixed
        betas <- rep(0, ncol(fixed.design))
        estbetas <- rep(TRUE, length(betas))
        names(estbetas) <- names(betas) <- colnames(fixed.design)
        for(i in seq_len(J)){
            if(is.null(starts[[i]])) next
            starts[[i]]$est <- if(mixed.design$has_idesign[i])
                c(estbetas & !is.na(mixed.design$fixed[i,]), starts[[i]]$est)
                else c(!estbetas, starts[[i]]$est)
            starts[[i]]$par <- c(betas, starts[[i]]$par)
        }
        mixed.design$fixed[is.na(mixed.design$fixed)] <- 0
        valid.ints <- ifelse(any(K > 2 & !itemtype_is(itemtype, 'count')), '', 'd')
        if(mixed.design$from != 'mixedmirt') # for partcomp
            valid.ints <- c(valid.ints, paste0('d', 1:nfact))
        for(i in 1L:J){
            if(mixed.design$has_idesign[i] && !is.null(starts[[i]])){
                pick <- names(starts[[i]]$est) %in% valid.ints
                starts[[i]]$est[pick] <- FALSE
                # count items keep their (log mean) intercept as a starting value
                if(!itemtype_is(itemtype[i], 'count'))
                    starts[[i]]$par[pick] <- 0
            }
        }
        if(mixed.design$from == 'mixedmirt'){
            N <- nrow(mixed.design$fixed) / J
            for(i in seq_len(J))
                fixed.design.list[[i]] <- mixed.design$fixed[1L:N + N*(i-1L), , drop = FALSE]
        } else { # TODO from mirt(), for now at least
            tmp <- matrix(0, 1L, ncol=ncol(fixed.design))
            colnames(tmp) <- colnames(fixed.design)
            for(i in seq_len(J))
                fixed.design.list[[i]] <- if(mixed.design$has_idesign[i])
                    fixed.design[itemnames[i] == rownames(fixed.design), , drop = FALSE] else tmp
        }
    }

    #load items
    pars <- vector('list', J)
    for(i in seq_len(J)){
        definition <- definitions[[i]]
        item <- c(items[[i]], list(nfixedeffects=nfixedeffects, fixed.design=fixed.design.list[[i]]))
        pars[[i]] <- if(is.null(definition)){
            load_custom_item(customItems[[itemtype[i]]], item, userdata=customItemsData[[i]])
        } else if(!is.null(definition$create)){
            definition$create(item)
        } else {
            if(!is.null(definition$finish)) starts[[i]] <- definition$finish(starts[[i]], item)
            new_item(definition, starts[[i]], item)
        }
        np <- length(pars[[i]]@par)
        pars[[i]]@parnum <- parnumber:(parnumber + np - 1L)
        parnumber <- parnumber + np
    }

    #priors
    for(i in seq_len(J)){
        names(pars[[i]]@parnum) <- names(pars[[i]]@par)
        if(!is.null(parprior)){
            for(j in seq_len(length(parprior))){
                tmp <- pars[[i]]@parnum %in% as.numeric(parprior[[j]][1L:(length(parprior[[j]])-3L)])
                if(any(tmp)){
                    pars[[i]]@any.prior <- TRUE
                    p2 <- as.numeric(parprior[[j]][length(parprior[[j]])])
                    p1 <- as.numeric(parprior[[j]][length(parprior[[j]])-1L])
                    type <- parprior[[j]][length(parprior[[j]])-2L]
                    pars[[i]]@prior.type[tmp] <- switch(type, norm=1L, lnorm=2L, beta=3L, expbeta=4L, 0L)
                    whc <- which(tmp)
                    for(w in 1:length(whc)){
                        pars[[i]]@par[whc[w]] <- switch(type[w],
                                                     'norm'=pars[[i]]@par[whc[w]],
                                                     'lnorm'=exp(p1[w]),
                                                     'beta'=(p1[w]-1)/(p1[w] + p2[w] - 2),
                                                     'expbeta'=expbeta_sv(p1[w], p2[w]))
                        if(type[w] == 'lnorm')
                            pars[[i]]@lbound[whc[w]] <- 0
                        if(type[w] == 'beta'){
                            pars[[i]]@lbound[whc[w]] <- 0
                            pars[[i]]@ubound[whc[w]] <- 1
                        }
                    }
                    pars[[i]]@prior_1[tmp] <- p1
                    pars[[i]]@prior_2[tmp] <- p2
                }
            }
        }
    }
    attr(pars, 'parnumber') <- parnumber
    return(pars)
}

LoadGroupPars <- function(gmeans, gcov, estgmeans, estgcov, parnumber, parprior, dentype, Rasch = FALSE,
                          customGroup = NULL, dcIRT_nphi = NULL, ...){
    if (dentype != 'Davidian') {
        if(!is.null(customGroup)){
            par <- customGroup@par
            parnum <- parnumber:(parnumber + length(par) - 1L)
            customGroup@parnum <- parnum
            return(customGroup)
        } else {
            nfact <- length(gmeans)
            den <- Theta_mvtnorm_den
            fn <- paste('COV_', 1L:nfact, sep='')
            FNCOV <- outer(fn, 1L:nfact, FUN=paste, sep='')
            FNMEANS <- paste('MEAN_', 1L:nfact, sep='')
            tri <- lower.tri(gcov, diag=TRUE)
            par <- c(gmeans, gcov[tri])
            parnum <- parnumber:(parnumber + length(par) - 1L)
            if(Rasch) diag(estgcov) <- TRUE
            est <- c(estgmeans,estgcov[tri])
            names(parnum) <- names(par) <- names(est) <- c(FNMEANS,FNCOV[tri])
            tmp <- matrix(-Inf, nfact, nfact)
            diag(tmp) <- 1e-4
            lbound <- c(rep(-Inf, nfact), tmp[tri])
            Nans <- rep(NaN,length(par))
            if(dentype == 'mixture'){
                par <- c(par, "PI" = 0)
                est <- c(est, "PI" = TRUE)
                parnum <- c(parnum, max(parnum)+1L)
                Nans <- c(Nans, NaN)
                lbound <- c(lbound, -Inf)
            }
            ubound <- rep(Inf, length(par))
            ret <- new('GroupPars', par=par, est=est, parnames=names(est),
                       nfact=nfact, any.prior=FALSE, den=den,
                       safe_den=den, parnum=parnum, lbound=lbound, ubound=ubound,
                       prior.type=rep(0L, length(par)), prior_1=Nans, prior_2=Nans, rrb=0, rrs=matrix(0),
                       BFACTOR=FALSE, itemclass=0L, dentype=dentype)
            return(ret)
        }
    } else {
        nfact <- length(gmeans)
        if (nfact > 1) stop("Multidimensional DC-IRT models are not supported.", call.=FALSE)
        # DC Density:
        den <- Theta_DC_den
        fn <- paste('COV_', 1L:nfact, sep='')
        FNCOV <- outer(fn, 1L:nfact, FUN=paste, sep='')
        FNMEANS <- paste('MEAN_', 1L:nfact, sep='')
        FNPHI <- paste('PHI_', 1L:dcIRT_nphi, sep='')
        tri <- lower.tri(gcov, diag=TRUE)
        phi <- rep(1.570789, dcIRT_nphi)
        estphi <- rep(T, dcIRT_nphi)
        par <- c(gmeans, gcov[tri], phi)
        parnum <- parnumber:(parnumber + length(par) - 1L)
        if(Rasch) diag(estgcov) <- TRUE
        est <- c(estgmeans,estgcov[tri], estphi)
        names(parnum) <- names(par) <- names(est) <- c(FNMEANS,FNCOV[tri],FNPHI)
        tmp <- matrix(-Inf, nfact, nfact)
        diag(tmp) <- 1e-4
        lbound <- c(rep(-Inf, nfact), tmp[tri], rep(-pi/2, dcIRT_nphi))
        ubound <- c(rep(Inf, length(par)-dcIRT_nphi), rep(pi/2, dcIRT_nphi))
        Nans <- rep(NaN,length(par))
        ret <- new('GroupPars', par=par, est=est, parnames=names(est),
               nfact=nfact, any.prior=FALSE, den=den,
               safe_den=den, parnum=parnum, lbound=lbound, ubound=ubound,
               prior.type=rep(0L, length(par)), prior_1=Nans, prior_2=Nans, rrb=0, rrs=matrix(0),
               BFACTOR=FALSE, itemclass=0L, dentype = 'Davidian')
        return(ret)
      }
}

Theta_mvtnorm_den <- function(obj, Theta){
    gpars <- ExtractGroupPars(obj)
    mu <- gpars$gmeans
    sigma <- gpars$gcov
    d <- mirt_dmvnorm(Theta, mean=mu, sigma=sigma)
    d <- ifelse(d < 1e-300, 1e-300, d)
    d
}

Theta_DC_den <- function(obj, Theta) {
    gpars <- ExtractGroupPars(obj)
    DC_std_den(Theta, phi=gpars$phi, mean=gpars$gmeans, var=gpars$gcov[1L,1L])
}

# Davidian curve density standardized to the group mean and variance (Woods & Lin,
# 2009). If Z has density h(z) = dcurver::ddc(z, phi) with mean m and sd s, then
# theta = mean + sqrt(var) * (Z - m) / s has density
#   (s / sqrt(var)) * h(m + s * (theta - mean) / sqrt(var)),
# whose mean and variance are exactly 'mean' and 'var' for every phi
DC_std_den <- function(Theta, phi, mean = 0, var = 1){
    ms <- DC_moments(phi)
    sd <- sqrt(var)
    ms[2L] / sd * dcurver::ddc(ms[1L] + ms[2L] * (Theta - mean) / sd, phi = phi)
}

# mean and sd of dcurver::ddc(., phi). ddc / dnorm is a squared polynomial of degree
# <= 20 (k <= 10), so Gauss-Hermite quadrature (weight dnorm) with 24 nodes, exact up to
# degree 47, gives the moments exactly.
DC_moments <- function(phi){
    gh <- DC_GH_nodes()
    w <- gh$w * dcurver::ddc(gh$x, phi = phi) / dnorm(gh$x)
    w <- w / sum(w)
    m <- sum(w * gh$x)
    c(m, sqrt(sum(w * (gh$x - m)^2)))
}

DC_GH_nodes <- local({
    nodes <- NULL
    function(){
        if(is.null(nodes)){
            # Golub-Welsch for the probabilists' Hermite polynomials
            n <- 24L
            Jm <- matrix(0, n, n)
            off <- sqrt(seq_len(n - 1L))
            Jm[cbind(1L:(n-1L), 2L:n)] <- off
            Jm[cbind(2L:n, 1L:(n-1L))] <- off
            e <- eigen(Jm, symmetric = TRUE)
            nodes <<- list(x = e$values, w = e$vectors[1L, ]^2)
        }
        nodes
    }
})

Theta_discrete_den <- function(obj, Theta, mus = 0){
    if(length(Theta) == 1) return(1)
    par <- obj@par
    if(length(mus) > 1L){
        ret <- lr_discrete_probs(obj, Theta=Theta, mus=mus)
    } else if(length(obj@structure)){
        d <- exp(obj@structure %*% par)
        d[length(d)] <- 1
        ret <- as.vector(d / sum(d))
    } else {
        d <- c(exp(par), 1)
        ret <- d / sum(d)
    }
    ret
}
# Data-driven starting values for the Thissen-Steinberg multiple-choice model. Examinees
# are grouped by a rest score (keyed responses on the remaining items); the log-proportion
# of each option is regressed on the group means to obtain rough slopes and intercepts, and the
# option proportions in the lowest group approximate the DK guessing probabilities
mcm_startvalues <- function(fulldata, itemloc, i, K, key, itemtype, lambdas){
    Ki <- K[i]
    nfact <- length(lambdas)
    cols <- itemloc[i]:(itemloc[i+1L] - 1L)
    phat <- pmax(colMeans(fulldata[, cols, drop=FALSE]), 1e-3)
    akey <- if(any(lambdas != 0)) lambdas / sqrt(sum(lambdas^2)) else lambdas
    default <- c(lambdas / 2, 0, rep(Ki/2, Ki), 0, log(Ki * phat), rep(0, Ki))
    default[nfact + 1L + key[i]] <- Ki
    keyed <- itemtype_is(itemtype, 'key', c('optional', 'required'))
    keycols <- c(itemloc[-length(itemloc)][keyed] + key[keyed] - 1L,
                 itemloc[-length(itemloc)][!keyed & K == 2L] + 1L)
    keycols <- setdiff(keycols, cols)
    if(length(keycols) < 2L) return(default)
    resp <- rowSums(fulldata[, cols, drop=FALSE]) > 0
    score <- rowSums(fulldata[resp, keycols, drop=FALSE])
    if(sd(score) == 0) return(default)
    z <- (score - mean(score)) / sd(score)
    grp <- findInterval(z, unique(quantile(z, c(.2, .4, .6, .8))), left.open=TRUE)
    grp <- as.integer(factor(grp))
    if(max(grp) < 3L) return(default)
    X <- fulldata[resp, cols, drop=FALSE]
    zbar <- as.vector(tapply(z, grp, mean))
    lp <- log(apply(X, 2L, \(x) (tapply(x, grp, sum) + .5) / (tabulate(grp) + .5*Ki)))
    b <- apply(lp, 2L, \(y) cov(zbar, y) / var(zbar))
    cc <- colMeans(lp) - b * mean(zbar)
    bDK <- min(b) - .5
    skey <- b[key[i]] - bDK
    if(!is.finite(skey) || skey < .5) return(default)
    pi <- exp(lp[1L, ]) / sum(exp(lp[1L, ]))
    ak <- pmin(pmax(Ki * (b - bDK) / skey, .1), 2 * Ki)
    ak[key[i]] <- Ki
    c(akey * skey / Ki, 0, ak, 0, cc - mean(cc), log(pi / pi[1L]))
}
