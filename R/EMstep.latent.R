# M-step for the latent means and (co)variances of Gaussian models. Given the E-step table the
# latent density part of the complete-data log-likelihood is separate from the item parameters, and
# depends on the table only through its total (n), means (m), and covariance matrix (S). Parameters
# updated here are removed from `est` so that they are skipped by the item parameter optimizer
Mstep.latent <- function(pars, est, longpars, J, gTheta, constrain, nconstrain, LBOUND, UBOUND){
    ret <- list(pars=pars, est=est, longpars=longpars)
    groups <- which(vapply(pars, function(x) any(x[[J+1L]]@est), logical(1L)))
    if(!length(groups)) return(ret)
    gps <- lapply(pars[groups], function(x) x[[J+1L]])
    ok <- vapply(gps, function(gp) gp@itemclass == 0L && !gp@any.prior, logical(1L))
    if(!all(ok)) return(ret)
    latent <- seq_along(est) %in% unlist(lapply(gps, function(gp) gp@parnum))
    # equality constraints must not link latent and item parameters
    constrained <- c(constrain, nconstrain)
    for(con in constrained)
        if(any(latent[con]) && !all(latent[con])) return(ret)
    stats <- Map(latent_suffstats, gps, gTheta[groups])
    if(!all(vapply(stats, function(x) all(is.finite(unlist(x))) && x$n > 0, logical(1L))))
        return(ret)

    for(i in seq_along(gps)){
        parnum <- gps[[i]]@parnum
        if(any(parnum %in% unlist(constrained))) next
        par <- latent_closed_form(gps[[i]], stats[[i]])
        if(is.null(par) || any(par < LBOUND[parnum] | par > UBOUND[parnum])) next
        longpars[parnum] <- par
        est[parnum] <- FALSE
    }
    pick <- est & latent
    if(any(pick)){
        # no closed form (e.g., free covariances with fixed variances)
        opt <- try(nlminb(longpars[pick], latent_LL, latent_grad, pick=pick, longpars=longpars,
                          gps=gps, stats=stats, constrain=constrain, nconstrain=nconstrain,
                          lower=LBOUND[pick], upper=UBOUND[pick]), silent=TRUE)
        if(is(opt, 'try-error') || !all(is.finite(opt$par))) return(ret)
        longpars[pick] <- opt$par
        est[pick] <- FALSE
    }
    for(g in groups) pars[[g]][[J+1L]]@est[] <- FALSE
    list(pars=pars, est=est, longpars=longpars_constrain(longpars=longpars, constrain=constrain,
                                                         nconstrain=nconstrain))
}

latent_suffstats <- function(gp, Theta){
    # omit columns for product terms
    Theta <- Theta[ , seq_len(gp@nfact), drop=FALSE]
    n <- sum(gp@rr)
    m <- colSums(gp@rr * Theta) / n
    dev <- t(t(Theta) - m)
    list(n=n, m=m, S=crossprod(dev, gp@rr * dev) / n)
}

# maximum-likelihood estimates in the order of gp@par, or NULL when there is no closed form
latent_closed_form <- function(gp, stats){
    means <- seq_len(gp@nfact)
    lower <- lower.tri(stats$S, diag=TRUE)
    est_mean <- gp@est[means]
    est_cov <- matrix(FALSE, gp@nfact, gp@nfact)
    est_cov[lower] <- gp@est[-means]
    gcov <- matrix(0, gp@nfact, gp@nfact)
    gcov[lower] <- gp@par[-means]
    offdiag <- lower.tri(stats$S)
    independent <- !any(est_cov[offdiag]) && all(gcov[offdiag] == 0)
    all_or_none <- all(est_mean) || !any(est_mean)
    if(!independent && !(all_or_none && (all(est_cov[lower]) || !any(est_cov)))) return(NULL)
    gmeans <- gp@par[means]
    gmeans[est_mean] <- stats$m[est_mean]
    S <- stats$S + tcrossprod(stats$m - gmeans)
    gcov[est_cov] <- S[est_cov]
    c(gmeans, gcov[lower])
}

latent_LL <- function(p, pick, longpars, gps, stats, constrain, nconstrain){
    longpars[pick] <- p
    longpars <- longpars_constrain(longpars=longpars, constrain=constrain, nconstrain=nconstrain)
    LL <- 0
    for(i in seq_along(gps)){
        gps[[i]]@par <- longpars[gps[[i]]@parnum]
        gp <- ExtractGroupPars(gps[[i]])
        chl <- try(chol(gp$gcov), silent=TRUE)
        if(is(chl, 'try-error')) return(1e100)
        S <- stats[[i]]$S + tcrossprod(stats[[i]]$m - gp$gmeans)
        LL <- LL - stats[[i]]$n / 2 * (2 * sum(log(diag(chl))) + sum(chol2inv(chl) * S))
    }
    -LL
}

latent_grad <- function(p, pick, longpars, gps, stats, constrain, nconstrain){
    longpars[pick] <- p
    longpars <- longpars_constrain(longpars=longpars, constrain=constrain, nconstrain=nconstrain)
    grad <- numeric(length(longpars))
    for(i in seq_along(gps)){
        gps[[i]]@par <- longpars[gps[[i]]@parnum]
        gp <- ExtractGroupPars(gps[[i]])
        inv <- solve(gp$gcov)
        dif <- stats[[i]]$m - gp$gmeans
        dcov <- -stats[[i]]$n * (inv - inv %*% (stats[[i]]$S + tcrossprod(dif)) %*% inv)
        diag(dcov) <- diag(dcov) / 2
        grad[gps[[i]]@parnum] <- c(stats[[i]]$n * inv %*% dif, dcov[lower.tri(dcov, diag=TRUE)])
    }
    for(con in positive_constrain(constrain)) grad[con[1L]] <- sum(grad[con])
    for(con in nconstrain) grad[con[1L]] <- grad[con[1L]] - sum(grad[con[-1L]])
    -grad[pick]
}
