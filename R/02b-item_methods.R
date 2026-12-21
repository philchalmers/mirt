# valid itemtype inputs

# flag to indicate an experimental item type (requires an S4 initializer in the definitions below)
# note: cannot match Valid_iteminputs

Luo2001Set <- function(){
    nms <- c('alm', 'hcm', 'paralla', 'sslm')
    ret <- c(paste0('g', nms), nms)
    ret
}


Experimental_itemtypes <- function() c('experimental', 'grsmIRT', 'fivePL', 'cll', 'ull',
                                       Luo2001Set())

# NOTE: probably want generalized version of line line 6, at least GHCM

Valid_iteminputs <- function() c('Rasch', '1PL', '2PL', '3PL', '3PLu', '4PL', '5PL', 'CLL', 'ULL',
                                 'graded', 'grsm', 'gpcm', 'gpcmIRT', 'PCgraded',
                                 'rsm', 'nominal','PC1PL', 'PC2PL','PC3PL', '2PLNRM', '3PLNRM', '3PLuNRM', '4PLNRM',
                                 'ideal', 'lca', 'spline', 'monospline',
                                 'monopoly', 'ggum', 'sequential', 'Tutz', 'gsequential', 'mcm',
                                 'btm', 'btmspline',
                                 'poisson', 'rpcm', 'negbin', 'cmp', 'ibm', 'crm', Experimental_itemtypes())

ordinal_itemtypes <- function() c('dich', 'fivePL', 'graded', 'gpcm', 'sequential', 'gsequential', 'cll', 'ull',
                                  'ggum', 'rating', 'spline', 'monospline', 'monopoly',
                                  'partcomp', 'rsm', 'ideal', 'gpcmIRT', 'grsmIRT',
                                  'GUM', 'PCgraded')

# Indicate which functions should use the R function instead of those written in C++
Use_R_ProbTrace <- function() c('custom', 'spline', 'monospline', 'sequential', 'Tutz', 'gsequential', 'Luo2001', 'PCgraded', 'mcm',
                                'btm', 'btmspline',
                                'poisson', 'negbin', 'cmp', 'ibm', 'crm',
                                Experimental_itemtypes())

Use_R_Deriv <- function() c('custom', 'rating', 'partcomp', 'nestlogit', 'spline', 'monospline', 'sequential', 'Tutz',
                            'gsequential', 'Luo2001', 'PCgraded', 'mcm',
                            'btm', 'btmspline',
                            'poisson', 'negbin', 'cmp', 'ibm', 'crm', Experimental_itemtypes())

#--------------------------------------------------------------------
# Item model definitions

setClass("dich", contains = 'AllItemsClass')

setMethod(
    f = "print",
    signature = signature(x = 'dich'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'dich'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'dich'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'dich'),
    definition = function(x){
        par <- x@par
        d <- par[x@nfact+1L]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'dich'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 rnorm(1L),
                 rnorm(1L, -2, .5),
                 rnorm(1L, 2, .5))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'dich'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.mirt <- function(par, Theta, asMatrix = FALSE, ot = 0)
{
    return(.Call("traceLinePts", par, Theta, ot))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'dich', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        P <- P.mirt(x@par, Theta=Theta, ot=ot)
        return(P)
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'dich', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- .Call('dparsDich', x@par, Theta, estHess, x@dat, offterm)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'dich', Theta = 'matrix'),
    definition = function(x, Theta){
        N <- nrow(Theta)
        nfact <- ncol(Theta)
        parlength <- length(x@par)
        u <- antilogit(x@par[parlength])
        g <- antilogit(x@par[parlength - 1L])
        d <- x@par[parlength - 2L]
        a <- x@par[seq_len(nfact)]
        Pstar <- P.mirt(c(a, d, -999, 999), Theta)[,2L]
        grad <- hess <- vector('list', 2L)
        grad[[1L]] <- grad[[2L]] <- hess[[1L]] <- hess[[2L]] <- matrix(0, N, nfact)
        for(i in seq_len(nfact)){
            grad[[2L]][ ,i] <- (u-g) * a[i] * (Pstar * (1 - Pstar))
            grad[[1L]][ ,i] <- -1 * grad[[2L]][ ,i]
            hess[[2L]][ ,i] <- 2 * (u - g) * a[i]^2 * ((1 - Pstar)^2 * Pstar) -
                (u - g) * a[i]^2 * (Pstar * (1 - Pstar))
            hess[[1L]][ ,i] <- -1 * hess[[2L]][ ,i]
        }
        return(list(grad=grad, hess=hess))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'dich', Theta = 'matrix'),
    definition = function(x, Theta){
        parlength <- length(x@par)
        g <- antilogit(x@par[parlength - 1L])
        u <- antilogit(x@par[parlength])
        P <- ProbTrace(x, Theta)
        sigma <- (P[, 2L] - g) / (u - g)
        W <- (u - g) * sigma * (1 - sigma)
        ret <- cbind(Theta * W, W, (1 - sigma) * g * (1 - g), sigma * u * (1 - u))
        ret
    }
)

# ----------------------------------------------------------------

setClass("graded", contains = 'AllItemsClass')

setMethod(
    f = "print",
    signature = signature(x = 'graded'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'graded'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'graded'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'graded'),
    definition = function(x){
        par <- x@par
        d <- par[-seq_len(x@nfact)]
        d
    }
)

setMethod(
    f = "CheckIntercepts",
    signature = signature(x = 'graded'),
    definition = function(x){
        z <- ExtractZetas(x)
        return(all(sort(z, decreasing = TRUE) == z))
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'graded'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 sort(rnorm(x@ncat-1L, sd = 2), decreasing=TRUE))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'graded'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.poly <- function(par, Theta, itemexp = FALSE, ot = 0)
{
    return(.Call('gradedTraceLinePts', par, Theta, itemexp, ot, FALSE))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'graded', Theta = 'matrix'),
    definition = function(x, Theta, itemexp = TRUE, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        return(P.poly(x@par, Theta=Theta, itemexp=itemexp, ot=ot))
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'graded', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- .Call("dparsPoly", x@par, Theta, offterm, x@dat,
            length(x@par) - ncol(Theta), estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'graded', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        P <- ProbTrace(x, Theta, itemexp = FALSE)
        grad <- hess <- vector('list', x@ncat)
        for(i in seq_len(x@ncat))
            grad[[i]] <- hess[[i]] <- matrix(0, nrow(Theta), x@nfact)
        for(j in seq_len(x@nfact)){
            for(i in seq_len(ncol(P)-1L)){
                w1 <- P[,i] * (1-P[,i]) * a[j]
                w2 <- P[,i+1L] * (1-P[,i+1L]) * a[j]
                grad[[i]][ ,j] <- w1 - w2
                hess[[i]][ ,j] <- a[j]^2 * (2 * P[ ,i] * (1 - P[,i])^2 -
                                                P[ ,i] * (1 - P[,i]) -
                                                2 * P[ ,i+1L] * (1 - P[,i+1L])^2 +
                                                P[ ,i+1L] * (1 - P[,i+1L]))
            }
        }
        return(list(grad=grad, hess=hess))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'graded', Theta = 'matrix'),
    definition = function(x, Theta){
        P <- ProbTrace(x, Theta, itemexp=FALSE)
        P <- P[,-c(1, ncol(P)), drop=FALSE]
        PQ <- P * (1 - P)
        ret <- cbind(Theta * rowSums(PQ), PQ)
        ret
    }
)

# ----------------------------------------------------------------

setClass("rating", contains = 'AllItemsClass')

setMethod(
    f = "print",
    signature = signature(x = 'rating'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'rating'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'rating'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'rating'),
    definition = function(x){
        par <- x@par
        d <- par[-c(seq_len(x@nfact), length(par))]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'rating'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 sort(rnorm(x@ncat-1L, sd = 2), decreasing=TRUE),
                 rnorm(1L))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'rating'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.rating <- function(par, Theta, itemexp = FALSE, ot = 0)
{
    return(.Call('gradedTraceLinePts', par, Theta, itemexp, ot, TRUE))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'rating', Theta = 'matrix'),
    definition = function(x, Theta, itemexp = TRUE, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        return(P.rating(x@par, Theta=Theta, itemexp=itemexp, ot=ot))
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'rating', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        hess <- matrix(0, length(x@par), length(x@par))
        dat <- x@dat
        nfact <- x@nfact
        a <- x@par[seq_len(nfact)]
        d <- ExtractZetas(x)
        nzetas <- length(d)
        shiftind <- length(x@par)
        shift <- x@par[shiftind]
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        par <- c(a, d + shift)
        P <- P.poly(par=par, Theta=Theta, ot=offterm)
        ret <- .Call("dparsPoly", par, Theta, offterm, x@dat,
                     length(d), estHess)
        grad <- ret$grad
        hess <- ret$hess
        hess <- cbind(hess, rep(0, nrow(hess)))
        hess <- rbind(hess, rep(0, ncol(hess)))
        dc <- numeric(1L)
        Pfull <- P
        PQfull <- Pfull * (1-Pfull)
        P <- P.poly(c(a, d + shift), Theta, itemexp=TRUE, ot=offterm)
        rs <- dat
        for(i in seq_len(ncol(rs)))
            dc <- dc + rs[,i]/P[,i] * (PQfull[,i] - PQfull[,i+1L])
        dc <- sum(dc)
        grad <- c(grad, dc)
        if(estHess){
            cind <- ncol(hess)
            ddc <- numeric(nrow(P))
            for(i in seq_len(ncol(rs)))
                ddc <- ddc + rs[,i]/P[,i]  * (Pfull[,i] - 3*Pfull[,i]^2 + 2*Pfull[,i]^3 -
                    Pfull[,i+1L] + 3*Pfull[,i+1L]^2 - 2*Pfull[,i+1L]^3) -
                    rs[,i]/P[,i]^2 * (PQfull[,i] - PQfull[,i+1L])^2
            hess[cind, cind] <- sum(ddc)
            for(i in seq_len(nzetas))
                hess[cind, nfact + i] <- hess[nfact + i, cind] <-
                    sum((rs[,i]/P[,i] * (-Pfull[,i+1L] + 3*Pfull[,i+1L]^2 - 2*Pfull[,i+1L]^3) -
                    rs[,i]/P[,i]^2 * (PQfull[,i] - PQfull[,i+1L]) * (-PQfull[,i+1L]) +
                    rs[,i+1L]/P[,i+1L] * (Pfull[,i+1L] - 3*Pfull[,i+1L]^2 + 2*Pfull[,i+1L]^3) -
                    rs[,i+1L]/P[,i+1L]^2 * (PQfull[,i+1L] - PQfull[,i+2L]) * (PQfull[,i+1L])))
            for(j in seq_len(nfact)){
                tmp <- 0
                for(i in seq_len(ncol(rs)))
                        tmp <- tmp + (rs[,i]/P[,i] * Theta[,j] *
                                          (Pfull[,i] - 3*Pfull[,i]^2 + 2*Pfull[,i]^3 -
                                               Pfull[,i+1L] + 3*Pfull[,i+1L]^2 - 2*Pfull[,i+1L]^3) -
                                 rs[,i]/P[,i]^2 * (PQfull[,i] - PQfull[,i+1L]) * Theta[,j] *
                                      (PQfull[,i] - PQfull[,i+1L]))
                hess[cind, j] <- hess[j, cind] <- sum(tmp)
            }
        }
        ret <- list(grad=grad, hess=hess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'rating', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        P <- ProbTrace(x, Theta, itemexp = FALSE)
        grad <- hess <- vector('list', x@ncat)
        for(i in seq_len(x@ncat))
            grad[[i]] <- hess[[i]] <- matrix(0, nrow(Theta), x@nfact)
        for(j in seq_len(x@nfact)){
            for(i in seq_len(ncol(P)-1L)){
                w1 <- P[,i] * (1-P[,i]) * a[j]
                w2 <- P[,i+1L] * (1-P[,i+1L]) * a[j]
                grad[[i]][ ,j] <- w1 - w2
                hess[[i]][ ,j] <- a[j]^2 * (2 * P[ ,i] * (1 - P[,i])^2 -
                                                P[ ,i] * (1 - P[,i]) -
                                                2 * P[ ,i+1L] * (1 - P[ ,i+1L])^2 +
                                                P[ ,i+1L] * (1 - P[ ,i+1L]))
            }
        }
        return(list(grad=grad, hess=hess))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'rating', Theta = 'matrix'),
    definition = function(x, Theta){
        # boundaries Pstar_k = plogis(a'theta + d_k + c)
        nfact <- x@nfact
        a <- x@par[seq_len(nfact)]
        d <- ExtractZetas(x)
        nb <- length(d)
        npar <- length(x@par)
        PS <- plogis(outer(as.vector(Theta %*% a), d + x@par[npar], '+'))
        psi <- PS * (1 - PS)
        B1 <- array(0, c(nrow(Theta), nb, npar))
        for(j in seq_len(nfact)) B1[,,j] <- psi * Theta[,j]
        for(k in seq_len(nb)) B1[,k,nfact+k] <- psi[,k]
        B1[,,npar] <- psi
        dP_from_dp1(boundary2cat(B1))
    }
)

# ----------------------------------------------------------------

setClass("gpcm", contains = 'AllItemsClass',
         representation = representation(mat='logical'))

setMethod(
    f = "print",
    signature = signature(x = 'gpcm'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'gpcm'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'gpcm'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'gpcm'),
    definition = function(x){
        par <- x@par
        d <- par[(length(par)-x@ncat+1L):length(par)]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'gpcm'),
    definition = function(x){
        ns <- sum(grepl('ak', x@parnames))
        par <- c(rlnorm(x@nfact, meanlog=-.2, sdlog=.5), rep(NA, ns), 0,
                 sort(rnorm(x@ncat-1L, sd = 2), decreasing=TRUE))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'gpcm'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.gpcm <- function(par, Theta, ot = 0, mat = FALSE, returnNum = FALSE)
{
    return(.Call("gpcmTraceLinePts", par, Theta, ot, FALSE, mat, returnNum))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'gpcm', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        return(P.gpcm(x@par, Theta=Theta, ot=ot, mat=x@mat))
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'gpcm', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- .Call("dparsNominal", x, Theta, offterm, FALSE, estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'gpcm', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        d <- ExtractZetas(x)
        ak <- 0:(x@ncat - 1L)
        P <- P.nominal(c(a, ak, d), ncat=length(d), Theta=Theta)
        Num <- P.nominal(c(a, ak, d), ncat=length(d), Theta=Theta, returnNum = TRUE)
        Den <- rowSums(Num)
        grad <- hess <- vector('list', x@ncat)
        for(i in seq_len(x@ncat))
            grad[[i]] <- hess[[i]] <- matrix(0, nrow(Theta), x@nfact)
        for(j in seq_len(x@nfact)){
            for(i in seq_len(x@ncat)){
                grad[[i]][ ,j] <- ak[i] * a[j] * P[ ,i] - P[ ,i] * (Num %*% (ak * a[j])) / Den
                hess[[i]][ ,j] <- ak[i]^2 * a[j]^2 * P[ ,i] -
                    2 * ak[i] * a[j] * P[,i] * (Num %*% (ak * a[j])) / Den +
                    2 * P[,i] * ((Num %*% (ak * a[j])) / Den)^2 -
                    P[,i] * ((Num %*% (ak^2 * a[j]^2)) / Den)
            }
        }
        return(list(grad=grad, hess=hess))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'gpcm', Theta = 'matrix'),
    definition = function(x, Theta){
        nfact <- ncol(Theta)
        ncat <- x@ncat
        num <- P.gpcm(x@par, Theta=Theta, returnNum = TRUE, mat = x@mat)
        den <- rowSums(num)
        P <- num/den
        a <- x@par[seq_len(ncol(Theta))]
        if(!x@mat){
            ak <- matrix(x@par[(ncol(Theta)+1L):(ncol(Theta)+x@ncat)], nfact, ncat, byrow=TRUE)
        } else {
            ak <- matrix(x@par[(nfact+1L):(nfact+ncat*nfact)], nfact, ncat, byrow=TRUE)
        }
        dp <- matrix(0, nrow(Theta), length(x@par))
        aknum <- eak <- vector('list', nfact)
        e <- 0:(x@ncat-1)
        for(i in seq_len(nfact)){
            aknum[[i]] <- t(ak[i,] * t(num))
            eak[[i]] <- e*ak[i,]
        }
        for(i in seq_len(nfact)){
            for(j in 2L:ncat)
                dp[,i] <- dp[,i] + eak[[i]][j]*Theta[,i]*P[,j] -
                    e[j]*P[,j]*rowSums(Theta[,i] * aknum[[i]]) / den
        }
        for(j in seq_len(x@ncat)){
            dp[,nfact + ncat + j] <- e[j] * P[,j] - e[j] * P[,j]^2 -
                as.numeric(e[-j] %*% t(P[,-j]*P[,j]))
        }
        return(dp)

    }
)

# ----------------------------------------------------------------

setClass("rsm", contains = 'AllItemsClass',
         representation = representation(mat='logical'))

setMethod(
    f = "print",
    signature = signature(x = 'rsm'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'rsm'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'rsm'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'rsm'),
    definition = function(x){
        par <- x@par
        d <- par[(length(par) - x@ncat):length(par)]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'rsm'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5), 0:(x@ncat-1), 0,
                 sort(rnorm(x@ncat-1L, sd = 2), decreasing=TRUE),
                 rnorm(1L))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'rsm'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.rsm <- function(par, Theta, ot = 0, mat = FALSE, returnNum = FALSE)
{
    return(.Call("gpcmTraceLinePts", par, Theta, ot, TRUE, mat, returnNum))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'rsm', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        return(P.rsm(x@par, Theta=Theta, ot=ot))
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'rsm', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        dat <- x@dat
        # nfact <- x@nfact
        # nzetas <- ncol(dat)
        a <- ExtractLambdas(x)
        d <- ExtractZetas(x)
        shift <- d[length(d)]
        dshift <- d <- d[-length(d)]
        dshift[-1L] <- d[-1L] + shift
        ak <- 0:(length(d)-1L)
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        # P <- ProbTrace(x=x, Theta=Theta, useDesign = FALSE, ot=offterm)
        tmp <- .Call("dparsNominal", x, Theta, offterm, TRUE, estHess)
        # num <- P.nominal(c(a, ak, dshift), ncat=length(ak),
        #   Theta=Theta, returnNum=TRUE, ot=offterm)
        grad <- tmp$grad
        hess <- tmp$hess

        #quick calcs for derivs
        # nfact <- length(a)
        # ncat <- length(d)
        # akind <- nfact
        # dind <- nfact + ncat*2 + 1L #go backwards
        # ak2 <- ak^2
        # P2 <- P^2
        # P3 <- P^3
        # aTheta <- as.vector(Theta %*% a)
        # aTheta2 <- aTheta^2
        # dat_num <- dat/num
        # numsum <- rowSums(num)
        # numD <- num %*% c(0, rep(1, ncol(num)-1L))
        # numak <- matrix(num %*% ak, nrow(Theta), ncol(Theta))
        # numakThetaD <- numak * Theta
        # numD2 <- num %*% c(0, rep(1, ncol(num)-1L))
        # numakThetaD2 <- numak * Theta
        # ak0 <- ak
        # ak0[1L] <- 0
        # cind <- length(grad)
        # if(estHess){
        #     tmp <- 0
        #     for(i in 1L:nzetas)
        #         tmp <- tmp + dat[,i]*numD^2 / numsum^2 - dat[,i]*numD2/numsum
        #     hess[cind, cind] <- sum(tmp)
        #     for(j in 1L:nzetas){
        #         tmp <- 0
        #         for(i in 1L:nzetas)
        #             tmp <- tmp + dat[,i]*P[,j]*numD/numsum - dat[,i]*P[,j]
        #         hess[cind, nfact+j] <- hess[nfact+j, cind] <- sum(tmp)
        #     }
        #     for(j in 1L:nfact){
        #         tmp <- 0
        #         for(i in 1L:nzetas)
        #             tmp <- tmp + dat[,i]*numD*numakThetaD[,j]/numsum^2 -
        #                 dat[,i]* (num %*% ak0*Theta[,j])/numsum
        #         hess[cind, j] <- hess[j, cind] <- sum(tmp)
        #     }
        # }
        ####
        #TODO - can't seem to get the last value of the gradient quite right for some reason....
        x2 <- x
        x2@est <- c(rep(FALSE, length(x2@est)-1L), TRUE)
        grad[x2@est] <- numerical_deriv(x@par[x2@est], EML, obj=x2, Theta=Theta)
        if(estHess && any(x@est)){
            hess[x@est, x@est] <- numerical_deriv(x@par[x@est], EML, obj=x,
                                                    Theta=Theta, gradient=FALSE)
        }
        ####
        ret <- list(grad=grad, hess=hess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'rsm', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        d <- ExtractZetas(x)
        t <- d[length(d)]
        d <- d[-length(d)]
        d[-1L] <- d[-1L] + t
        ak <- 0:(x@ncat - 1L)
        P <- P.nominal(c(a, ak, d), ncat=length(d), Theta=Theta)
        Num <- P.nominal(c(a, ak, d), ncat=length(d), Theta=Theta, returnNum = TRUE)
        Den <- rowSums(Num)
        grad <- hess <- vector('list', x@ncat)
        for(i in seq_len(x@ncat))
            grad[[i]] <- hess[[i]] <- matrix(0, nrow(Theta), x@nfact)
        for(j in seq_len(x@nfact)){
            for(i in seq_len(x@ncat)){
                grad[[i]][ ,j] <- ak[i] * a[j] * P[ ,i] - P[ ,i] *
                    (Num %*% (ak * a[j])) / Den
                hess[[i]][ ,j] <- ak[i]^2 * a[j]^2 * P[ ,i] -
                    2 * ak[i] * a[j] * P[,i] * (Num %*% (ak * a[j])) / Den +
                    2 * P[,i] * ((Num %*% (ak * a[j])) / Den)^2 -
                    P[,i] * ((Num %*% (ak^2 * a[j]^2)) / Den)
            }
        }
        return(list(grad=grad, hess=hess))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'rsm', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_dP(x, Theta)
    }
)

# ----------------------------------------------------------------

setClass("nominal", contains = 'AllItemsClass',
         representation = representation(mat='logical'))

setMethod(
    f = "print",
    signature = signature(x = 'nominal'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'nominal'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'nominal'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'nominal'),
    definition = function(x){
        d <- x@par[(length(x@par) - x@ncat + 1L):length(x@par)]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'nominal'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=-.2, sdlog=.5), 0,
                 abs(rnorm(x@ncat-1L, (x@ncat-1L) / 2, sd = 1)), 0,
                 rnorm(x@ncat-1L))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'nominal'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x@est[(x@nfact+1L):(x@nfact + x@ncat)] <- FALSE
        x
    }
)

P.nominal <- function(par, ncat, Theta, returnNum = FALSE, ot = 0){
    return(.Call("nominalTraceLinePts", par, ncat, Theta, returnNum, ot))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'nominal', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        return(P.nominal(par=x@par, ncat=x@ncat, Theta=Theta, ot=ot))
    }
)

nominalParDeriv <- function(a, ak, d, Theta, P, num, dat, estHess, gpcm = FALSE){
    nfact <- length(a)
    ncat <- length(d)
    akind <- nfact
    dind <- nfact + ncat
    ak2 <- ak^2
    P2 <- P^2
    P3 <- P^3
    aTheta <- as.vector(Theta %*% a)
    aTheta2 <- aTheta^2
    dat_num <- dat/num
    numsum <- rowSums(num)
    numakD <- num %*% ak
    numak2D2 <- num %*% ak2
    numakDTheta_numsum <- matrix(0, nrow(num), nfact)
    for(i in seq_len(nfact))
        numakDTheta_numsum[,i] <- (num %*% ak * Theta[, i])/ numsum
    ret <- .Call('dparsNominal', a, ak, d, Theta, P, num, dat, nfact, ncat,
                 akind, dind, ak2, P2, P3, aTheta, aTheta2, dat_num, numsum, numakD,
                 numak2D2, numakDTheta_numsum, estHess)
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'nominal', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- .Call("dparsNominal", x, Theta, offterm, FALSE, estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'nominal', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        d <- ExtractZetas(x)
        ak <- x@par[(x@nfact+1):(x@nfact+x@ncat)]
        P <- P.nominal(c(a, ak, d), ncat=length(d), Theta=Theta)
        Num <- P.nominal(c(a, ak, d), ncat=length(d), Theta=Theta, returnNum = TRUE)
        Den <- rowSums(Num)
        grad <- hess <- vector('list', x@ncat)
        for(i in seq_len(x@ncat))
            grad[[i]] <- hess[[i]] <- matrix(0, nrow(Theta), x@nfact)
        for(j in seq_len(x@nfact)){
            for(i in seq_len(x@ncat)){
                grad[[i]][ ,j] <- ak[i] * a[j] * P[ ,i] - P[ ,i] *
                    (Num %*% (ak * a[j])) / Den
                hess[[i]][ ,j] <- ak[i]^2 * a[j]^2 * P[ ,i] -
                    2 * ak[i] * a[j] * P[,i] * (Num %*% (ak * a[j])) / Den +
                    2 * P[,i] * ((Num %*% (ak * a[j])) / Den)^2 -
                    P[,i] * ((Num %*% (ak^2 * a[j]^2)) / Den)
            }
        }
        return(list(grad=grad, hess=hess))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'nominal', Theta = 'matrix'),
    definition = function(x, Theta){
        num <- P.nominal(x@par, ncat=x@ncat, Theta=Theta, returnNum=TRUE)
        den <- rowSums(num)
        P <- num/den
        a <- x@par[seq_len(ncol(Theta))]
        ak <- x@par[(ncol(Theta)+1L):(ncol(Theta)+x@ncat)]
        dp <- matrix(0, nrow(Theta), length(x@par))
        aknum <- t(ak * t(num))
        aTheta <- as.numeric(a %*% t(Theta))
        nfact <- ncol(Theta)
        ncat <- x@ncat
        e <- 0:(x@ncat-1)
        eak <- e*ak
        for(i in seq_len(nfact)){
            for(j in 2L:ncat)
                dp[,i] <- dp[,i] + eak[j]*Theta[,i]*P[,j] -
                    e[j]*P[,j]*rowSums(Theta[,i] * aknum)
        }
        for(j in seq_len(x@ncat)){
            dp[,nfact + ncat + j] <- e[j] * P[,j] - e[j] * P[,j]^2 -
                as.numeric(e[-j] %*% t(P[,-j]*P[,j]))
            dp[,nfact + j] <- dp[,nfact + ncat + j] * aTheta
        }
        return(dp)
    }
)

# ----------------------------------------------------------------
# Thissen and Steinberg (1984) multiple-choice model. Observed options 1, ..., K are
# augmented with a latent "don't know" (DK) category, h = 0, whose respondents guess
# option k with probability pi_k. Using the nominal model's parameterization,
#   z_h = ak_h * (a' theta) + d_h,  h = 0, ..., K
#   P(x = k | theta) = [exp(z_k) + pi_k * exp(z_0)] / sum_{h=0}^{K} exp(z_h)
#   pi_k = exp(t_k) / sum_j exp(t_j)
# Parameter vector: a1-a<nfact>, ak0-ak<K>, d0-d<K>, t1-t<K>

setClass("mcm", contains = 'AllItemsClass',
         representation = representation())

setMethod(
    f = "print",
    signature = signature(x = 'mcm'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'mcm'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'mcm'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'mcm'),
    definition = function(x){
        x@par[x@nfact + x@ncat + 1L + 1L:(x@ncat + 1L)]
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'mcm'),
    definition = function(x){
        K <- x@ncat
        par <- c(rlnorm(x@nfact, meanlog=-.2, sdlog=.5),
                 0, abs(rnorm(K, K/2, sd = 1)), 0, rnorm(K), 0, rnorm(K-1L, sd=.5))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'mcm'),
    definition = function(x){
        # with a = 0 the DK mixture is not identified; remove the DK class and
        # keep d1-dK (one fixed) for the K - 1 independent proportions
        nfact <- x@nfact
        K <- x@ncat
        x@par[seq_len(nfact)] <- 0
        x@est[seq_len(nfact + K + 1L)] <- FALSE
        x@par[nfact + K + 2L] <- -30
        x@est[nfact + K + 2L] <- FALSE
        x@est[nfact + K + 3L] <- FALSE
        x@par[nfact + 2L*K + 2L + 1L:K] <- 0
        x@est[nfact + 2L*K + 2L + 1L:K] <- FALSE
        x
    }
)

# split parameter vector into its components
mcm_split <- function(par, nfact, K){
    list(a=par[seq_len(nfact)],
         ak=par[nfact + 1L:(K+1L)],
         d=par[nfact + K + 1L + 1L:(K+1L)],
         t=par[nfact + 2L*K + 2L + 1L:K])
}

# latent (K+1 category) probabilities Q, DK guessing probabilities pi, and observed P
mcm_core <- function(par, nfact, K, Theta){
    p <- mcm_split(par, nfact, K)
    u <- as.vector(Theta %*% p$a)
    z <- outer(u, p$ak) + matrix(p$d, length(u), K + 1L, byrow=TRUE)
    z <- z - apply(z, 1L, max)
    E <- exp(z)
    Q <- E / rowSums(E)
    et <- exp(p$t - max(p$t))
    pi <- et / sum(et)
    P <- Q[, -1L, drop=FALSE] + outer(Q[,1L], pi)
    list(u=u, Q=Q, pi=pi, P=P, ak=p$ak)
}

P.mcm <- function(par, ncat, Theta){
    P <- mcm_core(par, nfact=ncol(Theta), K=ncat, Theta=Theta)$P
    P <- ifelse(P < 1e-20, 1e-20, P)
    P
}

# derivatives of P_k (N x K each) with respect to the 'linear' predictors
# eta = (z_0, ..., z_K, t_1, ..., t_K); returned as a list over eta elements
mcm_dPdeta <- function(core){
    Q <- core$Q; P <- core$P; pi <- core$pi
    K <- ncol(P)
    D <- vector('list', 2L*K + 1L)
    for(j in 0L:K){
        tmp <- -Q[, j+1L] * P
        if(j == 0L) tmp <- tmp + outer(Q[,1L], pi)
        else tmp[,j] <- tmp[,j] + Q[,j+1L]
        D[[j+1L]] <- tmp
    }
    for(m in 1L:K){
        dpi <- -pi[m] * pi
        dpi[m] <- dpi[m] + pi[m]
        D[[K + 1L + m]] <- outer(Q[,1L], dpi)
    }
    D
}

# Jacobian of eta wrt the item parameters: list over parameters of N x (2K+1) matrices
mcm_Jeta <- function(core, Theta, nfact, K){
    N <- nrow(Theta)
    E <- 2L*K + 1L
    J <- vector('list', nfact + 3L*K + 2L)
    for(f in seq_len(nfact)){
        tmp <- matrix(0, N, E)
        tmp[,1L:(K+1L)] <- outer(Theta[,f], core$ak)
        J[[f]] <- tmp
    }
    for(j in 0L:K){
        tmp <- matrix(0, N, E)
        tmp[,j+1L] <- core$u
        J[[nfact + j + 1L]] <- tmp
        tmp <- matrix(0, N, E)
        tmp[,j+1L] <- 1
        J[[nfact + K + j + 2L]] <- tmp
    }
    for(m in 1L:K){
        tmp <- matrix(0, N, E)
        tmp[,K + 1L + m] <- 1
        J[[nfact + 2L*K + 2L + m]] <- tmp
    }
    J
}

mcm_Deriv <- function(par, Theta, dat, nfact, K, est, estHess = FALSE){
    core <- mcm_core(par, nfact=nfact, K=K, Theta=Theta)
    Q <- core$Q; P <- core$P; pi <- core$pi
    N <- nrow(Theta)
    E <- 2L*K + 1L
    W <- dat / P
    W[!is.finite(W)] <- 0
    n <- rowSums(dat)
    s <- as.vector(W %*% pi)
    # gradient of the complete-data log-likelihood wrt eta, per quadrature node
    g <- matrix(0, N, E)
    g[,1L] <- Q[,1L] * s - Q[,1L] * n
    g[,2L:(K+1L)] <- W * Q[,-1L, drop=FALSE] - Q[,-1L, drop=FALSE] * n
    g[,K + 1L + 1L:K] <- Q[,1L] * (t(pi * t(W)) - outer(s, pi))
    J <- mcm_Jeta(core, Theta, nfact=nfact, K=K)
    npar <- length(J)
    grad <- numeric(npar)
    for(p in which(est))
        grad[p] <- sum(g * J[[p]])
    hess <- matrix(0, npar, npar)
    if(estHess && any(est)){
        h <- g[,1L:(K+1L), drop=FALSE]
        tau <- g[,K + 1L + 1L:K, drop=FALSE]
        # sum_k W_k d^2 P_k / (deta deta')
        H <- array(0, c(N, E, E))
        for(i in 1L:(K+1L)){
            for(j in i:(K+1L)){
                tmp <- -Q[,i] * h[,j] - Q[,j] * h[,i]
                if(i == j) tmp <- tmp + h[,j]
                H[,i,j] <- H[,j,i] <- tmp
            }
            for(m in 1L:K){
                tmp <- ((i == 1L) - Q[,i]) * tau[,m]
                H[,i,K+1L+m] <- H[,K+1L+m,i] <- tmp
            }
        }
        for(l in 1L:K){
            for(m in l:K){
                tmp <- -pi[l] * pi[m] * (W[,l] + W[,m] - 2*s)
                if(l == m) tmp <- tmp + pi[l] * (W[,l] - s)
                H[,K+1L+l,K+1L+m] <- H[,K+1L+m,K+1L+l] <- Q[,1L] * tmp
            }
        }
        # minus sum_k (r_k / P_k^2) dP_k dP_k'
        V <- dat / P^2
        V[!is.finite(V)] <- 0
        D <- mcm_dPdeta(core)
        for(i in 1L:E){
            for(j in i:E){
                tmp <- rowSums(V * D[[i]] * D[[j]])
                H[,i,j] <- H[,i,j] - tmp
                if(i != j) H[,j,i] <- H[,j,i] - tmp
            }
        }
        HJ <- vector('list', npar)
        for(p in which(est)){
            tmp <- matrix(0, N, E)
            for(j in 1L:E)
                tmp <- tmp + H[,,j] * J[[p]][,j]
            HJ[[p]] <- tmp
        }
        for(p in which(est))
            for(q in which(est))
                if(q >= p) hess[p,q] <- hess[q,p] <- sum(HJ[[p]] * J[[q]])
        # second-order term from z_j = ak_j * (a' theta) + d_j
        for(f in seq_len(nfact)){
            for(j in 0L:K){
                q <- nfact + j + 1L
                tmp <- sum(Theta[,f] * h[,j+1L])
                hess[f,q] <- hess[f,q] + tmp
                hess[q,f] <- hess[q,f] + tmp
            }
        }
        hess[!est, ] <- hess[, !est] <- 0
    }
    list(grad=grad, hess=hess)
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'mcm', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        P.mcm(x@par, ncat=x@ncat, Theta=Theta)
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'mcm', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- mcm_Deriv(x@par, Theta=Theta, dat=x@dat, nfact=x@nfact, K=x@ncat,
                         est=x@est, estHess=estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'mcm', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        core <- mcm_core(x@par, nfact=length(a), K=x@ncat, Theta=Theta)
        Q <- core$Q; P <- core$P; pi <- core$pi; ak <- core$ak
        m1 <- as.vector(Q %*% ak)
        v <- as.vector(Q %*% ak^2) - m1^2
        # dP_k/du and d^2P_k/du^2, where u = a' theta
        A <- t(ak[-1L] * t(Q[,-1L, drop=FALSE])) + ak[1L] * outer(Q[,1L], pi) - P * m1
        dev <- matrix(ak[-1L], nrow(Q), x@ncat, byrow=TRUE) - m1
        dA <- t(ak[-1L] * t(Q[,-1L, drop=FALSE] * dev)) +
            ak[1L] * outer(Q[,1L] * (ak[1L] - m1), pi) - A * m1 - P * v
        grad <- hess <- vector('list', x@ncat)
        for(k in seq_len(x@ncat)){
            grad[[k]] <- outer(A[,k], a)
            hess[[k]] <- outer(dA[,k], a^2)
        }
        list(grad=grad, hess=hess)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'mcm', Theta = 'matrix'),
    definition = function(x, Theta){
        nfact <- ncol(Theta)
        K <- x@ncat
        core <- mcm_core(x@par, nfact=nfact, K=K, Theta=Theta)
        D <- mcm_dPdeta(core)
        J <- mcm_Jeta(core, Theta, nfact=nfact, K=K)
        # derivative of the expected score sum_k (k-1) P_k
        dE <- sapply(D, \(d) as.vector(d %*% (0L:(K-1L))))
        ret <- matrix(0, nrow(Theta), length(x@par))
        for(p in seq_along(J))
            ret[,p] <- rowSums(dE * J[[p]])
        ret
    }
)

# ----------------------------------------------------------------

setClass("partcomp", contains = 'AllItemsClass',
         representation = representation(cpow='integer',
                                         fixed.ind='integer',
                                         factor.ind='integer'))

setMethod(
    f = "print",
    signature = signature(x = 'partcomp'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'partcomp'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'partcomp'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'partcomp'),
    definition = function(x){
        d <- x@par[(x@nfact+1L):(length(x@par)-2L)]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'partcomp'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 rlnorm(x@nfact, meanlog=.2, sdlog=.5),
                 rnorm(1L, -2, .5),
                 rnorm(1L, 2, .5))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'partcomp'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x@cpow[seq_len(x@nfact)] <- c(1, numeric(x@nfact - 1))
        x
    }
)

P.comp <- function(par, Theta, cpow, factor.ind, fixed.ind, ot = 0)
{
    return(.Call('partcompTraceLinePts', par, Theta,
                 cpow, factor.ind, fixed.ind))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'partcomp', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        return(P.comp(x@par, Theta=Theta, cpow=x@cpow,
                      factor.ind=x@factor.ind, fixed.ind=x@fixed.ind))
    }
)

# analytic derivatives of the partially compensatory item, mirroring P_comp():
# P1 = g + (u - g) * prod_j L_j^cpow_j, with L_j = plogis(eta_j) and eta_j linear
# in the parameters (slope, intercept and any fixed-effect terms of component j)
derivs.partcomp <- function(x, Theta, hess = FALSE, theta = TRUE){
    par <- x@par
    npar <- length(par)
    N <- nrow(Theta)
    cpow <- x@cpow
    J <- length(cpow)
    fi <- x@factor.ind
    fixed <- x@fixed.ind
    usefixed <- ncol(Theta) != J
    g <- plogis(par[npar - 1L])
    u <- plogis(par[npar])
    del <- u - g
    gg <- g * (1 - g)
    uu <- u * (1 - u)
    logPS <- numeric(N)
    L1 <- matrix(0, N, npar)
    L2 <- if(hess) array(0, c(N, npar, npar)) else NULL
    T1 <- T2 <- matrix(0, N, ncol(Theta))
    for(j in seq_len(J)){
        # columns of par entering eta_j, and their multipliers
        idx <- c(fi[j], fi[j] + J)
        X <- cbind(Theta[,fi[j]], 1)
        if(usefixed && fixed[j] != 0){
            kk <- fixed[j]:(fixed[j+1L] - 1L)
            idx <- c(kk, idx)
            X <- cbind(Theta[,kk, drop=FALSE], X)
        }
        eta <- as.vector(X %*% par[idx])
        Lj <- plogis(eta)
        logPS <- logPS + cpow[j] * log(Lj)
        f1 <- cpow[j] * (1 - Lj)
        f2 <- -cpow[j] * Lj * (1 - Lj)
        for(p in seq_along(idx)){
            L1[,idx[p]] <- L1[,idx[p]] + f1 * X[,p]
            if(hess)
                for(q in seq_along(idx))
                    L2[,idx[p],idx[q]] <- L2[,idx[p],idx[q]] + f2 * X[,p] * X[,q]
        }
        T1[,fi[j]] <- T1[,fi[j]] + f1 * par[fi[j]]
        T2[,fi[j]] <- T2[,fi[j]] + f2 * par[fi[j]]^2
    }
    PS <- exp(logPS)
    d1 <- del * PS * L1
    d1[,npar - 1L] <- gg * (1 - PS)
    d1[,npar] <- uu * PS
    dp1 <- array(0, c(N, 2L, npar))
    dp1[,2L,] <- d1
    dp1[,1L,] <- -d1
    ret <- list(dp1=dp1)
    if(hess){
        H <- array(0, c(N, npar, npar))
        ab <- seq_len(npar - 2L)
        for(p in ab){
            for(q in ab)
                H[,p,q] <- del * PS * (L1[,p] * L1[,q] + L2[,p,q])
            H[,p,npar - 1L] <- H[,npar - 1L,p] <- -gg * PS * L1[,p]
            H[,p,npar] <- H[,npar,p] <- uu * PS * L1[,p]
        }
        H[,npar - 1L,npar - 1L] <- gg * (1 - 2*g) * (1 - PS)
        H[,npar,npar] <- uu * (1 - 2*u) * PS
        dp2 <- array(0, c(N, 2L, npar, npar))
        dp2[,2L,,] <- H
        dp2[,1L,,] <- -H
        ret$dp2 <- dp2
    }
    if(theta){
        g1 <- del * PS * T1
        g2 <- del * PS * (T1^2 + T2)
        ret$dTheta <- array(c(-g1, g1), c(N, ncol(Theta), 2L))
        ret$dTheta <- aperm(ret$dTheta, c(1L, 3L, 2L))
        ret$d2Theta <- aperm(array(c(-g2, g2), c(N, ncol(Theta), 2L)), c(1L, 3L, 2L))
    }
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'partcomp', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        dd <- derivs.partcomp(x, Theta, hess=estHess, theta=FALSE)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'partcomp', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.partcomp(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'partcomp', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.partcomp(x, Theta, theta=FALSE)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("PCgraded", contains = 'AllItemsClass',
         representation = representation(cpow='integer',
                                         fixed.ind='integer',
                                         factor.ind='integer'))

setMethod(
    f = "print",
    signature = signature(x = 'PCgraded'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'PCgraded'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'PCgraded'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'PCgraded'),
    definition = function(x){
        d <- x@par[(x@nfact+1L):length(x@par)]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'PCgraded'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 rnorm(length(x@par) - x@nfact))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'PCgraded'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x@cpow[seq_len(x@nfact)] <- c(1, numeric(x@nfact - 1))
        x
    }
)

phi2d_gen <- function(phi_mat) {
    # phi_mat is (K-1) x D
    ncat1 <- nrow(phi_mat)
    d_mat <- phi_mat
    if (ncat1 > 1) {
        exp_phi <- exp(phi_mat[-1, , drop = FALSE])
        for (d in 1:ncol(phi_mat))
            d_mat[, d] <- phi_mat[1, d] - c(0, cumsum(exp_phi[, d]))
    }
    d_mat
}

P.PNCGRM <- function(par, Theta, ncat,
                     cpow, factor.ind, fixed.ind, ot = 0) {
    nfact <- ncol(Theta)
    N <- nrow(Theta)

    a <- par[1:nfact]
    phi_vec <- par[(nfact + 1):length(par)]

    # Restructure phi into matrix of dimension (ncat-1) x nfact
    phi_mat <- matrix(phi_vec, nrow = ncat - 1, ncol = nfact)
    d_mat <- phi2d_gen(phi_mat)

    # Calculate boundary probabilities P_star (N x ncat+1)
    P_star <- matrix(0, nrow = N, ncol = ncat + 1)
    P_star[, 1] <- 1.0

    for (k in 1:(ncat - 1)) {
        prod_k <- rep(1.0, N)
        for (d in 1:nfact)
            prod_k <- prod_k * (1/(1 + exp(-(a[d] * Theta[, d] + d_mat[k, d]))))^cpow[d]
        P_star[, k + 1] <- prod_k
    }

    P <- matrix(0, nrow = N, ncol = ncat)
    for (k in 1:ncat)
        P[, k] <- P_star[, k] - P_star[, k + 1]
    P[P < 1e-20] <- 1e-20
    P[1 - P < 1e-20] <- 1 - 1e-20
    P
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'PCgraded', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        return(P.PNCGRM(x@par, Theta=Theta, ncat=x@ncat, cpow=x@cpow,
                      factor.ind=x@factor.ind, fixed.ind=x@fixed.ind))
    }
)

# analytic derivatives of the PCgraded item. The boundaries are
# Pstar_k = prod_t pi_kt^cpow_t, pi_kt = plogis(a_t theta_t + d_kt), with
# d_kt = phi_1t - sum_{m=2}^k exp(phi_mt), so log(Pstar_k) is a sum over factors
derivs.PCgraded <- function(x, Theta, hess = FALSE, theta = TRUE){
    nfact <- x@nfact
    ncat <- x@ncat
    nb <- ncat - 1L
    npar <- length(x@par)
    N <- nrow(Theta)
    cpow <- x@cpow
    a <- x@par[seq_len(nfact)]
    phi <- matrix(x@par[(nfact + 1L):npar], nb, nfact)
    dmat <- phi2d_gen(phi)
    ephi <- exp(phi)
    pidx <- function(m, tt) nfact + (tt - 1L) * nb + m
    logPS <- matrix(0, N, nb)
    L1 <- array(0, c(N, nb, npar))
    L2 <- if(hess) array(0, c(N, nb, npar, npar)) else NULL
    T1 <- T2 <- array(0, c(N, nb, nfact))
    for(tt in seq_len(nfact)){
        if(cpow[tt] == 0) next
        PI <- plogis(outer(a[tt] * Theta[,tt], dmat[,tt], '+'))
        logPS <- logPS + cpow[tt] * log(PI)
        f1 <- cpow[tt] * (1 - PI)
        f2 <- -cpow[tt] * PI * (1 - PI)
        T1[,,tt] <- f1 * a[tt]
        T2[,,tt] <- f2 * a[tt]^2
        # du_kt/dpar for this factor's parameters (columns: a_t, phi_1t, ..., phi_nb,t)
        idx <- c(tt, pidx(seq_len(nb), tt))
        U1 <- array(0, c(N, nb, nb + 1L))
        U1[,,1L] <- Theta[,tt]
        U1[,,2L] <- 1
        for(m in seq_len(nb)[-1L])
            for(k in m:nb) U1[,k,m+1L] <- -ephi[m,tt]
        for(p in seq_len(nb + 1L))
            L1[,,idx[p]] <- f1 * U1[,,p]
        if(hess){
            for(p in seq_len(nb + 1L)){
                for(q in p:(nb + 1L)){
                    tmp <- f2 * U1[,,p] * U1[,,q]
                    if(p == q && p > 2L){
                        m <- p - 1L
                        u2 <- matrix(0, N, nb)
                        u2[,m:nb] <- -ephi[m,tt]
                        tmp <- tmp + f1 * u2
                    }
                    L2[,,idx[p],idx[q]] <- L2[,,idx[q],idx[p]] <- tmp
                }
            }
        }
    }
    PS <- exp(logPS)
    B <- logP2P(PS, L1, L2)
    ret <- list(dp1=boundary2cat(B$dp1), P=ProbTrace(x, Theta))
    if(hess) ret$dp2 <- boundary2cat(B$dp2)
    if(!theta) return(ret)
    ret$dTheta <- boundary2cat(array(as.vector(PS) * T1, dim(T1)))
    ret$d2Theta <- boundary2cat(array(as.vector(PS) * (T1^2 + T2), dim(T1)))
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'PCgraded', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(!any(x@est))
            return(list(grad=numeric(length(x@par)),
                        hess=matrix(0, length(x@par), length(x@par))))
        dd <- derivs.PCgraded(x, Theta, hess=estHess, theta=FALSE)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess, P=dd$P)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'PCgraded', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.PCgraded(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'PCgraded', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.PCgraded(x, Theta, theta=FALSE)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("nestlogit", contains = 'AllItemsClass',
         representation = representation(correctcat='integer'))

setMethod(
    f = "print",
    signature = signature(x = 'nestlogit'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'nestlogit'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'nestlogit'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'nestlogit'),
    definition = function(x){
    	stop('not written')
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'nestlogit'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 rnorm(1L),
                 rnorm(1L, -2, .5),
                 rnorm(1L, 2, .5), 0,
                 abs(rnorm(x@ncat-2L, (x@ncat-2L) / 2, sd = 1)), x@ncat,
                 rnorm(x@ncat-2L))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'nestlogit'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x@est[(x@nfact+5L):(x@nfact + x@ncat + 1L)] <- FALSE
        x
    }
)

P.nestlogit <- function(par, Theta, correct, ncat)
{
    return(.Call("nestlogitTraceLinePts", par, Theta, correct, ncat))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'nestlogit', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        return(P.nestlogit(x@par, Theta=Theta, correct=x@correctcat, ncat=x@ncat))
    }
)

# analytic derivatives of the nested logit item. Correct category:
# Pd = g + (u - g) L, L = plogis(a'theta + d); distractors: (1 - Pd) * Pn_k, with
# Pn the nominal model z_k = ak_k * sum(theta) + dk_k.
# par = c(a, d, logit g, logit u, ak, dk)
derivs.nestlogit <- function(x, Theta, hess = FALSE, theta = TRUE){
    nfact <- x@nfact
    ncat <- x@ncat
    nd <- ncat - 1L
    npar <- length(x@par)
    N <- nrow(Theta)
    correct <- x@correctcat
    a <- x@par[seq_len(nfact)]
    d <- x@par[nfact + 1L]
    g <- plogis(x@par[nfact + 2L])
    u <- plogis(x@par[nfact + 3L])
    ak <- x@par[nfact + 3L + seq_len(nd)]
    dk <- x@par[nfact + 3L + nd + seq_len(nd)]
    del <- u - g
    gg <- g * (1 - g)
    uu <- u * (1 - u)
    L <- plogis(as.vector(Theta %*% a) + d)
    LL <- L * (1 - L)
    LLL <- LL * (1 - 2 * L)
    Pd <- g + del * L
    s <- rowSums(Theta)
    zn <- outer(s, ak) + matrix(dk, N, nd, byrow=TRUE)
    zn <- zn - zn[cbind(seq_len(N), max.col(zn, ties.method='first'))]
    Pn <- exp(zn) / rowSums(exp(zn))
    # dichotomous part: derivatives of Pd for c(a, d, g, u)
    ndich <- nfact + 3L
    X <- cbind(Theta, 1)
    D1 <- cbind(del * LL * X, gg * (1 - L), uu * L)
    # nominal part: derivatives of Pn for c(ak, dk)
    Z1 <- array(0, c(N, nd, 2L*nd))
    for(k in seq_len(nd)){
        Z1[,k,k] <- s
        Z1[,k,nd + k] <- 1
    }
    nom <- dbt_derivs(Pn, Z1, hess=hess)
    dist <- seq_len(ncat)[-correct]
    dp1 <- array(0, c(N, ncat, npar))
    dp1[,correct,seq_len(ndich)] <- D1
    for(p in seq_len(ndich))
        dp1[,dist,p] <- -D1[,p] * Pn
    nidx <- ndich + seq_len(2L*nd)
    dp1[,dist,nidx] <- (1 - Pd) * nom$dp1
    ret <- list(dp1=dp1)
    if(hess){
        D2 <- array(0, c(N, ndich, ndich))
        for(p in seq_len(nfact + 1L)){
            for(q in p:(nfact + 1L))
                D2[,p,q] <- D2[,q,p] <- del * LLL * X[,p] * X[,q]
            D2[,p,nfact + 2L] <- D2[,nfact + 2L,p] <- -gg * LL * X[,p]
            D2[,p,nfact + 3L] <- D2[,nfact + 3L,p] <- uu * LL * X[,p]
        }
        D2[,nfact + 2L,nfact + 2L] <- gg * (1 - 2*g) * (1 - L)
        D2[,nfact + 3L,nfact + 3L] <- uu * (1 - 2*u) * L
        dp2 <- array(0, c(N, ncat, npar, npar))
        for(p in seq_len(ndich)){
            for(q in p:ndich){
                dp2[,correct,p,q] <- dp2[,correct,q,p] <- D2[,p,q]
                dp2[,dist,p,q] <- dp2[,dist,q,p] <- -D2[,p,q] * Pn
            }
            for(q in seq_len(2L*nd))
                dp2[,dist,p,nidx[q]] <- dp2[,dist,nidx[q],p] <- -D1[,p] * nom$dp1[,,q]
        }
        dp2[,dist,nidx,nidx] <- (1 - Pd) * nom$dp2
        ret$dp2 <- dp2
    }
    if(theta){
        tt <- dbt_derivs(Pn, array(matrix(ak, N, nd, byrow=TRUE), c(N, nd, 1L)), hess=TRUE)
        dPn <- matrix(tt$dp1, N, nd)
        d2Pn <- matrix(tt$dp2, N, nd)
        dT <- d2T <- array(0, c(N, ncat, nfact))
        for(m in seq_len(nfact)){
            dPd <- del * LL * a[m]
            d2Pd <- del * LLL * a[m]^2
            dT[,correct,m] <- dPd
            d2T[,correct,m] <- d2Pd
            dT[,dist,m] <- -dPd * Pn + (1 - Pd) * dPn
            d2T[,dist,m] <- -d2Pd * Pn - 2 * dPd * dPn + (1 - Pd) * d2Pn
        }
        ret$dTheta <- dT
        ret$d2Theta <- d2T
    }
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'nestlogit', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(estHess){
            dd <- derivs.nestlogit(x, Theta, hess=TRUE, theta=FALSE)
            return(Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=TRUE))
        }
        # gradient only: dlog(P_correct)/dp = Pd'/Pd and dlog(P_k)/dp = -Pd'/(1 - Pd)
        # for the dichotomous part; dlog(P_k)/dq = z'_k - zbar' for the nominal part
        nfact <- x@nfact
        nd <- x@ncat - 1L
        N <- nrow(Theta)
        a <- x@par[seq_len(nfact)]
        g <- plogis(x@par[nfact + 2L])
        u <- plogis(x@par[nfact + 3L])
        ak <- x@par[nfact + 3L + seq_len(nd)]
        dk <- x@par[nfact + 3L + nd + seq_len(nd)]
        L <- plogis(as.vector(Theta %*% a) + x@par[nfact + 1L])
        Pd <- g + (u - g) * L
        s <- rowSums(Theta)
        zn <- outer(s, ak) + matrix(dk, N, nd, byrow=TRUE)
        zn <- zn - zn[cbind(seq_len(N), max.col(zn, ties.method='first'))]
        Pn <- exp(zn) / rowSums(exp(zn))
        rc <- x@dat[ ,x@correctcat]
        rd <- x@dat[ ,-x@correctcat, drop=FALSE]
        nD <- rowSums(rd)
        w <- rc / Pd - nD / (1 - Pd)
        LL <- L * (1 - L)
        res <- rd - nD * Pn
        grad <- c(colSums(w * (u - g) * LL * cbind(Theta, 1)),
                  sum(w * g * (1 - g) * (1 - L)), sum(w * u * (1 - u) * L),
                  colSums(s * res), colSums(res))
        ret <- list(grad=grad, hess=matrix(0, length(x@par), length(x@par)))
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'nestlogit', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.nestlogit(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'nestlogit', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.nestlogit(x, Theta, theta=FALSE)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("ideal", contains = 'AllItemsClass')

setMethod(
    f = "print",
    signature = signature(x = 'ideal'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'ideal'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'ideal'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'ideal'),
    definition = function(x){
        d <- x@par[length(x@par)]
        d
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'ideal'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 -rlnorm(1, meanlog=0, sdlog=.5))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'ideal'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.ideal <- function(par, Theta, ot = 0)
{
    alpha <- par[length(par)]
    beta <- par[-length(par)]
    eta <- -0.5*(Theta %*% beta + alpha)^2
    eta <- ifelse(eta < -20, -20, eta)
    P <- exp(eta)
    P <- cbind((1-P), P)
    P <- ifelse(P < 1e-20, 1e-20, P)
    P <- ifelse(P > (1 - 1e-20), (1 - 1e-20), P)
    return(P)
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'ideal', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        return(P.ideal(x@par, Theta=Theta))
    }
)

# analytic derivatives of the ideal point model, P1 = exp(-w^2/2) with
# w = theta %*% beta + alpha and par = c(beta, alpha)
derivs.ideal <- function(x, Theta, hess = FALSE){
    N <- nrow(Theta)
    npar <- length(x@par)
    P1 <- ProbTrace(x, Theta)[,2L]
    w <- as.vector(Theta %*% x@par[-npar] + x@par[npar])
    X <- cbind(Theta, 1)
    d1 <- -w * P1 * X
    dp1 <- array(0, c(N, 2L, npar))
    dp1[,2L,] <- d1
    dp1[,1L,] <- -d1
    ret <- list(dp1=dp1)
    if(hess){
        h <- (w^2 - 1) * P1
        H <- array(0, c(N, npar, npar))
        for(i in seq_len(npar))
            for(j in i:npar)
                H[,i,j] <- H[,j,i] <- h * X[,i] * X[,j]
        dp2 <- array(0, c(N, 2L, npar, npar))
        dp2[,2L,,] <- H
        dp2[,1L,,] <- -H
        ret$dp2 <- dp2
    }
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'ideal', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        dd <- derivs.ideal(x, Theta, hess=estHess)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'ideal', Theta = 'matrix'),
    definition = function(x, Theta){
        npar <- length(x@par)
        beta <- x@par[-npar]
        P1 <- ProbTrace(x, Theta)[,2L]
        w <- as.vector(Theta %*% beta + x@par[npar])
        d1 <- outer(-w * P1, beta)
        d2 <- outer((w^2 - 1) * P1, beta^2)
        list(grad=list(-d1, d1), hess=list(-d2, d2))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'ideal', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.ideal(x, Theta)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("lca", contains = 'AllItemsClass',
         representation = representation(score='numeric',
                                         item.Q='matrix'))

setMethod(
    f = "print",
    signature = signature(x = 'lca'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'lca'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'lca'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'lca'),
    definition = function(x){
    	stop('not written')
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'lca'),
    definition = function(x){
        par <- rnorm(length(x@par))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'lca'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.lca <- function(par, Theta, ncat, item.Q, returnNum = FALSE){
    return(.Call('lcaTraceLinePts', par, Theta, item.Q, ncat, returnNum))
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'lca', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        P <- P.lca(x@par, Theta=Theta, ncat=x@ncat, item.Q=x@item.Q)
        return(P)
    }
)

# z-derivatives of the lca/spline nominal form, z_k = sum_j par_kj X_j Q_kj
# (X = Theta for lca, the spline basis for spline items); linear in par
lca_Z1 <- function(par, X, item.Q, ncat){
    N <- nrow(X)
    nX <- ncol(X)
    Z1 <- array(0, c(N, ncat, length(par)))
    ind <- 1L
    for(k in 2L:ncat){
        for(j in seq_len(nX)){
            Z1[,k,ind] <- X[,j] * item.Q[k,j]
            ind <- ind + 1L
        }
    }
    Z1
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'lca', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        ret <- .Call('dparslca', x@par, Theta, x@item.Q, estHess, x@dat, offterm)
        if(!estHess) ret$hess <- matrix(0, length(x@par), length(x@par))
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'lca', Theta = 'matrix'),
    definition = function(x, Theta){
        stop('not written')
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'lca', Theta = 'matrix'),
    definition = function(x, Theta){
        P <- ProbTrace(x, Theta)
        dP_from_dp1(dbt_derivs(P, lca_Z1(x@par, Theta, x@item.Q, x@ncat))$dp1)
    }
)

# ----------------------------------------------------------------

setClass("spline", contains = 'AllItemsClass',
         representation = representation(stype='character',
                                         Theta_prime='matrix',
                                         item.Q='matrix',
                                         sargs='list'))

setMethod(
    f = "print",
    signature = signature(x = 'spline'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'spline'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'spline'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        numeric(length(pick))
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'spline'),
    definition = function(x){
        stop('not written')
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'spline'),
    definition = function(x){
        par <- rnorm(length(x@par), sd = 20)
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'spline'),
    definition = function(x){
        stop('spline null should not be run', call.=FALSE)
    }
)

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'spline', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        P <- P.lca(x@par, item.Q=x@item.Q,
                   Theta=x@Theta_prime, ncat=x@ncat)
        return(P)
    }
)

# first and second theta-derivatives of the spline basis used by loadSplineParsItem()
spline_basis_derivs <- function(x, Theta){
    th <- as.vector(Theta[,1L])
    if(x@stype == 'iSpline')
        return(list(d1=cbind(0, unclass(spline_basis(x, Theta, derivs=1L))),
                    d2=cbind(0, unclass(spline_basis(x, Theta, derivs=2L)))))
    B <- spline_basis(x, Theta)
    ord <- if(x@stype == 'bs') attr(B, 'degree') + 1L else 4L
    bk <- attr(B, 'Boundary.knots')
    Aknots <- sort(c(rep(bk, ord), attr(B, 'knots')))
    design <- function(derivs){
        ret <- splines::splineDesign(Aknots, th, ord, derivs=rep(derivs, length(th)),
                                     outer.ok=TRUE)
        if(!attr(B, 'intercept')) ret <- ret[ , -1L, drop=FALSE]
        if(x@stype == 'ns'){
            const <- splines::splineDesign(Aknots, bk, ord, c(2L, 2L))
            if(!attr(B, 'intercept')) const <- const[ , -1L, drop=FALSE]
            qr.const <- qr(t(const))
            ret <- t(qr.qty(qr.const, t(ret)))[ , -(1L:2L), drop=FALSE]
        }
        ret
    }
    list(d1=design(1L), d2=design(2L))
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'spline', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        ret <- .Call('dparslca', x@par, x@Theta_prime, x@item.Q, estHess, x@dat, offterm)
        if(!estHess) ret$hess <- matrix(0, length(x@par), length(x@par))
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'spline', Theta = 'matrix'),
    definition = function(x, Theta){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        P <- ProbTrace(x, Theta)
        bd <- spline_basis_derivs(x, Theta)
        N <- nrow(Theta)
        # z_k = sum_j par_kj B_j(theta) Q_kj, so z'_k uses the basis derivatives
        W <- matrix(0, x@ncat, ncol(x@Theta_prime))
        W[-1L, ] <- matrix(x@par, x@ncat - 1L, byrow=TRUE) * x@item.Q[-1L, , drop=FALSE]
        Z1 <- array(bd$d1 %*% t(W), c(N, x@ncat, 1L))
        Z2 <- array(bd$d2 %*% t(W), c(N, x@ncat, 1L, 1L))
        dd <- dbt_derivs(P, Z1, Z2, hess=TRUE)
        DerivTheta_from_arrays(dd$dp1, array(dd$dp2, c(N, x@ncat, 1L)))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'spline', Theta = 'matrix'),
    definition = function(x, Theta){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        P <- ProbTrace(x, Theta)
        Z1 <- lca_Z1(x@par, x@Theta_prime, x@item.Q, x@ncat)
        dP_from_dp1(dbt_derivs(P, Z1)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("ggum", contains = 'AllItemsClass',
         representation = representation())

setMethod(
    f = "print",
    signature = signature(x = 'ggum'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'ggum'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'ggum'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'ggum'),
    definition = function(x){
        x@par[(x@nfact+1L):length(x@par)] #intercepts
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'ggum'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, .2, .2),
                 rnorm(x@nfact),
                 sort(rnorm(x@ncat-1L, 0, 1.5), decreasing = TRUE))
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'ggum'),
    definition = function(x){
        x@par[1L:x@nfact] <- 0
        x@est[1L:x@nfact] <- FALSE
        x
    }
)

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'ggum', Theta = 'matrix'),
    definition = function(x, Theta){
        return(P.ggum(x@par, Theta=Theta, ncat=x@ncat))
    }
)

# TODO write this with Rcpp
P.ggum <- function(par, Theta, ncat)
{
    # C <- ncat - 1
    # D <- (length(par)-C)/2
    # M <- 2*C + 1
    #
    # sumtau <- 0
    # sumdist<-0
    # num <- matrix(nrow=nrow(Theta),ncol=(C+1))
    # P <- matrix(nrow=nrow(Theta),ncol=(C+1))
    #
    # for (d in 1:D) {
    #     dist <- (par[d]**2)*((Theta[,d] - par[(D+d)])**2)
    #     sumdist <- dist+sumdist
    # }
    # dist<-sqrt(sumdist)
    # z1 <- z2 <- num
    #
    # for (w in 0:C) {
    #
    #     x1 <- w*dist
    #     x2 <- (M-w)*dist
    #
    #     if (w>0) {
    #         for (d in 1:D) {
    #             tau <- (par[d]*par[(w+2*D)])
    #             sumtau <- tau + sumtau
    #         }
    #     }
    #
    #     z1[,w + 1] <- x1 + sumtau
    #     z2[,w + 1] <- x2 + sumtau
    #
    #     # num1 <- exp(x1 + sumtau)
    #     # num2 <- exp(x2 + sumtau)
    #     #
    #     # num[,(w+1)] <- num1 + num2
    #
    # }
    #
    # # numtot <- apply(num, 1, sum)
    # #
    # # for (k in 1:(C+1)) {
    # #     P[,k] <- num[,k]/numtot
    # # }
    #
    # # less overflow this way
    # maxz1 <- apply(z1, 1, max)
    # maxz2 <- apply(z2, 1, max)
    # maxz <- pmax(maxz1, maxz2)
    # num2 <- exp(z1 - maxz) + exp(z2 - maxz)
    # den <- rowSums(num2)
    # P <- num2/den
    # P <- ifelse(P < 1e-20, 1e-20, P)
    # P <- ifelse(P > (1 - 1e-20), (1 - 1e-20), P)
    # return(P)

    return(.Call("ggumTraceLinePts", par, Theta, ncat))
}

# complete-data derivative used in parameter estimation (here it is done numerically)
# GGUM written as a divide-by-total model over 2*ncat terms,
# z1_w = w*rho + A*T_w and z2_w = (M - w)*rho + A*T_w (w = 0, ..., C; M = 2C + 1),
# with rho = sqrt(sum_d a_d^2 (theta_d - b_d)^2), A = sum_d a_d, T_w = sum_{v<=w} tau_v;
# P_w = exp(z1_w)/S + exp(z2_w)/S. Returns dP/dpar (dp1) and theta derivatives
derivs.ggum <- function(x, Theta){
    D <- ncol(Theta)
    ncat <- x@ncat
    C <- ncat - 1L
    M <- 2*C + 1
    npar <- length(x@par)
    N <- nrow(Theta)
    a <- x@par[seq_len(D)]
    b <- x@par[D + seq_len(D)]
    tau <- x@par[-seq_len(2L*D)]
    ws <- 0L:C
    U <- Theta - matrix(b, N, D, byrow=TRUE)
    rho <- sqrt(colSums(a^2 * t(U)^2))
    AT <- sum(a) * c(0, cumsum(tau))
    Z <- cbind(outer(rho, ws) + matrix(AT, N, ncat, byrow=TRUE),
               outer(rho, M - ws) + matrix(AT, N, ncat, byrow=TRUE))
    Z <- Z - Z[cbind(seq_len(N), max.col(Z, ties.method='first'))]
    Pf <- exp(Z) / rowSums(exp(Z))
    wfull <- c(ws, M - ws)
    collapse <- function(arr){
        d <- dim(arr)
        R <- prod(d[-(1L:2L)])
        arr <- array(arr, c(N, 2L*ncat, R))
        out <- arr[, seq_len(ncat), , drop=FALSE] + arr[, ncat + seq_len(ncat), , drop=FALSE]
        array(out, c(N, ncat, d[-(1L:2L)]))
    }
    Z1 <- array(0, c(N, 2L*ncat, npar))
    for(d in seq_len(D)){
        drho_a <- a[d] * U[,d]^2 / rho
        drho_b <- -a[d]^2 * U[,d] / rho
        Z1[,,d] <- outer(drho_a, wfull) + matrix(c(AT, AT) / sum(a), N, 2L*ncat, byrow=TRUE)
        Z1[,,D+d] <- outer(drho_b, wfull)
    }
    Tind <- c(ws, ws)
    for(v in seq_along(tau))
        Z1[,,2L*D+v] <- matrix(sum(a) * (Tind >= v), N, 2L*ncat, byrow=TRUE)
    ret <- list(dp1=collapse(dbt_derivs(Pf, Z1)$dp1))
    dT <- d2T <- array(0, c(N, ncat, D))
    for(d in seq_len(D)){
        r1 <- a[d]^2 * U[,d] / rho
        r2 <- a[d]^2 / rho - r1^2 / rho
        tt <- dbt_derivs(Pf, array(outer(r1, wfull), c(N, 2L*ncat, 1L)),
                         array(outer(r2, wfull), c(N, 2L*ncat, 1L, 1L)), hess=TRUE)
        dT[,,d] <- collapse(tt$dp1)
        d2T[,,d] <- collapse(tt$dp2)
    }
    ret$dTheta <- dT
    ret$d2Theta <- d2T
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'ggum', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        ret <- .Call('dparsGGUM', x@par, Theta, x@dat, x@ncat, estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

# derivative of the model wft to the Theta values (done numerically here)
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'ggum', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.ggum(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

# derivative of the probability trace line function wrt Theta (done numerically here)
setMethod(
    f = "dP",
    signature = signature(x = 'ggum', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.ggum(x, Theta)$dp1)
    }
)

# ----------------------------------------------------------------

setClass('custom', contains = 'AllItemsClass',
         representation = representation(name='character',
                                         P='function',
                                         gr='function',
                                         usegr='logical',
                                         hss='function',
                                         gen='function',
                                         usehss='logical',
                                         userdata='list',
                                         useuserdata='logical',
                                         derivType='character',
                                         derivType.hss='character'))

setMethod(
    f = "print",
    signature = signature(x = 'custom'),
    definition = function(x, ...){
        cat('Custom item object named:', x@name)
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'custom'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'custom'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        a <- rep(.001, length(pick))
        a
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'custom'),
    definition = function(x){
    	stop('not written')
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'custom'),
    definition = function(x){
        x@par <- x@gen(x)
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'custom'),
    definition = function(x){
        stop('calculating null models for custom item types is ambiguous.',
             call. = FALSE)
    }
)

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(x@useuserdata) return(x@P(x@par, Theta, x@ncat, x@userdata[[1L]]))
        else return(x@P(x@par, Theta, x@ncat))
    }
)

setMethod("initialize",
          'custom',
          function(.Object, name, par, est, parnames, lbound, ubound,
                   P, gr, hss, gen, userdata, derivType, derivType.hss, dps, dps2) {
              dummyfun <- function(...) return(NULL)
              names(est) <- names(par)
              usegr <- usehss <- useuserdata <- TRUE
              .Object@name <- name
              .Object@par <- par
              .Object@est <- est
              .Object@parnames <- parnames
              .Object@P <- P
              .Object@derivType <- derivType
              .Object@derivType.hss <- derivType.hss
              .Object@itemclass <- 999L
              .Object@dps <- dps
              .Object@dps2 <- dps2
              if(is.null(gr)){
                  .Object@gr <- dummyfun
                  usegr <- FALSE
              } else .Object@gr <- gr
              if(is.null(hss)){
                  .Object@hss <- dummyfun
                  usehss <- FALSE
              } else .Object@hss <- hss
              if(is.null(gen)){
                  .Object@gen <- function(object) object@par
              } else .Object@gen <- gen
              if(is.null(userdata)){
                  .Object@userdata <- list()
                  useuserdata <- FALSE
              } else .Object@userdata <- userdata
              .Object@usegr <- usegr
              .Object@usehss <- usehss
              .Object@useuserdata <- useuserdata
              .Object@lbound <- if(!is.null(lbound)) lbound else rep(-Inf, length(par))
              .Object@ubound <- if(!is.null(ubound)) ubound else rep(Inf, length(par))
              .Object
          }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        grad <- rep(0, length(x@par))
        hess <- matrix(0, length(x@par), length(x@par))
        if(x@usegr) grad <- x@gr(x, Theta)
        else grad[x@est] <- numerical_deriv(x@par[x@est], EML, obj=x,
                                            Theta=Theta, type=x@derivType)
        if(estHess){
            if(x@usehss) hess <- x@hss(x, Theta)
            else hess[x@est, x@est] <- numerical_deriv(x@par[x@est], EML, obj=x,
                                                       Theta=Theta, type=x@derivType.hss,
                                                       gradient=FALSE)
        }
        return(list(grad = grad, hess=hess))
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_DerivTheta(x, Theta)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_dP(x, Theta)
    }
)

# ----------------------------------------------------------------

# itemtype='grsmIRT', 1-dim graded rating scale
# slope, thresholds and 1 location parameters
# ExtractZetas, GenRandomPar, ProbTrace, initialize MODIFIED


setClass("grsmIRT", contains = 'AllItemsClass',
         representation = representation())

setMethod(
  f = "print",
  signature = signature(x = 'grsmIRT'),
  definition = function(x, ...){
    cat('Item object of class:', class(x))
  }
)

setMethod(
  f = "show",
  signature = signature(object = 'grsmIRT'),
  definition = function(object){
    print(object)
  }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
  f = "ExtractLambdas",
  signature = signature(x = 'grsmIRT'),
  definition = function(x, include_fixed = TRUE){
      pick <- if(include_fixed)
          seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
      x@par[pick]
  }
)

#extract the intercepts
setMethod(
  f = "ExtractZetas",
  signature = signature(x = 'grsmIRT'),
  definition = function(x){
    #x@par[(x@nfact+1):(length(x@par))] #intercepts
    x@par[(x@nfact+1):(x@ncat+1)] #intercepts
    # if we set :(length(x@par)), when collapsed, may produce error?
    # MAYBE DOESNT MATTER?
  }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
  f = "GenRandomPars",
  signature = signature(x = 'grsmIRT'),
  definition = function(x){
    par <- c(rlnorm(1,0,1),sort(rnorm(x@ncat-1, 0, 1), decreasing=TRUE), rnorm(1,0,0.5))
    x@par[x@est] <- par[x@est]
    x
  }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
  f = "set_null_model",
  signature = signature(x = 'grsmIRT'),
  definition = function(x){
    x@par[seq_len(x@nfact+x@ncat)] <- 0
    x@est[seq_len(x@nfact+x@ncat)] <- FALSE
    x
  }
)

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
  f = "ProbTrace",
  signature = signature(x = 'grsmIRT', Theta = 'matrix'),
  definition = function(x, Theta){


    th1 = Theta[,1];

    ncat = x@ncat
    a1 = x@par[1]
    d = x@par[2:ncat]
    c = x@par[ncat+1]
    nr = nrow(Theta); nc=ncat-1

    if (all(d == sort(d, decreasing=TRUE))) {

      D.star = matrix(c+d, nrow=nr, ncol=nc, byrow=TRUE)
      TH1 = matrix(th1, nrow=nr, ncol=nc)
      A = matrix(a1, nrow=nr, ncol=nc)
      P.star = 1/(1+exp(-A*(D.star+TH1)))

      P=cbind(1, P.star)-cbind(P.star, 0)

      P <- ifelse(P < 1e-20, 1e-20, P)
      P <- ifelse(P > (1 - 1e-20), (1 - 1e-20), P)
    } else {

      P <- matrix(1e-20, nrow=nr, ncol=ncat)}

    return(P)

  }
)

# complete-data derivative used in parameter estimation
# Analytic Derivation is provided...
# and it fails, numerical derivation is used.

# analytic derivatives of the grsmIRT item: boundaries
# Pstar_k = plogis(a * (theta + c + b_k)), par = c(a, b_1, ..., b_{ncat-1}, c)
derivs.grsmIRT <- function(x, Theta, hess = FALSE, theta = TRUE){
    ncat <- x@ncat
    npar <- length(x@par)
    nb <- ncat - 1L
    N <- nrow(Theta)
    a <- x@par[1L]
    b <- x@par[2L:ncat]
    cc <- x@par[npar]
    th <- Theta[,1L]
    ret <- list(dp1=array(0, c(N, ncat, npar)), dTheta=array(0, c(N, ncat, 1L)),
                d2Theta=array(0, c(N, ncat, 1L)))
    if(hess) ret$dp2 <- array(0, c(N, ncat, npar, npar))
    # ProbTrace() returns a constant when the b's are not decreasing
    if(!all(b == sort(b, decreasing=TRUE))) return(ret)
    U <- outer(th + cc, b, '+')
    PS <- plogis(a * U)
    psi <- PS * (1 - PS)
    psi2 <- psi * (1 - 2 * PS)
    B1 <- array(0, c(N, nb, npar))
    B1[,,1L] <- psi * U
    for(k in seq_len(nb)) B1[,k,k+1L] <- psi[,k] * a
    B1[,,npar] <- psi * a
    ret$dp1 <- boundary2cat(B1)
    if(hess){
        # w = a*U: w_a = U, w_b = w_c = a, w_ab = w_ac = 1
        W1 <- B1 / array(psi, dim(B1))
        B2 <- array(0, c(N, nb, npar, npar))
        for(p in seq_len(npar))
            for(q in p:npar)
                B2[,,p,q] <- B2[,,q,p] <- psi2 * W1[,,p] * W1[,,q]
        B2[,,1L,npar] <- B2[,,npar,1L] <- B2[,,1L,npar] + psi
        for(k in seq_len(nb))
            B2[,k,1L,k+1L] <- B2[,k,k+1L,1L] <- B2[,k,1L,k+1L] + psi[,k]
        ret$dp2 <- boundary2cat(B2)
    }
    if(theta){
        ret$dTheta <- boundary2cat(array(psi * a, c(N, nb, 1L)))
        ret$d2Theta <- boundary2cat(array(psi2 * a^2, c(N, nb, 1L)))
    }
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'grsmIRT', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(!any(x@est))
            return(list(grad=numeric(length(x@par)),
                        hess=matrix(0, length(x@par), length(x@par))))
        dd <- derivs.grsmIRT(x, Theta, hess=estHess, theta=FALSE)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess)
    }
)


# derivative of the model wft to the Theta values (done numerically here)
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'grsmIRT', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.grsmIRT(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

# derivative of the probability trace line function wrt Theta (done numerically here)
setMethod(
    f = "dP",
    signature = signature(x = 'grsmIRT', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.grsmIRT(x, Theta, theta=FALSE)$dp1)
    }
)

# defines how the item should be initiallized with the S4 function new()
#   before the parameter estimates are updated
#   (set starting values, lower/upper bounds, logicals indicating estimation, etc)
setMethod("initialize",
          'grsmIRT',
          function(.Object, nfact, ncat){
            if(nfact != 1L)
                stop('grsmIRT only possible for unidimensional models', call.=FALSE)
            stopifnot(ncat >= 2L)
            .Object@par <- c(rep(1, nfact),  seq(1, -1, length.out=ncat-1), 0)
            #.Object@par <- c(rep(1, nfact),  seq(-3, 3, length.out=ncat-1), 0)
            # -3 ~ 3 seems to be too far away
            names(.Object@par) = c(paste("a", seq_len(nfact), sep=""),
                                   paste("b", seq_len(ncat-1L), sep=""), "c")
            .Object@est <- c(rep(TRUE, nfact), rep(TRUE,ncat-1L), TRUE)
            .Object@parnames <- names(.Object@par)
            .Object@lbound <- rep(-Inf, nfact+ncat)
            .Object@ubound <- rep(Inf, nfact+ncat)
            .Object
          }
)


# ----------------------------------------------------------------

setClass("gpcmIRT", contains = 'AllItemsClass',
         representation = representation())

setMethod(
    f = "print",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'gpcmIRT'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x){
        x@par[-c(1, length(x@par))]
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x){
        par <- c(rlnorm(1,0,1),
                 sort(rnorm(x@ncat-1, 0, 1), decreasing=FALSE), 0)
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x){
        x@par[1L] <- 0
        x@est[1L] <- FALSE
        x
    }
)

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'gpcmIRT', Theta = 'matrix'),
    definition = function(x, Theta){
        .Call('gpcmIRTTraceLinePts', x@par, Theta, FALSE, numeric(0))
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'gpcmIRT', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- .Call("dparsgpcmIRT", x@par, Theta, offterm, x@dat,
                     length(x@par) - ncol(Theta), estHess)
        if(!estHess) ret$hess <- matrix(0, length(x@par), length(x@par))
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)


# derivative of the model wrt to the Theta values
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'gpcmIRT', Theta = 'matrix'),
    definition = function(x, Theta){
        zp <- x@par[1L] * (0:(x@ncat - 1L))
        P <- probtrace(x, Theta)
        m1 <- as.numeric(P %*% zp)
        m2 <- as.numeric(P %*% (zp^2))
        varz <- m2 - m1^2
        grad <- hess <- vector("list", x@ncat)
        for (i in seq_len(x@ncat)) {
            g <- zp[i] - m1
            grad[[i]] <- matrix(P[, i] * g, ncol = 1L)
            hess[[i]] <- matrix(P[, i] * (g^2 - varz), ncol = 1L)
        }
        list(grad = grad, hess = hess)
    }
)

# derivative of the probability trace line function wrt Theta (done numerically here)
setMethod(
    f = "dP",
    signature = signature(x = 'gpcmIRT', Theta = 'matrix'),
    definition = function(x, Theta){
        # z_k = sum_{l<=k} [a(theta - b_l) + c], k = 0, ..., ncat-1
        ncat <- x@ncat
        npar <- length(x@par)
        a <- x@par[1L]
        b <- x@par[2L:ncat]
        th <- Theta[,1L]
        N <- length(th)
        ks <- 0L:(ncat - 1L)
        bsum <- c(0, cumsum(b))
        Z1 <- array(0, c(N, ncat, npar))
        Z1[,,1L] <- outer(th, ks) - matrix(bsum, N, ncat, byrow=TRUE)
        for(l in seq_along(b))
            Z1[,,l+1L] <- matrix(-a * (ks >= l), N, ncat, byrow=TRUE)
        Z1[,,npar] <- matrix(ks, N, ncat, byrow=TRUE)
        P <- ProbTrace(x, Theta)
        dP_from_dp1(dbt_derivs(P, Z1)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("monopoly", contains = 'AllItemsClass',
         representation = representation(k='integer'))

setMethod(
    f = "print",
    signature = signature(x = 'monopoly'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'monopoly'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'monopoly'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'monopoly'),
    definition = function(x){
        x@par[-c(1, length(x@par))]
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'monopoly'),
    definition = function(x){
        par <- c(rnorm(1),
                 sort(rnorm(x@ncat-1, 0, 2)),
                 rnorm(x@k*2))
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'monopoly'),
    definition = function(x){
        x@par[1L] <- 0
        x@est[1L] <- FALSE
        x
    }
)

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'monopoly', Theta = 'matrix'),
    definition = function(x, Theta){
        .Call('monopolyTraceLinePts', x@par, Theta, x@ncat, x@k)
    }
)

# divide-by-total derivative structure of the monopoly item:
# z_j = xi_j + j * m(theta), with m() the monotone polynomial (see src/dpars.cpp)
derivs.monopoly <- function(x, Theta, hess = FALSE, theta = TRUE){
    ncat <- x@ncat
    npar <- length(x@par)
    N <- nrow(Theta)
    k <- x@k
    np <- 2L*k + 1L
    md <- .Call('monopolyDerivs', x@par, Theta, ncat, k)
    loc <- c(1L, ncat + seq_len(np - 1L))
    js <- 0L:(ncat - 1L)
    Z1 <- array(0, c(N, ncat, npar))
    for(l in seq_len(ncat - 1L))
        Z1[,,l+1L] <- matrix(as.numeric(js >= l), N, ncat, byrow=TRUE)
    for(r in seq_len(np))
        Z1[,,loc[r]] <- outer(md$M1[,r], js)
    Z2 <- NULL
    if(hess){
        Z2 <- array(0, c(N, ncat, npar, npar))
        for(r in seq_len(np))
            for(t in seq_len(np))
                Z2[,,loc[r],loc[t]] <- outer(md$X2[,(r-1L)*np + t], js)
    }
    P <- ProbTrace(x, Theta)
    ret <- dbt_derivs(P, Z1, Z2, hess=hess)
    if(!theta) return(ret)
    # theta derivatives: dz_j/dtheta = j m'(theta), d2z_j/dtheta2 = j m''(theta)
    T1 <- array(outer(md$dm, js), c(N, ncat, 1L))
    T2 <- array(outer(md$d2m, js), c(N, ncat, 1L, 1L))
    tt <- dbt_derivs(P, T1, T2, hess=TRUE)
    ret$dTheta <- tt$dp1
    ret$d2Theta <- array(tt$dp2, c(N, ncat, 1L))
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'monopoly', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- .Call('dparsMonopoly', x@par, Theta, x@dat, x@ncat, x@k, estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        return(ret)
    }
)

# derivative of the model wft to the Theta values (done numerically here)
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'monopoly', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.monopoly(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

# derivative of the probability trace line function wrt Theta (done numerically here)
setMethod(
    f = "dP",
    signature = signature(x = 'monopoly', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.monopoly(x, Theta, theta=FALSE)$dp1)
    }
)

# ----------------------------------------------------------------

# Sequential (continuation ratio) items. Step j = 1, ..., K-1 has the linear predictor
# z_j = a_j' theta + d_j (a_j = a for 'sequential'/'Tutz', step-specific for 'gsequential')
# and the step probability F(z_j), where F() is the 'link' item_args option (logit, probit,
# or cloglog). For direction = 'forward', F(z_j) = P(x >= j | x >= j-1); for
# direction = 'backward', F(z_j) = P(x = j | x <= j)
setClass("sequential", contains = 'AllItemsClass',
         representation = representation(link='character', direction='character'),
         prototype = prototype(link='logit', direction='forward'))

setClass("gsequential", contains = 'sequential')

sequential_links <- function() c('logit', 'probit', 'cloglog')

# objects saved with older versions of mirt do not contain the link/direction slots
seq_link <- function(x)
    if(.hasSlot(x, 'link') && length(x@link)) x@link else 'logit'
seq_direction <- function(x)
    if(.hasSlot(x, 'direction') && length(x@direction)) x@direction else 'forward'

# nfact x (K-1) matrix of step slopes
seq_slopes <- function(x, nfact = x@nfact){
    nb <- x@ncat - 1L
    if(is(x, 'gsequential')) matrix(x@par[seq_len(nfact * nb)], nfact, nb)
    else matrix(x@par[seq_len(nfact)], nfact, nb)
}

seq_intercepts <- function(x) x@par[length(x@par) - (x@ncat - 2L):0]

# ncat x (K-1) indicators: log P_k = sum_j C1[k,j] log F(z_j) + C0[k,j] log(1 - F(z_j))
seq_design <- function(ncat, direction){
    nb <- ncat - 1L
    k <- matrix(0L:nb, ncat, nb)
    j <- matrix(seq_len(nb), ncat, nb, byrow=TRUE)
    if(direction == 'forward') list(C1 = (j <= k) * 1, C0 = (j == k + 1L) * 1)
    else list(C1 = (j == k) * 1, C0 = (j > k) * 1)
}

# log F, log(1 - F), and their first two derivatives in z, each evaluated elementwise
seq_linkfuns <- function(z, link, derivs = TRUE){
    switch(link,
           logit={
               ret <- list(logF=plogis(z, log.p=TRUE),
                           log1mF=plogis(z, lower.tail=FALSE, log.p=TRUE))
               if(derivs){
                   F <- plogis(z)
                   ret$h1 <- 1 - F
                   ret$g1 <- -F
                   ret$h2 <- ret$g2 <- -F * (1 - F)
               }
           },
           probit={
               ret <- list(logF=pnorm(z, log.p=TRUE),
                           log1mF=pnorm(z, lower.tail=FALSE, log.p=TRUE))
               if(derivs){
                   ld <- dnorm(z, log=TRUE)
                   r <- exp(ld - ret$logF)
                   s <- exp(ld - ret$log1mF)
                   ret$h1 <- r
                   ret$h2 <- -r * (z + r)
                   ret$g1 <- -s
                   ret$g2 <- s * (z - s)
               }
           },
           cloglog={
               u <- exp(z)
               ret <- list(logF=log(-expm1(-u)), log1mF=-u)
               if(derivs){
                   # h1 = u / (exp(u) - 1); h2 = h1 * (1 + u / (exp(-u) - 1))
                   h1 <- ifelse(u > 0, u / expm1(u), 1)
                   ret$h1 <- h1
                   ret$h2 <- ifelse(u > 0, h1 * (1 + u / expm1(-u)), 0)
                   ret$g1 <- ret$g2 <- -u
               }
           },
           stop('link must be one of: ', paste(sequential_links(), collapse=', '), call.=FALSE))
    # bounded to avoid 0 * -Inf in the design products (exp(-700) is effectively 0)
    ret$logF <- pmax(ret$logF, -700)
    ret$log1mF <- pmax(ret$log1mF, -700)
    ret
}

# item_args: a list with elements named after the items, each a list of options for that item.
# Returns one (validated, completed) list per item; NULL for items without item_args options
resolve_item_args <- function(item_args, itemnames, itemtype){
    if(is.null(item_args)) item_args <- list()
    if(!is.list(item_args))
        stop('item_args must be a list', call.=FALSE)
    if(length(item_args)){
        nms <- names(item_args)
        if(is.null(nms) || any(nms == ''))
            stop('All elements of item_args must be named after the items they apply to',
                 call.=FALSE)
        bad <- setdiff(nms, itemnames)
        if(length(bad))
            stop('item_args names do not match any item: ', paste(bad, collapse=', '),
                 call.=FALSE)
    }
    ret <- vector('list', length(itemnames))
    for(i in seq_along(itemnames)){
        args <- item_args[[itemnames[i]]]
        if(itemtype[i] %in% c('sequential', 'Tutz', 'gsequential')){
            ret[[i]] <- sequential_args(args, itemnames[i])
        } else if(itemtype[i] == 'ibm'){
            ret[[i]] <- ibm_args(args, itemnames[i])
        } else if(itemtype[i] == 'crm'){
            ret[[i]] <- crm_args(args, itemnames[i])
        } else if(length(args)){
            stop(sprintf('item_args are not supported for itemtype \'%s\' (item %s)',
                         itemtype[i], itemnames[i]), call.=FALSE)
        }
    }
    ret
}

sequential_args <- function(args, itemname){
    if(is.null(args)) args <- list()
    if(!is.list(args))
        stop(sprintf('item_args element for item %s must be a list', itemname), call.=FALSE)
    bad <- setdiff(names(args), c('link', 'direction'))
    if(length(bad) || (length(args) && is.null(names(args))))
        stop(sprintf('Invalid item_args element(s) for sequential item %s: %s. Supported: link, direction',
                     itemname, paste(bad, collapse=', ')), call.=FALSE)
    link <- if(is.null(args$link)) 'logit' else args$link
    direction <- if(is.null(args$direction)) 'forward' else args$direction
    if(length(link) != 1L || !(link %in% sequential_links()))
        stop(sprintf('item_args link for item %s must be one of: %s', itemname,
                     paste(sequential_links(), collapse=', ')), call.=FALSE)
    if(length(direction) != 1L || !(direction %in% c('forward', 'backward')))
        stop(sprintf('item_args direction for item %s must be \'forward\' or \'backward\'', itemname),
             call.=FALSE)
    list(link=link, direction=direction)
}

# data-based starting intercepts from the observed step (continuation) proportions,
# inflated to account for the slopes given standard normal latent traits
seq_start_intercepts <- function(counts, link, direction, a){
    ncat <- length(counts)
    counts <- counts + .5
    p <- if(direction == 'forward'){
        sapply(seq_len(ncat - 1L), function(j) sum(counts[(j+1L):ncat]) / sum(counts[j:ncat]))
    } else {
        sapply(seq_len(ncat - 1L), function(j) counts[j+1L] / sum(counts[1L:(j+1L)]))
    }
    q <- switch(link, logit=qlogis(p), probit=qnorm(p), cloglog=log(-log1p(-p)))
    q * sqrt(1 + sum(a^2) * ifelse(link == 'probit', 1, 1/2.89))
}

P.sequential <- function(x, Theta){
    nb <- x@ncat - 1L
    Z <- Theta %*% seq_slopes(x, ncol(Theta)) + matrix(seq_intercepts(x), nrow(Theta), nb, byrow=TRUE)
    lf <- seq_linkfuns(Z, seq_link(x), derivs=FALSE)
    C <- seq_design(x@ncat, seq_direction(x))
    P <- exp(lf$logF %*% t(C$C1) + lf$log1mF %*% t(C$C0))
    P[P < 1e-50] <- 1e-50
    P
}

setMethod(
    f = "print",
    signature = signature(x = 'sequential'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'sequential'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'sequential'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

# for step-specific slopes use the average slope across the steps
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'gsequential'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        rowMeans(seq_slopes(x))[pick]
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'sequential'),
    definition = function(x){
        seq_intercepts(x)
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'sequential'),
    definition = function(x){
        nslope <- length(x@par) - (x@ncat - 1L)
        par <- c(rlnorm(nslope, meanlog=0, sdlog=.5),
                 sort(rnorm(x@ncat-1L, sd = 2), decreasing=seq_direction(x) == 'forward'))
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'sequential'),
    definition = function(x){
        nslope <- length(x@par) - (x@ncat - 1L)
        x@par[seq_len(nslope)] <- 0
        x@est[seq_len(nslope)] <- FALSE
        x
    }
)

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'sequential', Theta = 'matrix'),
    definition = function(x, Theta, itemexp = FALSE){
        P.sequential(x, Theta)
    }
)

# analytic derivatives of the sequential item: with z_j the step linear predictors,
# log P_k = sum_j C1[k,j] log F(z_j) + C0[k,j] log(1 - F(z_j)) (see seq_design())
derivs.sequential <- function(x, Theta, hess = FALSE, theta = TRUE){
    nfact <- ncol(Theta)
    ncat <- x@ncat
    nb <- ncat - 1L
    npar <- length(x@par)
    N <- nrow(Theta)
    A <- seq_slopes(x, nfact)
    Z <- Theta %*% A + matrix(seq_intercepts(x), N, nb, byrow=TRUE)
    lf <- seq_linkfuns(Z, seq_link(x))
    C <- seq_design(ncat, seq_direction(x))
    # F1[,k,j], F2[,k,j]: first/second derivative of log P_k in z_j
    F1 <- F2 <- array(0, c(N, ncat, nb))
    for(j in seq_len(nb)){
        F1[,,j] <- outer(lf$h1[,j], C$C1[,j]) + outer(lf$g1[,j], C$C0[,j])
        F2[,,j] <- outer(lf$h2[,j], C$C1[,j]) + outer(lf$g2[,j], C$C0[,j])
    }
    # dz_j/dpar: theta for the slopes of step j, 1 for d_j, 0 otherwise
    nslope <- npar - nb
    gseq <- is(x, 'gsequential')
    X <- function(j, p){
        if(p <= nslope){
            if(gseq){
                if((p - 1L) %/% nfact + 1L == j) Theta[,(p - 1L) %% nfact + 1L] else 0
            } else Theta[,p]
        } else as.numeric(p - nslope == j)
    }
    L1 <- array(0, c(N, ncat, npar))
    for(p in seq_len(npar))
        for(j in seq_len(nb))
            L1[,,p] <- L1[,,p] + F1[,,j] * X(j, p)
    L2 <- NULL
    if(hess){
        L2 <- array(0, c(N, ncat, npar, npar))
        for(p in seq_len(npar))
            for(q in p:npar)
                for(j in seq_len(nb))
                    L2[,,p,q] <- L2[,,q,p] <- L2[,,p,q] + F2[,,j] * (X(j, p) * X(j, q))
    }
    P <- exp(lf$logF %*% t(C$C1) + lf$log1mF %*% t(C$C0))
    P[P < 1e-50] <- 1e-50
    ret <- logP2P(P, L1, L2)
    ret$P <- P
    if(!theta) return(ret)
    T1 <- T2 <- array(0, c(N, ncat, nfact))
    for(f in seq_len(nfact)){
        for(j in seq_len(nb)){
            T1[,,f] <- T1[,,f] + F1[,,j] * A[f,j]
            T2[,,f] <- T2[,,f] + F2[,,j] * A[f,j]^2
        }
    }
    ret$dTheta <- array(as.vector(P) * T1, dim(T1))
    ret$d2Theta <- array(as.vector(P) * (T1^2 + T2), dim(T1))
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'sequential', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(!any(x@est))
            return(list(grad=numeric(length(x@par)),
                        hess=matrix(0, length(x@par), length(x@par))))
        dd <- derivs.sequential(x, Theta, hess=estHess, theta=FALSE)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess, P=dd$P)
    }
)

# derivative of the model wft to the Theta values
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'sequential', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.sequential(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

# derivative of the probability trace line function wrt the parameters
setMethod(
    f = "dP",
    signature = signature(x = 'sequential', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.sequential(x, Theta, theta=FALSE)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("fivePL", contains = 'AllItemsClass',
         representation = representation())

setMethod(
    f = "print",
    signature = signature(x = 'fivePL'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'fivePL'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'fivePL'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'fivePL'),
    definition = function(x){
        x@par[length(x@par)] #intercepts
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'fivePL'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=0, sdlog=.5),
                 rnorm(1L),
                 rnorm(1L, -2, .5),
                 rnorm(1L, 2, .5),
                 1)
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'fivePL'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

P.5PL <- function(x, Theta, ncat = 2L){
    a <- x@par[1L]
    d <- x@par[2L]
    g <- 1 / (1 + exp(-x@par[1L + 2L]))
    u <- 1 / (1 + exp(-x@par[1L + 3L]))
    S <- exp(x@par[5L])
    P <- g + (u-g)/ (1 + exp(-1*(a * Theta + d)) )^S
    cbind(1-P, P)
}

# analytic derivatives of the 5PL. With L = plogis(a*theta + d), M = L^S,
# P1 = g + (u - g) * M, where g = plogis(par[3]), u = plogis(par[4]), S = exp(par[5])
derivs.5PL <- function(x, Theta, hess = FALSE){
    par <- x@par
    th <- as.vector(Theta[,1L])
    N <- length(th)
    a <- par[1L]
    g <- plogis(par[3L])
    u <- plogis(par[4L])
    S <- exp(par[5L])
    z <- a * th + par[2L]
    L <- plogis(z)
    logL <- plogis(z, log.p=TRUE)
    M <- exp(S * logL)
    del <- u - g
    gg <- g * (1 - g)
    uu <- u * (1 - u)
    Mz <- S * M * (1 - L)
    Ms <- S * M * logL
    d1 <- cbind(del * Mz * th, del * Mz, gg * (1 - M), uu * M, del * Ms)
    dp1 <- array(0, c(N, 2L, 5L))
    dp1[,2L,] <- d1
    dp1[,1L,] <- -d1
    ret <- list(dp1=dp1)
    if(hess){
        Mzz <- Mz * (S * (1 - L) - L)
        Mzs <- S * (1 - L) * M * (1 + S * logL)
        Mss <- Ms * (S * logL + 1)
        H <- array(0, c(N, 5L, 5L))
        H[,1L,1L] <- del * Mzz * th^2
        H[,1L,2L] <- H[,2L,1L] <- del * Mzz * th
        H[,2L,2L] <- del * Mzz
        H[,1L,3L] <- H[,3L,1L] <- -gg * Mz * th
        H[,1L,4L] <- H[,4L,1L] <- uu * Mz * th
        H[,1L,5L] <- H[,5L,1L] <- del * Mzs * th
        H[,2L,3L] <- H[,3L,2L] <- -gg * Mz
        H[,2L,4L] <- H[,4L,2L] <- uu * Mz
        H[,2L,5L] <- H[,5L,2L] <- del * Mzs
        H[,3L,3L] <- gg * (1 - 2*g) * (1 - M)
        H[,4L,4L] <- uu * (1 - 2*u) * M
        H[,3L,5L] <- H[,5L,3L] <- -gg * Ms
        H[,4L,5L] <- H[,5L,4L] <- uu * Ms
        H[,5L,5L] <- del * Mss
        dp2 <- array(0, c(N, 2L, 5L, 5L))
        dp2[,2L,,] <- H
        dp2[,1L,,] <- -H
        ret$dp2 <- dp2
    }
    ret$dTheta <- del * Mz * a
    ret$d2Theta <- del * Mz * (S * (1 - L) - L) * a^2
    ret
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'fivePL', Theta = 'matrix'),
    definition = function(x, Theta, itemexp = FALSE){
        ret <- P.5PL(x=x, Theta=Theta)
        ret
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'fivePL', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(!any(x@est))
            return(list(grad=numeric(length(x@par)),
                        hess=matrix(0, length(x@par), length(x@par))))
        dd <- derivs.5PL(x, Theta, hess=estHess)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'fivePL', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.5PL(x, Theta)
        list(grad=list(matrix(-dd$dTheta), matrix(dd$dTheta)),
             hess=list(matrix(-dd$d2Theta), matrix(dd$d2Theta)))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'fivePL', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.5PL(x, Theta)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("cll", contains = 'AllItemsClass',
         representation = representation())

setMethod(
    f = "print",
    signature = signature(x = 'cll'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'cll'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'cll'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        numeric(length(pick))
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'cll'),
    definition = function(x){
        x@par[length(x@par)] #intercepts
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'cll'),
    definition = function(x){
        par <- rnorm(1L)
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'cll'),
    definition = function(x){
        x
    }
)

P.cll <- function(x, Theta, ncat = 2L){
    b <- x@par[1L]
    P <- 1 - exp(-1 * exp(Theta - b))
    P <- ifelse(P > 1 - 1e-16, 1 - 1e-16, P)
    cbind(1-P, P)
}

dP.cll <- function(x, Theta, ncat = 2L)
{
    .e1 <- exp(Theta - x@par[1L])
    .e4 <- exp(-.e1) * .e1
    cbind(.e4, -.e4)
}

d2P.cll <- function(x, Theta, ncat = 2L)
{
    .e1 <- exp(Theta - x@par[1L])
    .e5 <- exp(-.e1) * .e1 * (.e1 - 1)
    cbind(.e5, -.e5)
}

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'cll', Theta = 'matrix'),
    definition = function(x, Theta, itemexp = FALSE){
        ret <- P.cll(x=x, Theta=Theta)
        ret
    }
)

# complete-data derivative used in parameter estimation
setMethod(
    f = "Deriv",
    signature = signature(x = 'cll', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        grad <- rep(0, length(x@par))
        hess <- matrix(0, length(x@par), length(x@par))
        if(any(x@est)){
            dp1 <- array(dP.cll(x, Theta), c(nrow(Theta),x@ncat,length(x@par)))
            grad <- symbolicGrad_par(x, Theta, dp1=dp1)
            if(estHess){
                dp2 <- array(d2P.cll(x, Theta), c(nrow(Theta),x@ncat,length(x@par), length(x@par)))
                hess <- symbolicHessian_par(x, Theta, dp1=dp1, dp2=dp2)
            }
        }
        ret <- list(grad=grad, hess=hess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

# derivative of the model wft to the Theta values (done numerically here)
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'cll', Theta = 'matrix'),
    definition = function(x, Theta){
        # P1 = 1 - exp(-e), e = exp(theta - b)
        e <- exp(Theta[,1L] - x@par[1L])
        d1 <- e * exp(-e)
        d2 <- d1 * (1 - e)
        list(grad=list(matrix(-d1), matrix(d1)),
             hess=list(matrix(-d2), matrix(d2)))
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'cll', Theta = 'matrix'),
    definition = function(x, Theta){
        dp1 <- array(dP.cll(x, Theta), c(nrow(Theta), x@ncat, length(x@par)))
        dP_from_dp1(dp1)
    }
)

# ----------------------------------------------------------------

setClass("ull", contains = 'AllItemsClass',
         representation = representation())

setMethod(
    f = "print",
    signature = signature(x = 'ull'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'ull'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'ull'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        numeric(length(pick))
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'ull'),
    definition = function(x){
        x@par[length(x@par)] #intercepts
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'ull'),
    definition = function(x){
        par <- c(rlnorm(1L, .2, .3), sort(rnorm(x@ncat-1L), decreasing = TRUE))
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'ull'),
    definition = function(x){
        x@par[1L] <- 0
        x@est[1L] <- FALSE
        x
    }
)

P.ull <- function(x, Theta, ncat){
    eta <- x@par[1L]
    lambdas <- exp(x@par[2L:length(x@par)])
    TheEta <- Theta^eta
    ret <- matrix(0, nrow(Theta), ncat)
    PS <- matrix(0, nrow(Theta), ncat+1L)
    PS[,1L] <- 1
    for(i in 1L:(ncat-1L))
        PS[,i+1L] <- lambdas[i] * TheEta / (1 + lambdas[i] * TheEta)
    for(i in 1L:ncat)
        ret[,i] <- PS[,i] - PS[,i+1L]
    ret
}

# analytic derivatives of the ULL. The boundary curves are
# Pstar_k = plogis(log(lambda_k) + eta * log(theta)), with par = c(eta, log(lambda))
derivs.ull <- function(x, Theta, hess = FALSE){
    N <- nrow(Theta)
    nb <- x@ncat - 1L
    npar <- length(x@par)
    eta <- x@par[1L]
    lt <- as.vector(log(Theta[,1L]))
    PS <- plogis(outer(eta * lt, x@par[-1L], '+'))
    psi <- PS * (1 - PS)
    psi2 <- psi * (1 - 2 * PS)
    B1 <- array(0, c(N, nb, npar))
    B1[,,1L] <- psi * lt
    for(j in seq_len(nb)) B1[,j,j+1L] <- psi[,j]
    ret <- list(dp1=boundary2cat(B1))
    if(hess){
        B2 <- array(0, c(N, nb, npar, npar))
        B2[,,1L,1L] <- psi2 * lt^2
        for(j in seq_len(nb)){
            B2[,j,1L,j+1L] <- B2[,j,j+1L,1L] <- psi2[,j] * lt
            B2[,j,j+1L,j+1L] <- psi2[,j]
        }
        ret$dp2 <- boundary2cat(B2)
    }
    th <- as.vector(Theta[,1L])
    ret$dTheta <- boundary2cat(array(psi * eta / th, c(N, nb, 1L)))
    ret$d2Theta <- boundary2cat(array(psi2 * (eta / th)^2 - psi * eta / th^2,
                                      c(N, nb, 1L)))
    ret
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'ull', Theta = 'matrix'),
    definition = function(x, Theta, itemexp = FALSE){
        ret <- P.ull(x=x, Theta=Theta, ncat=x@ncat)
        ret
    }
)

# complete-data derivative used in parameter estimation
setMethod(
    f = "Deriv",
    signature = signature(x = 'ull', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(!any(x@est))
            return(list(grad=numeric(length(x@par)),
                        hess=matrix(0, length(x@par), length(x@par))))
        dd <- derivs.ull(x, Theta, hess=estHess)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess)
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'ull', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.ull(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'ull', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.ull(x, Theta)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("Luo2001", contains = 'AllItemsClass',
         representation = representation(fn.fold='character',
                                         fn='function',
                                         dfn='function'))

setMethod(
    f = "print",
    signature = signature(x = 'Luo2001'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'Luo2001'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'Luo2001'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'Luo2001'),
    definition = function(x){
        x@par[x@nfact + 1:x@nfact] # b terms
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'Luo2001'),
    definition = function(x){
        par <- c(rlnorm(x@nfact), rnorm(x@nfact), rnorm(x@ncat-1))
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'Luo2001'),
    definition = function(x){
        x@par[1:x@nfact] <- 0
        x@est[1:x@nfact] <- FALSE
        x
    }
)

# graded unfolding model
# P.Lui2001.gum <- function(x, C, k)
#     cosh(((2*C+1)/2 + 1 - k)*x) / cosh(((2*C+1)/2 - k)*x)
# dP.Lui2001.gum <- function(x, C, k){
#     .e1 <- (1 + 2 * C)/2
#     .e2 <- .e1 - k
#     .e4 <- .e1 + 1 - k
#     .e5 <- x * .e2
#     .e6 <- cosh(.e5)
#     .e7 <- x * .e4
#     (.e4 * sinh(.e7) - .e2 * cosh(.e7) * sinh(.e5)/.e6)/.e6
# }

# absolute logistic model
P.Lui2001.alm <- function(x, C, k) exp(abs(x))
dP.Lui2001.alm <- function(x, C, k) exp(abs(x)) * sign(x)

# simple squared logistic model
P.Lui2001.sslm <- function(x, C, k) exp(x^2)
dP.Lui2001.sslm <- function(x, C, k) 2*(x*exp(x^2))

# parallellogram analysis model
P.Lui2001.paralla <- function(x, C, k) x^2
dP.Lui2001.paralla <- function(x, C, k) 2*x

# hyperbolic cosine model
P.Lui2001.hcm <- function(x, C, k) cosh(x)
dP.Lui2001.hcm <- function(x, C, k) sinh(x)

pick.Lui2001.fn <- function(fn.fold){
    switch(fn.fold,
           'alm' = P.Lui2001.alm,
           'hcm' = P.Lui2001.hcm,
           'sslm'= P.Lui2001.sslm,
           'paralla'=P.Lui2001.paralla)
}

pick.Lui2001.dfn <- function(fn.fold){
    switch(fn.fold,
           'alm' = dP.Lui2001.alm,
           'hcm' = dP.Lui2001.hcm,
           'sslm'= dP.Lui2001.sslm,
           'paralla'=dP.Lui2001.paralla)
}

P.Lui2001 <- function(par, Theta, ncat, fn, details = FALSE){
    C <- ncat-1
    nfact <- ncol(Theta)
    as <- par[1:nfact]
    d <- par[nfact+1]
    rho <- exp(par[(nfact + 2):length(par)]) # keep positive
    dT <- colSums(as * t(Theta)) + d
    xi_rho <- numeric(C)
    xi_td <- matrix(0, nrow(Theta), C)
    for(i in 1:C){
        xi_rho[i] <- fn(rho[i], C=C, k=i)
        xi_td[,i] <- fn(dT, C=C, k=i)
    }
    denom <- t(xi_rho + t(xi_td))
    Qs <- xi_td / denom
    Ps <- t(xi_rho / t(denom))
    pat <- Qs
    ret <- matrix(0, nrow(Theta), ncat)
    for(i in 1:ncat){
        if(i > 1)
            pat[,i-1] <- Ps[,i-1]
        ret[,i] <- apply(pat, 1, prod)
    }
    if(details)
        return(list(fn.rho=xi_rho, fn.dT=xi_td[,1],
                    uP=ret, P=ret/rowSums(ret),
                    NC=rowSums(ret), denom=denom, qs=Qs, ps=Ps))
    ret <- ret / rowSums(ret)
    ret
}

dLL.Lui2001 <- function (par, Theta, dat, ncat, fn, d.fn)
{
    details <- P.Lui2001(par=par, Theta=Theta, ncat=ncat, fn=fn, details=TRUE)
    Ps <- details$P
    uPs <- details$uP
    NC <- details$NC
    denom <- details$denom
    nfact <- ncol(Theta)
    C <- ncat - 1
    as <- par[1:nfact]
    d <- par[nfact+1]
    rhos <- par[(nfact+2):length(par)]
    erhos <- exp(rhos)
    dT <- colSums(as * t(Theta)) + d
    fn.dT <- details$fn.dT
    fn.rho <- dfn.rho <- details$fn.rho
    for(i in 1:C)
        dfn.rho[i] <- d.fn(erhos[i], C=C, k=i)
    dfn.rho <- dfn.rho * erhos
    dfn.dT <- d.fn(dT)
    dat_Ps <- dat / Ps
    d.ad <- cbind(Theta, 1)
    dd <- numeric(length(par))

    # d.rhos
    for(i in 1:C){
        pick <- 1:i
        dNC <- dfn.rho[i] * ( rowSums(0 - uPs[ ,pick,drop=FALSE] / denom[,i]) +
                             rowSums(uPs[,-pick,drop=FALSE]/fn.rho[i]  - uPs[,-pick,drop=FALSE]/denom[,i]))
        duPs <- cbind(dfn.rho[i] * (0 - uPs[,pick] / denom[,i]),
                     dfn.rho[i] * ((uPs[,-pick,drop=FALSE]/fn.rho[i] - uPs[,-pick,drop=FALSE] / denom[,i])))
        tmp <- 0
        for(j in 1:ncat)
            tmp <- tmp + dat_Ps[,j] * ((duPs[,j]*NC - dNC*uPs[,j])/NC^2)
        dd[nfact + 1 + i] <- sum(tmp)
    }
    duPs <- matrix(0, nrow(Theta), ncat)
    for(i in 1:(nfact+1)){
        for(j in 1:ncat){
            tmp <- dfn.dT * ((ncat - j)*uPs[,j]/fn.dT - rowSums(uPs[,j]/denom))
            duPs[,j] <- d.ad[,i] * tmp
        }
        dNC <- rowSums(duPs)
        tmp <- 0
        for(j in 1:ncat)
            tmp <- tmp + dat_Ps[,j] * ((duPs[,j]*NC - dNC*uPs[,j])/NC^2)
        dd[i] <- sum(tmp)
    }
    dd
}

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'Luo2001', Theta = 'matrix'),
    definition = function(x, Theta, itemexp = FALSE){
        ret <- P.Lui2001(x@par, Theta=Theta, ncat=x@ncat, fn=x@fn)
        ret
    }
)

# complete-data derivative used in parameter estimation
# first and second derivatives of g(x) = log(fn(x)) for the Luo (2001) folding functions
Lui2001.dlogfn <- function(fn){
    same <- function(f) identical(fn, f, ignore.environment=TRUE, ignore.bytecode=TRUE,
                                  ignore.srcref=TRUE)
    if(same(P.Lui2001.alm)) return(list(d1=function(x) sign(x), d2=function(x) 0 * x))
    if(same(P.Lui2001.sslm)) return(list(d1=function(x) 2 * x, d2=function(x) 0 * x + 2))
    if(same(P.Lui2001.paralla)) return(list(d1=function(x) 2 / x, d2=function(x) -2 / x^2))
    if(same(P.Lui2001.hcm)) return(list(d1=function(x) tanh(x), d2=function(x) 1 - tanh(x)^2))
    stop('Unknown Luo (2001) folding function', call.=FALSE)
}

# The Luo (2001) item is divide-by-total: the common denominator prod_i
# (fn(rho_i) + fn(dT)) cancels, leaving P_k proportional to exp(z_k) with
# z_k = sum_{i<k} log fn(rho_i) + (C + 1 - k) log fn(dT), dT = a'theta + d, rho = exp(par)
derivs.Luo2001 <- function(x, Theta, hess = FALSE, theta = TRUE){
    nfact <- ncol(Theta)
    ncat <- x@ncat
    C <- ncat - 1L
    npar <- length(x@par)
    N <- nrow(Theta)
    g <- Lui2001.dlogfn(x@fn)
    a <- x@par[seq_len(nfact)]
    dT <- as.vector(Theta %*% a + x@par[nfact + 1L])
    rho <- exp(x@par[nfact + 1L + seq_len(C)])
    wk <- C + 1L - seq_len(ncat)
    g1 <- g$d1(dT)
    g2 <- g$d2(dT)
    X <- cbind(Theta, 1)
    Z1 <- array(0, c(N, ncat, npar))
    for(p in seq_len(nfact + 1L))
        Z1[,,p] <- outer(g1 * X[,p], wk)
    rg1 <- g$d1(rho) * rho
    for(i in seq_len(C))
        Z1[,,nfact + 1L + i] <- matrix(rg1[i] * (i < seq_len(ncat)), N, ncat, byrow=TRUE)
    Z2 <- NULL
    if(hess){
        Z2 <- array(0, c(N, ncat, npar, npar))
        for(p in seq_len(nfact + 1L))
            for(q in p:(nfact + 1L))
                Z2[,,p,q] <- Z2[,,q,p] <- outer(g2 * X[,p] * X[,q], wk)
        rg2 <- g$d2(rho) * rho^2 + rg1
        for(i in seq_len(C)){
            ii <- nfact + 1L + i
            Z2[,,ii,ii] <- matrix(rg2[i] * (i < seq_len(ncat)), N, ncat, byrow=TRUE)
        }
    }
    # P_k = exp(z_k) / sum_j exp(z_j); same values as P.Lui2001(), computed directly
    lrho <- log(x@fn(rho))
    z <- matrix(c(0, cumsum(lrho)), N, ncat, byrow=TRUE) + outer(log(x@fn(dT)), wk)
    z <- z - z[cbind(seq_len(N), max.col(z, ties.method='first'))]
    P <- exp(z) / rowSums(exp(z))
    ret <- dbt_derivs(P, Z1, Z2, hess=hess)
    ret$P <- P
    if(!theta) return(ret)
    dT1 <- d2T <- array(0, c(N, ncat, nfact))
    for(f in seq_len(nfact)){
        tt <- dbt_derivs(P, array(outer(g1 * a[f], wk), c(N, ncat, 1L)),
                         array(outer(g2 * a[f]^2, wk), c(N, ncat, 1L, 1L)), hess=TRUE)
        dT1[,,f] <- tt$dp1
        d2T[,,f] <- tt$dp2
    }
    ret$dTheta <- dT1
    ret$d2Theta <- d2T
    ret
}

setMethod(
    f = "Deriv",
    signature = signature(x = 'Luo2001', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(!any(x@est))
            return(list(grad=numeric(length(x@par)),
                        hess=matrix(0, length(x@par), length(x@par))))
        dd <- derivs.Luo2001(x, Theta, hess=estHess, theta=FALSE)
        Deriv_from_dp(x, Theta, dp1=dd$dp1, dp2=dd$dp2, estHess=estHess, P=dd$P)
    }
)

# derivative of the model wft to the Theta values (done numerically here)
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'Luo2001', Theta = 'matrix'),
    definition = function(x, Theta){
        dd <- derivs.Luo2001(x, Theta)
        DerivTheta_from_arrays(dd$dTheta, dd$d2Theta)
    }
)

# derivative of the probability trace line function wrt Theta (done numerically here)
setMethod(
    f = "dP",
    signature = signature(x = 'Luo2001', Theta = 'matrix'),
    definition = function(x, Theta){
        dP_from_dp1(derivs.Luo2001(x, Theta, theta=FALSE)$dp1)
    }
)

# ----------------------------------------------------------------
# Binomial trials models (Spray, 1990). Item responses are the number of successes,
# x = 0, ..., n, in n independent attempts, each with success probability p(theta):
#   P(x = k | theta) = choose(n, k) * p^k * (1 - p)^(n - k)
# For 'btm' the success probability is logistic, logit(p) = a' theta + d, while for
# 'btmspline' logit(p) is a spline function of (unidimensional) theta, as for 'spline' items.
# Both are exponential-family items with natural parameter eta = logit(p), so with
# design row X (dz/dpar) the complete-data derivatives are
#   dLL/dpar = sum_q X_q (s_q - N_q n p_q),  d2LL/dpar2 = -sum_q N_q n p_q (1 - p_q) X_q X_q'
# where s_q and N_q are the expected sum of successes and number of examinees at node q

# trace lines given eta (logit of the success probability) and n = ncat - 1
P.btm_eta <- function(eta, ncat){
    n <- ncat - 1L
    k <- 0L:n
    lP <- outer(-n * log1p(exp(-abs(eta))) - n * pmax(eta, 0), rep(1, ncat)) +
        outer(eta, k) + matrix(lchoose(n, k), length(eta), ncat, byrow=TRUE)
    # k * eta - n * log(1 + exp(eta)), written to avoid overflow
    P <- exp(lP)
    P[P < 1e-50] <- 1e-50
    P
}

# derivative of the complete-data log-likelihood given eta and its design matrix X
btm_Deriv_eta <- function(eta, X, dat, est, estHess){
    ncat <- ncol(dat)
    n <- ncat - 1L
    p <- plogis(eta)
    Nq <- rowSums(dat)
    sq <- as.vector(dat %*% (0L:n))
    grad <- as.vector(crossprod(X, sq - Nq * n * p))
    grad[!est] <- 0
    hess <- matrix(0, ncol(X), ncol(X))
    if(estHess && any(est))
        hess[est, est] <- -crossprod(X[, est, drop=FALSE] * (Nq * n * p * (1 - p)),
                                     X[, est, drop=FALSE])
    list(grad=grad, hess=hess)
}

# list(grad, hess) of P_k wrt theta given eta, deta/dtheta (N x nfact), and the diagonal
# second derivatives d2eta/dtheta2 (N x nfact)
btm_DerivTheta_eta <- function(eta, deta, d2eta, ncat){
    n <- ncat - 1L
    P <- P.btm_eta(eta, ncat)
    p <- plogis(eta)
    dev <- outer(-n * p, rep(1, ncat)) + matrix(0L:n, length(eta), ncat, byrow=TRUE)
    grad <- hess <- vector('list', ncat)
    for(k in seq_len(ncat)){
        g1 <- P[,k] * dev[,k]
        g2 <- P[,k] * (dev[,k]^2 - n * p * (1 - p))
        grad[[k]] <- g1 * deta
        hess[[k]] <- g2 * deta^2 + g1 * d2eta
    }
    list(grad=grad, hess=hess)
}

# ----------------------------------------------------------------

setClass("btm", contains = 'AllItemsClass')

setMethod(
    f = "print",
    signature = signature(x = 'btm'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'btm'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'btm'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'btm'),
    definition = function(x){
        x@par[length(x@par)]
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'btm'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=-.2, sdlog=.5), rnorm(1L))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'btm'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

btm_eta <- function(x, Theta){
    as.vector(Theta %*% x@par[seq_len(ncol(Theta))]) + x@par[ncol(Theta) + 1L]
}

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'btm', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        P.btm_eta(btm_eta(x, Theta) + ot, x@ncat)
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'btm', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        ret <- btm_Deriv_eta(btm_eta(x, Theta) + offterm, X=cbind(Theta, 1),
                             dat=x@dat, est=x@est, estHess=estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'btm', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        N <- nrow(Theta)
        btm_DerivTheta_eta(btm_eta(x, Theta), deta=matrix(a, N, length(a), byrow=TRUE),
                           d2eta=matrix(0, N, length(a)), ncat=x@ncat)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'btm', Theta = 'matrix'),
    definition = function(x, Theta){
        # expected score is n * p
        p <- plogis(btm_eta(x, Theta))
        unname((x@ncat - 1L) * p * (1 - p) * cbind(Theta, 1))
    }
)

# ----------------------------------------------------------------
# spline version; inherits the basis machinery (stype, sargs, Theta_prime) of 'spline'

setClass("btmspline", contains = 'spline')

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'btmspline'),
    definition = function(x){
        x@par
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'btmspline'),
    definition = function(x){
        par <- rnorm(length(x@par))
        if(x@stype == 'iSpline') par[-1L] <- abs(par[-1L])
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'btmspline'),
    definition = function(x){
        stop('btmspline null should not be run', call.=FALSE)
    }
)

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'btmspline', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        P.btm_eta(as.vector(x@Theta_prime %*% x@par), x@ncat)
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'btmspline', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        ret <- btm_Deriv_eta(as.vector(x@Theta_prime %*% x@par), X=x@Theta_prime,
                             dat=x@dat, est=x@est, estHess=estHess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'btmspline', Theta = 'matrix'),
    definition = function(x, Theta){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        bd <- spline_basis_derivs(x, Theta)
        btm_DerivTheta_eta(as.vector(x@Theta_prime %*% x@par),
                           deta=bd$d1 %*% x@par, d2eta=bd$d2 %*% x@par, ncat=x@ncat)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'btmspline', Theta = 'matrix'),
    definition = function(x, Theta){
        x <- loadSplineParsItem_ifneeded(x, Theta)
        p <- plogis(as.vector(x@Theta_prime %*% x@par))
        (x@ncat - 1L) * p * (1 - p) * matrix(x@Theta_prime, nrow(x@Theta_prime))
    }
)

# starting intercept on the logit scale from the mean proportion of successes
btm_start_intercept <- function(fulldata, itemloc, i){
    cols <- itemloc[i]:(itemloc[i+1L] - 1L)
    n <- length(cols) - 1L
    X <- fulldata[, cols, drop=FALSE]
    resp <- rowSums(X) > 0
    phat <- sum(colSums(X[resp, , drop=FALSE]) * (0L:n)) / (sum(resp) * n)
    qlogis(min(max(phat, .01), .99))
}

# construct a 'btmspline' item (basis set-up follows the 'spline' itemtype)
btmspline_item <- function(spline_args, itemname, K, nfact, nfixedeffects, fixed.design, d){
    stype <- 'bs'
    intercept <- TRUE
    df <- knots <- NULL
    degree <- 3
    if(any(names(spline_args) == itemname)){
        sargs <- spline_args[[which(names(spline_args) == itemname)]]
        if(!is.null(sargs$fun)) stype <- sargs$fun
        if(!is.null(sargs$intercept)) intercept <- sargs$intercept
        if(!is.null(sargs$df)) df <- sargs$df
        if(!is.null(sargs$knots)) knots <- sargs$knots
        if(!is.null(sargs$degree)) degree <- sargs$degree
    }
    sargs <- list(stype=stype, intercept=intercept, df=df, knots=knots, degree=degree)
    B <- if(stype == 'bs'){
        splines::bs(c(-2,2), df=df, knots=knots, degree=degree, intercept=intercept)
    } else if(stype == 'ns'){
        splines::ns(c(-2,2), df=df, knots=knots, intercept=intercept)
    } else if(stype == 'iSpline'){
        cbind(1, splines2::iSpline(c(-2,2), df=df, knots=knots, degree=degree, intercept=FALSE))
    } else stop('splines function not supported', call.=FALSE)
    m <- ncol(B)
    # increasing logit around the observed proportion of successes
    p <- if(stype == 'iSpline') c(d - .5, rep(1 / (m - 1L), m - 1L))
    else if(intercept) d + seq(-1, 1, length.out=m) else seq(-1, 1, length.out=m)
    est <- rep(TRUE, m)
    names(est) <- paste0('s', 1L:m)
    new('btmspline', par=p,
        parnames=names(est),
        est=est,
        nfact=nfact,
        ncat=K,
        stype=stype,
        item.Q=matrix(1, 1L, m),
        Theta_prime=matrix(0),
        sargs=sargs,
        nfixedeffects=nfixedeffects,
        any.prior=FALSE,
        itemclass=9L,
        prior.type=rep(0L, m),
        fixed.design=fixed.design,
        lbound=if(stype == 'iSpline') c(-Inf, rep(0.0001, m-1L)) else rep(-Inf, m),
        ubound=rep(Inf, m),
        prior_1=rep(NaN, m),
        prior_2=rep(NaN, m))
}



# ----------------------------------------------------------------

# experimental itemtype (used as a template to create custom IRT models). Edit this if you want
#  to experiment with your own customized IRT models

setClass("experimental", contains = 'AllItemsClass',
         representation = representation())

setMethod(
    f = "print",
    signature = signature(x = 'experimental'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'experimental'),
    definition = function(object){
        print(object)
    }
)

#extract the slopes (should be a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'experimental'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

#extract the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'experimental'),
    definition = function(x){
        x@par[length(x@par)] #intercepts
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'experimental'),
    definition = function(x){
        par <- c(rlnorm(1, .2, .2), rnorm(1))
        x@par[x@est] <- par[x@est]
        x
    }
)

# how to set the null model to compute statistics like CFI and TLI (usually just fixing slopes to 0)
setMethod(
    f = "set_null_model",
    signature = signature(x = 'experimental'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'experimental', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- x@par[1L]
        b <- x@par[2L]
        p <- exp(a * (Theta - b)) / (1 + exp(a * (Theta - b)))
        p <- ifelse(p < 1e-10, 1e-10, p) #numerical constraints to avoid log() problems
        p <- ifelse(p > 1 - 1e-10, 1 - 1e-10, p)
        P <- cbind(1-p, p)
        return(P)
    }
)

# complete-data derivative used in parameter estimation (here it is done numerically)
setMethod(
    f = "Deriv",
    signature = signature(x = 'experimental', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        grad <- rep(0, length(x@par))
        hess <- matrix(0, length(x@par), length(x@par))
        if(any(x@est)){
            grad[x@est] <- numerical_deriv(x@par[x@est], EML, obj=x, Theta=Theta)
            if(estHess){
                hess[x@est, x@est] <- numerical_deriv(x@par[x@est], EML, obj=x,
                                                            Theta=Theta, gradient=FALSE)
            }
        }
        return(list(grad=grad, hess=hess)) #TODO replace with analytic derivatives
    }
)

# derivative of the model wft to the Theta values (done numerically here)
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'experimental', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_DerivTheta(x, Theta) #replace with analytical derivatives
    }
)

# derivative of the probability trace line function wrt Theta (done numerically here)
setMethod(
    f = "dP",
    signature = signature(x = 'experimental', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_dP(x, Theta) #replace with analytical derivatives
    }
)

# defines how the item should be initiallized with the S4 function new()
#   before the parameter estimates are updated
#   (set starting values, lower/upper bounds, logicals indicating estimation, etc)
setMethod("initialize",
          'experimental',
          function(.Object, nfact, ncat){
              stopifnot(nfact == 1L)
              stopifnot(ncat == 2L)
              .Object@par <- c(a=1, b=0)
              .Object@est <- c(TRUE, TRUE)
              .Object@parnames <- names(.Object@par)
              .Object@lbound <- rep(-Inf, 2L)
              .Object@ubound <- rep(Inf, 2L)
              .Object
          }
)
