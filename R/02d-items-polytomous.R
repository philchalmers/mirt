# Item classes for polytomous responses (two or more categories)

# ----------------------------------------------------------------

setClass("graded", contains = 'AllItemsClass')

define_itemtype('graded', itemclass=2L, compiled=c('trace', 'deriv'), ordinal=TRUE,
                fixed_effects=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'graded'),
    definition = function(x, item){
        par <- c(item$slopes, item$intercepts)
        names(par) <- c(slope_names(item$nfact), paste0('d', seq_len(item$K - 1L)))
        set_pars(x, par=par, est=c(item$est_slopes, rep(TRUE, item$K - 1L)))
    }
)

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

define_itemtype('gpcm', itemclass=3L, compiled=c('trace', 'deriv'), intercepts='adjacent',
                ordinal=TRUE, fixed_effects=TRUE)

# partial credit model when there are more than two categories
define_itemtype('Rasch', class=c('dich', 'gpcm'), itemclass=c(1L, 3L),
                compiled=c('trace', 'deriv'), intercepts='adjacent', free_variance=TRUE,
                ordinal=TRUE, fixed_effects=TRUE, fixed_slopes=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'gpcm'),
    definition = function(x, item){
        K <- item$K
        nfact <- item$nfact
        x@mat <- length(item$gpcm_mat) > 0L
        ak <- if(x@mat) as.vector(item$gpcm_mat) else 0:(K - 1L)
        names(ak) <- if(x@mat)
            outer(paste0('ak', 0L:(K - 1L)), paste0('_', seq_len(nfact)), FUN=paste0)
            else paste0('ak', 0L:(K - 1L))
        slopes <- item$slopes
        est_slopes <- item$est_slopes
        if(item$fixed_slopes){
            slopes <- as.numeric(slopes != 0)
            est_slopes <- rep(FALSE, nfact)
            ak[1L] <- 0
        }
        par <- c(slopes, ak, 0, item$intercepts)
        names(par) <- c(slope_names(nfact), names(ak), paste0('d', 0L:(K - 1L)))
        set_pars(x, par=par, est=c(est_slopes, rep(FALSE, length(ak)), FALSE, rep(TRUE, K - 1L)))
    }
)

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
        # one column of scores per factor (the same column is repeated without gpcm_mats)
        ak <- matrix(x@par[(x@nfact + 1L):(length(x@par) - x@ncat)], x@ncat, x@nfact)
        P <- P.gpcm(x@par, Theta=Theta, mat=x@mat)
        Num <- P.gpcm(x@par, Theta=Theta, mat=x@mat, returnNum = TRUE)
        Den <- rowSums(Num)
        grad <- hess <- vector('list', x@ncat)
        for(i in seq_len(x@ncat))
            grad[[i]] <- hess[[i]] <- matrix(0, nrow(Theta), x@nfact)
        for(j in seq_len(x@nfact)){
            for(i in seq_len(x@ncat)){
                grad[[i]][ ,j] <- ak[i,j] * a[j] * P[ ,i] - P[ ,i] * (Num %*% (ak[,j] * a[j])) / Den
                hess[[i]][ ,j] <- ak[i,j]^2 * a[j]^2 * P[ ,i] -
                    2 * ak[i,j] * a[j] * P[,i] * (Num %*% (ak[,j] * a[j])) / Den +
                    2 * P[,i] * ((Num %*% (ak[,j] * a[j])) / Den)^2 -
                    P[,i] * ((Num %*% (ak[,j]^2 * a[j]^2)) / Den)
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
            dp[,length(x@par) - ncat + j] <- e[j] * P[,j] - e[j] * P[,j]^2 -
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

define_itemtype('nominal', itemclass=4L, compiled=c('trace', 'deriv'), intercepts='adjacent',
                fixed_effects=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'nominal'),
    definition = function(x, item){
        K <- item$K
        x@mat <- FALSE
        par <- c(item$slopes, 0, rep(.5, K - 2L), K - 1, rep(0, K))
        names(par) <- c(slope_names(item$nfact), paste0('ak', 0L:(K - 1L)), paste0('d', 0L:(K - 1L)))
        set_pars(x, par=par, est=c(item$est_slopes, FALSE, rep(TRUE, K - 2L), FALSE, FALSE,
                                   rep(TRUE, K - 1L)))
    }
)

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
                    e[j]*P[,j]*rowSums(Theta[,i] * aknum) / den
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

define_itemtype('mcm', key='optional')

setMethod(
    f = "InitItem",
    signature = signature(x = 'mcm'),
    definition = function(x, item){
        # DK category (h = 0) is the baseline; the keyed option's ak is fixed to K
        # to set the scale of the slopes
        K <- item$K
        test <- item$test
        par <- mcm_startvalues(fulldata=test$fulldata, itemloc=test$itemloc, i=item$i, K=test$K,
                               key=test$key, itemtype=test$itemtype, lambdas=item$slopes)
        names(par) <- c(slope_names(item$nfact), paste0('ak', 0L:K), paste0('d', 0L:K),
                        paste0('t', 1L:K))
        est <- c(item$est_slopes, FALSE, rep(TRUE, K), FALSE, rep(TRUE, K), FALSE, rep(TRUE, K - 1L))
        est[item$nfact + 1L + item$key] <- FALSE
        set_pars(x, par=par, est=est)
    }
)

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

setClass("PCgraded", contains = 'AllItemsClass',
         representation = representation(cpow='integer',
                                         fixed.ind='integer',
                                         factor.ind='integer'))

define_itemtype('PCgraded', ordinal=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'PCgraded'),
    definition = function(x, item){
        K <- item$K
        nfact <- item$nfact
        # intercepts for each factor, where only those of the factors that are used are estimated
        par <- c(item$slopes, outer(item$intercepts, as.numeric(item$slopes != 0)))
        nms <- c('d1', if(K > 2L) paste0('log.d', 2L:(K - 1L)))
        names(par) <- c(slope_names(nfact), outer(nms, paste0('_', seq_len(nfact)), FUN=paste0))
        set_pars(x, par=par, est=c(item$est_slopes, rep(item$est_slopes, each=K - 1L)))
    }
)

setMethod(
    f = "AddFixedEffects",
    signature = signature(x = 'PCgraded'),
    definition = function(x, item){
        x <- callNextMethod()
        set_components(x, item)
    }
)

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

define_itemtype('2PLNRM', class='nestlogit', itemclass=8L, compiled='trace', min_ncat=3L,
                key='required', intercepts='keyed', fixed_effects=TRUE)

define_itemtype('3PLNRM', class='nestlogit', itemclass=8L, compiled='trace', min_ncat=3L,
                key='required', intercepts='keyed', fixed_effects=TRUE, free_g=TRUE,
                null_itemtype='2PLNRM')

define_itemtype('3PLuNRM', class='nestlogit', itemclass=8L, compiled='trace', min_ncat=3L,
                key='required', intercepts='keyed', fixed_effects=TRUE, free_u=TRUE,
                null_itemtype='2PLNRM')

define_itemtype('4PLNRM', class='nestlogit', itemclass=8L, compiled='trace', min_ncat=3L,
                key='required', intercepts='keyed', fixed_effects=TRUE, free_g=TRUE,
                free_u=TRUE, null_itemtype='2PLNRM')

setMethod(
    f = "InitItem",
    signature = signature(x = 'nestlogit'),
    definition = function(x, item){
        K <- item$K
        x@correctcat <- item$key
        pars <- dich_pars(item)
        par <- c(pars$par, 0, rep(.5, K - 2L), rep(0, K - 1L))
        names(par) <- c(names(pars$par), paste0('ak', 0L:(K - 2L)), paste0('d', 0L:(K - 2L)))
        set_pars(x, par=par, est=c(pars$est, FALSE, rep(TRUE, K - 2L), FALSE, rep(TRUE, K - 2L)))
    }
)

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

setClass("lca", contains = 'AllItemsClass',
         representation = representation(score='numeric',
                                         item.Q='matrix'))

define_itemtype('lca', itemclass=10L, compiled=c('trace', 'deriv'))

setMethod(
    f = "InitItem",
    signature = signature(x = 'lca'),
    definition = function(x, item){
        x@item.Q <- item$item.Q
        ncls <- length(item$est_slopes)
        par <- rep(seq(-1 - log(ncls), 1 + log(ncls), length.out=ncls), item$K - 1L)
        names(par) <- slope_names(length(par))
        est <- if(item$K == 2L) item$est_slopes else rep(TRUE, length(par))
        par[!est] <- 0
        set_pars(x, par=par, est=est)
    }
)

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

# spline settings of an item (spline_args input), and the number of basis functions
spline_settings <- function(args, stype = NULL){
    value <- function(x, default) if(is.null(x)) default else x
    ret <- list(stype=if(is.null(stype)) value(args$fun, 'bs') else stype,
                intercept=value(args$intercept, TRUE), df=args$df, knots=args$knots,
                degree=value(args$degree, 3))
    x <- c(-2, 2)
    basis <- switch(ret$stype,
        bs=splines::bs(x, df=ret$df, knots=ret$knots, degree=ret$degree, intercept=ret$intercept),
        ns=splines::ns(x, df=ret$df, knots=ret$knots, intercept=ret$intercept),
        iSpline=cbind(1, splines2::iSpline(x, df=ret$df, knots=ret$knots, degree=ret$degree,
                                           intercept=FALSE)),
        stop('splines function not supported', call.=FALSE))
    list(sargs=ret, nbasis=ncol(basis))
}

define_itemtype('spline', itemclass=14L, ncat=2L, ordinal=TRUE, spline=TRUE, null_itemtype='2PL')

define_itemtype('monospline', class='spline', itemclass=14L, ncat=2L, ordinal=TRUE, spline=TRUE,
                null_itemtype='2PL')

setMethod(
    f = "InitItem",
    signature = signature(x = 'spline'),
    definition = function(x, item){
        settings <- spline_settings(item$spline_args,
                                    stype=if(item$itemtype == 'monospline') 'iSpline')
        item.Q <- matrix(1, item$K, settings$nbasis)
        item.Q[1L, ] <- 0
        set_spline(x, par=rep(1, settings$nbasis), item.Q=item.Q, settings=settings)
    }
)

# for the classes spline and btmspline. The basis (Theta_prime) is computed when the quadrature
# grid is known, by loadSplineParsItem()
set_spline <- function(x, par, item.Q, settings){
    np <- length(par)
    x@stype <- settings$sargs$stype
    x@sargs <- settings$sargs
    x@item.Q <- item.Q
    x@Theta_prime <- matrix(0)
    est <- rep(TRUE, np)
    names(est) <- paste0('s', seq_len(np))
    set_pars(x, par=par, est=est,
             lbound=if(x@stype == 'iSpline') c(-Inf, rep(0.0001, np - 1L)) else -Inf)
}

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

# starting values for all of the items, from a detrended correspondence analysis
ggum_start_values <- function(test){
    K <- test$K
    nfact <- test$nfact
    dca <- try(vegan::decorana(test$fulldata), TRUE)
    if(is(dca, 'try-error') || nfact > 4)
        return(lapply(K, function(k) c(rep(1, nfact), numeric(nfact), seq(3, -3, length.out=k-1))))
    dca.mat <- as.matrix(as.data.frame(vegan::scores(dca, display='species'))[, 1:nfact])
    lapply(seq_along(K), function(i){
        delta <- dca.mat[i, ]
        dist <- sqrt(sum(delta^2))
        tau <- 1.002 + .449*dist - .093*K[i] +
            (.921 + .058*dist - .129*K[i]) * (K[i] - seq_len(K[i] - 1L))
        unname(c(rep(1, nfact), delta, tau))
    })
}

define_itemtype('ggum', itemclass=11L, compiled=c('trace', 'deriv'), ordinal=TRUE,
                setup=ggum_start_values)

setMethod(
    f = "InitItem",
    signature = signature(x = 'ggum'),
    definition = function(x, item){
        nfact <- item$nfact
        par <- item$setup[[item$i]]
        par[!item$est_slopes] <- 0
        names(par) <- c(slope_names(nfact), paste0('b', seq_len(nfact)),
                        paste0('t', seq_len(item$K - 1L)))
        set_pars(x, par=par, est=c(item$est_slopes, item$est_slopes, rep(TRUE, item$K - 1L)),
                 lbound=c(rep(1e-4, nfact), rep(-Inf, length(par) - nfact)))
    }
)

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

# itemtype='grsmIRT', 1-dim graded rating scale
# slope, thresholds and 1 location parameters
# ExtractZetas, GenRandomPar, ProbTrace, initialize MODIFIED


setClass("grsmIRT", contains = 'AllItemsClass',
         representation = representation())

# 'grsm' is replaced by 'grsmIRT' in ESTIMATION()
define_itemtype(c('grsm', 'grsmIRT'), class='grsmIRT', unidimensional=TRUE, ordinal=TRUE,
                null_itemtype=NA)

setMethod(
    f = "InitItem",
    signature = signature(x = 'grsmIRT'),
    definition = function(x, item){
        K <- item$K
        par <- c(1, seq(1, -1, length.out=K - 1L), 0)
        names(par) <- c('a1', paste0('b', seq_len(K - 1L)), 'c')
        set_pars(x, par=par, est=rep(TRUE, K + 1L))
    }
)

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

# ----------------------------------------------------------------

setClass("gpcmIRT", contains = 'AllItemsClass',
         representation = representation())

define_itemtype('gpcmIRT', itemclass=6L, compiled=c('trace', 'deriv'), unidimensional=TRUE,
                ordinal=TRUE, fixed_effects='itemdesign', itemdesign_poly=TRUE)

define_itemtype('rsm', class='gpcmIRT', itemclass=6L, compiled=c('trace', 'deriv'),
                unidimensional=TRUE, ordinal=TRUE, free_variance=TRUE, fixed_slopes=TRUE,
                null_itemtype='gpcm', fixed_effects='itemdesign', itemdesign_poly=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x, item){
        nb <- item$K - 1L
        if(item$fixed_slopes){ # rsm
            par <- c(1, seq(-2, 2, length.out=nb), 0)
            est <- c(FALSE, rep(TRUE, nb), TRUE)
        } else {
            par <- c(item$slopes, -item$intercepts, 0)
            est <- c(item$est_slopes, rep(TRUE, nb), FALSE)
        }
        names(par) <- c('a1', paste0('b', seq_len(nb)), 'c')
        set_pars(x, par=par, est=est)
    }
)

# With the itemdesign input every item uses the deviations of the b values from their mean (see
# P_gpcmIRT() in traceLinePts.cpp), so that the predictors (or c, for items that are not in the
# design) explain the location of the item. The first b is fixed to 0 for identification
setMethod(
    f = "AddFixedEffects",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x, item){
        if(item$nfixedeffects > 0L){
            nb <- x@ncat - 1L
            b <- x@par[1L + seq_len(nb)]
            predicted <- any(item$est_fixed)
            x@par[1L + seq_len(nb)] <- b - b[1L]
            x@est[2L] <- FALSE
            x@par[nb + 2L] <- if(predicted) 0 else -x@par[1L] * mean(b)
            x@est[nb + 2L] <- !predicted
        }
        callNextMethod()
    }
)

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
        x@par[-c(seq_len(x@nfact), length(x@par))]
    }
)

# generating random starting values (only called when, e.g., mirt(..., GenRandomPars = TRUE))
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'gpcmIRT'),
    definition = function(x){
        par <- c(rnorm(x@nfixedeffects), rlnorm(1,0,1),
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
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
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
        P <- probtrace(x, Theta)
        nfact <- ncol(Theta)
        grad <- hess <- rep(list(matrix(0, nrow(Theta), nfact)), x@ncat)
        for (j in seq_len(nfact)) {
            zp <- x@par[j] * (0:(x@ncat - 1L))
            m1 <- as.numeric(P %*% zp)
            m2 <- as.numeric(P %*% (zp^2))
            varz <- m2 - m1^2
            for (i in seq_len(x@ncat)) {
                g <- zp[i] - m1
                grad[[i]][, j] <- P[, i] * g
                hess[[i]][, j] <- P[, i] * (g^2 - varz)
            }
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
        nfact <- ncol(Theta)
        nfixed <- nfact - 1L
        a <- x@par[nfact]
        b <- x@par[nfact + seq_len(ncat - 1L)]
        if(nfixed) b <- b - mean(b)
        th <- Theta[,nfact]
        N <- length(th)
        ks <- 0L:(ncat - 1L)
        bsum <- c(0, cumsum(b))
        Z1 <- array(0, c(N, ncat, npar))
        for(l in seq_len(nfixed)) Z1[,,l] <- outer(Theta[,l], ks)
        Z1[,,nfact] <- outer(th, ks) - matrix(bsum, N, ncat, byrow=TRUE)
        for(l in seq_along(b))
            Z1[,,l+nfact] <- matrix(-a * ((ks >= l) - if(nfixed) ks / length(b) else 0),
                                    N, ncat, byrow=TRUE)
        Z1[,,npar] <- matrix(ks, N, ncat, byrow=TRUE)
        P <- ProbTrace(x, Theta)
        dP_from_dp1(dbt_derivs(P, Z1)$dp1)
    }
)

# ----------------------------------------------------------------

setClass("monopoly", contains = 'AllItemsClass',
         representation = representation(k='integer'))

define_itemtype('monopoly', itemclass=12L, compiled=c('trace', 'deriv'), unidimensional=TRUE,
                ordinal=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'monopoly'),
    definition = function(x, item){
        K <- item$K
        k <- item$monopoly.k
        x@k <- as.integer(k)
        par <- c(suppressWarnings(log(item$slopes)), item$intercepts, rep(0, k * 2))
        if(!is.finite(par[1L])) par[1L] <- -4
        names(par) <- c('omega', paste0('xi', seq_len(K - 1L)),
                        paste0(c('alpha', 'tau'), 1L:(k * 2)))
        set_pars(x, par=par, est=c(item$est_slopes, rep(TRUE, K - 1L + k * 2)))
    }
)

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

define_itemtype('sequential', ordinal=TRUE, fixed_effects='itemdesign',
                item_args=function(args, itemname) sequential_args(args, itemname))

define_itemtype('Tutz', class='sequential', ordinal=TRUE, free_variance=TRUE, fixed_slopes=TRUE,
                fixed_effects='itemdesign',
                item_args=function(args, itemname) sequential_args(args, itemname))

# different slopes for each step
define_itemtype('gsequential', ordinal=TRUE, fixed_effects='itemdesign',
                item_args=function(args, itemname) sequential_args(args, itemname))

setMethod(
    f = "InitItem",
    signature = signature(x = 'sequential'),
    definition = function(x, item){
        nb <- item$K - 1L
        nfact <- item$nfact
        by_step <- is(x, 'gsequential')
        steps <- if(by_step) nb else 1L
        x@link <- item$args$link
        x@direction <- item$args$direction
        d <- item$intercepts
        if(x@link != 'logit' || x@direction != 'forward'){
            cols <- item$test$itemloc[item$i] + 0L:nb
            d <- seq_start_intercepts(colSums(item$test$fulldata[, cols, drop=FALSE]),
                                      link=x@link, direction=x@direction, a=item$slopes)
        }
        par <- c(rep(item$slopes, steps), d)
        est <- c(rep(item$est_slopes, steps), rep(TRUE, nb))
        names(par) <- c(if(by_step) outer(slope_names(nfact), seq_len(nb), FUN=paste, sep='_')
                            else slope_names(nfact),
                        paste0('d', seq_len(nb)))
        if(item$fixed_slopes){
            par[1L] <- 1
            est[1L] <- FALSE
        }
        set_pars(x, par=par, est=est)
    }
)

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

setClass("ull", contains = 'AllItemsClass',
         representation = representation())

define_itemtype('ULL', class='ull', unidimensional=TRUE, ordinal=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'ull'),
    definition = function(x, item){
        par <- c(item$slopes, item$intercepts)
        names(par) <- c('eta1', paste0('log_lambda', seq_len(item$K - 1L)))
        set_pars(x, par=par, est=c(item$est_slopes, rep(TRUE, item$K - 1L)))
    }
)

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

# The generalized versions, with estimated slopes, start with g (e.g., 'galm')
for(itemtype in Luo2001Set())
    define_itemtype(itemtype, class='Luo2001', itemclass=13L, null_itemtype=NA,
                    fixed_effects='mixedmirt', fixed_slopes=!startsWith(itemtype, 'g'))
rm(itemtype)

setMethod(
    f = "InitItem",
    signature = signature(x = 'Luo2001'),
    definition = function(x, item){
        K <- item$K
        nfact <- item$nfact
        fold <- sub('^g', '', item$itemtype)
        x@fn <- pick.Lui2001.fn(fold)
        x@dfn <- pick.Lui2001.dfn(fold)
        par <- c(rep(1, nfact), 1/2, seq(-1, 1, length.out=K - 1L))
        par[!item$est_slopes] <- 0
        names(par) <- c(slope_names(nfact), 'd', paste0('log_rho', seq_len(K - 1L)))
        set_pars(x, par=par, est=c(item$est_slopes & !item$fixed_slopes, rep(TRUE, K)),
                 lbound=c(rep(1e-4, nfact), rep(-Inf, K)))
    }
)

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
# spline version; inherits the basis machinery (stype, sargs, Theta_prime) of 'spline'

setClass("btmspline", contains = 'spline')

define_itemtype('btmspline', raw_counts=TRUE, spline=TRUE, unidimensional=TRUE,
                categories=btm_categories)

setMethod(
    f = "InitItem",
    signature = signature(x = 'btmspline'),
    definition = function(x, item){
        settings <- spline_settings(item$spline_args)
        m <- settings$nbasis
        # increasing logit around the observed proportion of successes
        d <- btm_start_intercept(item$test$fulldata, item$test$itemloc, item$i)
        par <- if(settings$sargs$stype == 'iSpline') c(d - .5, rep(1 / (m - 1L), m - 1L))
            else if(settings$sargs$intercept) d + seq(-1, 1, length.out=m)
            else seq(-1, 1, length.out=m)
        set_spline(x, par=par, item.Q=matrix(1, 1L, m), settings=settings)
    }
)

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

# ----------------------------------------------------------------
# Count data IRT models. Item responses are unbounded counts y = 0, 1, 2, ... with a
# log-linear mean, log(mu(theta)) = eta = a' theta + d, and
#   'poisson' : two-parameter Poisson counts model; 'rpcm' fixes the slopes to 1
#               (Rasch Poisson counts model, Rasch, 1960)
#   'negbin'  : negative binomial counts model (e.g., Hung, 2012), Var(y) = mu + alpha * mu^2,
#               with alpha >= 0 estimated (alpha = 0 is the Poisson model)
#   'cmp'     : mean-parameterized Conway-Maxwell-Poisson counts model (Huang, 2017;
#               Forthmann, Guhne, & Doebler, 2020; Beisemann, 2022), with dispersion
#               nu (nu < 1 over-, nu > 1 underdispersion) and log_nu = log(nu) estimated
#
# Categories: an item with ncat categories stores the counts 0, ..., m - 1 (m = ncat - 1)
# in the first m categories, where m - 1 is at least the largest observed count, and the last
# category holds the tail probability P(y >= m). By default m - 1 is the largest observed count,
# so the tail category is never observed during estimation and the likelihood uses the exact
# probability mass function, while the trace lines still sum to 1 for the post-estimation
# functions (expected scores, information, plots, etc).
#
# Each model provides, for k = 0, ..., m - 1, log P_k and the derivatives of log P_k wrt
# eta and the dispersion parameter tau (alpha for 'negbin', log(nu) for 'cmp'), named
# gE, gT, gEE, gET, gTT (each N x m). With design
# row X = (theta, 1) (deta/dpar) and expected counts r_qk the complete-data derivatives are
#   dLL/d(a,d) = sum_q X_q sum_k r_qk gE_qk,   dLL/dtau = sum_qk r_qk gT_qk
# and similarly for the Hessian blocks.

setClass("countIRT", contains = c('AllItemsClass', 'VIRTUAL'))
setClass("poisson", contains = 'countIRT')
setClass("negbin", contains = 'countIRT')
setClass("cmp", contains = 'countIRT')

# possible responses: the counts 0, ..., m - 1 (m - 1 = largest count) plus a final category for
# the (unobserved) tail probability P(y >= m)
count_categories <- function(x, ncat, args, itemname){
    if(any(x < 0 | x != round(x), na.rm=TRUE))
        stop('count itemtypes require non-negative integer counts', call.=FALSE)
    0L:as.integer(max(x + 1L, ncat - 1L, na.rm=TRUE))
}

define_itemtype('poisson', raw_counts=TRUE, count=TRUE, fixed_effects=TRUE,
                categories=count_categories)

define_itemtype('rpcm', class='poisson', raw_counts=TRUE, count=TRUE, fixed_effects=TRUE,
                free_variance=TRUE, fixed_slopes=TRUE, categories=count_categories)

define_itemtype('negbin', raw_counts=TRUE, count=TRUE, fixed_effects=TRUE,
                categories=count_categories)

define_itemtype('cmp', raw_counts=TRUE, count=TRUE, fixed_effects=TRUE,
                categories=count_categories)

setMethod(
    f = "InitItem",
    signature = signature(x = 'countIRT'),
    definition = function(x, item){
        pars <- count_start_values(item$itemtype, item$test$fulldata, item$test$itemloc, item$i,
                                   item$slopes, item$est_slopes)
        set_pars(x, par=pars$par, est=pars$est, lbound=pars$lbound)
    }
)

# number of dispersion parameters following the intercept
count_ndisp <- function(x) if(is(x, 'poisson')) 0L else 1L

count_eta <- function(x, Theta){
    nf <- ncol(Theta)
    as.vector(Theta %*% x@par[seq_len(nf)]) + x@par[nf + 1L]
}

# kernel for a given item: P (N x ncat) and, if derivs, derivative matrices (N x m)
count_kernel <- function(x, eta, derivs = FALSE){
    m <- x@ncat - 1L
    tau <- if(count_ndisp(x)) x@par[length(x@par)] else NULL
    ret <- if(is(x, 'poisson')) count_kernel_poisson(eta, m, derivs)
    else if(is(x, 'negbin')) count_kernel_negbin(eta, tau, m, derivs)
    else count_kernel_cmp(eta, tau, m, derivs)
    P <- cbind(exp(ret$lP), ret$tail)
    P[P < 1e-50] <- 1e-50
    ret$P <- P
    ret
}

count_kernel_poisson <- function(eta, m, derivs){
    eta <- pmin(eta, 600)
    lam <- exp(eta)
    k <- 0L:(m - 1L)
    N <- length(eta)
    kmat <- matrix(k, N, m, byrow=TRUE)
    lP <- outer(eta, k) - lam - matrix(lgamma(k + 1), N, m, byrow=TRUE)
    ret <- list(lP=lP, tail=ppois(m - 1L, lam, lower.tail=FALSE))
    if(derivs){
        ret$gE <- kmat - lam
        ret$gEE <- matrix(-lam, N, m)
        # derivatives of the tail probability, d/deta P(y >= m) = lambda P(y = m - 1)
        ret$tE <- exp(m * eta - lam - lgamma(m))
        ret$tEE <- ret$tE * (m - lam)
    }
    ret
}

# negative binomial with size phi = 1/alpha. Derivatives wrt alpha (rather than log(alpha))
# so that the Poisson model (alpha = 0) is a regular boundary point; with u = alpha * lambda,
# D = 1 + u, and f(u) = log(1 + u) - u/(1 + u),
#   dlogP/dalpha = phi^2 f(u) - k lambda/D + sum_{j<k} j/(1 + j alpha)
# which is evaluated by series expansions in u when u is small
count_kernel_negbin <- function(eta, alpha, m, derivs){
    eta <- pmin(eta, 600)
    lam <- exp(eta)
    k <- 0L:(m - 1L)
    N <- length(eta)
    pois <- alpha < 1e-12
    lP <- if(pois) outer(eta, k) - lam - matrix(lgamma(k + 1), N, m, byrow=TRUE)
        else {
            # same as dnbinom(log=TRUE), though much faster since only the sum over j < k of
            # log(1 + j alpha) depends on the category
            lD <- log1p(alpha * lam)
            outer(eta - lD, k) - lD / alpha +
                matrix(cumsum(c(0, log1p(k[-m] * alpha))) - lgamma(k + 1), N, m, byrow=TRUE)
        }
    tail <- if(pois) ppois(m - 1L, lam, lower.tail=FALSE)
        else pnbinom(m - 1L, size=1/alpha, mu=lam, lower.tail=FALSE)
    ret <- list(lP=lP, tail=tail)
    if(derivs){
        kmat <- matrix(k, N, m, byrow=TRUE)
        u <- alpha * lam
        D <- 1 + u
        S1 <- matrix(c(0, cumsum(k / (1 + k * alpha)))[seq_len(m)], N, m, byrow=TRUE)
        S2 <- matrix(c(0, cumsum(k^2 / (1 + k * alpha)^2))[seq_len(m)], N, m, byrow=TRUE)
        # phi^2 f(u) = lam^2 sum_{n>=2} (-1)^n (n-1)/n u^(n-2), and phi^3 h(u) with
        # h(u) = u^2/(1+u)^2 - 2 f(u) = lam^3 sum_{n>=3} (-1)^n (n-1)(n-2)/n u^(n-3)
        small <- u < .01
        F2 <- H3 <- numeric(N)
        if(any(small)){
            us <- u[small]
            n <- 2:10
            F2[small] <- lam[small]^2 * as.vector(outer(us, n - 2, '^') %*%
                                                      ((-1)^n * (n - 1) / n))
            n <- 3:11
            H3[small] <- lam[small]^3 * as.vector(outer(us, n - 3, '^') %*%
                                                      ((-1)^n * (n - 1) * (n - 2) / n))
        }
        if(any(!small)){
            ub <- u[!small]
            fu <- log1p(ub) - ub / (1 + ub)
            F2[!small] <- fu / alpha^2
            H3[!small] <- (ub^2 / (1 + ub)^2 - 2 * fu) / alpha^3
        }
        kml <- kmat - lam
        # tail derivatives: P(y >= m) = I_x(m, phi), x = lambda/(phi + lambda), dx/deta = x(1-x)
        ret$tE <- if(pois) exp(m * eta - lam - lgamma(m))
            else exp(m * log(u / D) - log1p(u) / alpha - lbeta(m, 1 / alpha))
        ret$tEE <- ret$tE * (m - lam) / D
        ret$gE <- kml / D
        ret$gEE <- -lam * (1 + alpha * kmat) / D^2
        ret$gET <- -kml * lam / D^2
        ret$gT <- F2 - kmat * lam / D + S1
        ret$gTT <- H3 + kmat * lam^2 / D^2 - S2
    }
    ret
}

# mean-parameterized CMP: P_k = lambda^k / (k!)^nu / Z, with log(lambda) = zeta solved such
# that E(y) = mu = exp(eta). With natural parameters (zeta, nu) for the statistics
# (y, t = -log y!) and cumulants of order 2 (V, k12, k22) and 3 (k111, k112, k122), the mean
# constraint gives zeta_eta = mu/V and zeta_tau = -nu k12/V, and implicit differentiation
# gives the second derivatives of zeta. Means larger than a cap (well beyond the observed
# counts, so of negligible posterior weight) are held at the cap
count_kernel_cmp <- function(eta, tau, m, derivs){
    nu <- exp(tau)
    N <- length(eta)
    mucap <- 20 * m + 100
    free <- eta < log(mucap)
    mu <- exp(pmin(eta, log(mucap)))
    # support 0, ..., M needed for each mean; rows are processed in blocks of similar M
    Mreq <- pmax(ceiling(mu + 12 * sqrt(mu / nu + 1) + 20), m + 20L)
    Mreq <- pmin(2^ceiling(log2(Mreq)), 65536)
    ret <- list(lP=matrix(0, N, m), tail=numeric(N))
    if(derivs){
        ret$gE <- ret$gT <- ret$gEE <- ret$gET <- ret$gTT <- matrix(0, N, m)
        ret$tE <- ret$tEE <- numeric(N)
    }
    for(M in unique(Mreq)){
        pick <- which(Mreq == M)
        tmp <- cmp_block(mu[pick], free[pick], nu, m, M, derivs)
        for(nm in names(tmp)){
            if(is.matrix(ret[[nm]])) ret[[nm]][pick, ] <- tmp[[nm]]
            else ret[[nm]][pick] <- tmp[[nm]]
        }
    }
    ret
}

# CMP quantities for a block of means given the support 0, ..., M
cmp_block <- function(mu, free, nu, m, M, derivs){
    N <- length(mu)
    k <- 0:M
    t <- -lgamma(k + 1)
    kmat <- matrix(k, N, M + 1L, byrow=TRUE)
    tmat <- matrix(t, N, M + 1L, byrow=TRUE)
    rows <- seq_len(N)
    # start from lambda^(1/nu) ~ mu + (nu - 1)/(2 nu), then Newton steps on E(y) = mu
    shift <- mu + (nu - 1) / (2 * nu)
    zeta <- ifelse(shift > .5, nu * log(pmax(shift, .5)), log(mu))
    for(iter in 1L:100L){
        W <- zeta * kmat + nu * tmat
        p <- exp(W - W[cbind(rows, max.col(W, ties.method='first'))])
        p <- p / rowSums(p)
        E <- as.vector(p %*% k)
        if(all(abs(E - mu) < 1e-10 * pmax(mu, 1))) break
        V <- as.vector(p %*% k^2) - E^2
        step <- (E - mu) / pmax(V, 1e-12)
        zeta <- zeta - pmin(pmax(step, -1), 1)
    }
    W <- zeta * kmat + nu * tmat
    mx <- W[cbind(rows, max.col(W, ties.method='first'))]
    lZ <- mx + log(rowSums(exp(W - mx)))
    p <- exp(W - lZ)
    ret <- list(lP=W[, seq_len(m), drop=FALSE] - lZ,
                tail=rowSums(p[, -seq_len(m), drop=FALSE]))
    if(derivs){
        E <- as.vector(p %*% k)
        ET <- as.vector(p %*% t)
        dk <- kmat - E
        dt <- tmat - ET
        pdk <- p * dk
        pdt <- p * dt
        V <- rowSums(pdk * dk)
        k12 <- rowSums(pdk * dt)
        k22 <- rowSums(pdt * dt)
        k111 <- rowSums(pdk * dk^2)
        k112 <- rowSums(pdk * dk * dt)
        k122 <- rowSums(pdk * dt^2)
        zE <- ifelse(free, mu / V, 0)
        zT <- -nu * k12 / V
        zEE <- ifelse(free, (mu - k111 * zE^2) / V, 0)
        zET <- -(k111 * zT + k112 * nu) * zE / V
        zTT <- -((k111 * zT + k112 * nu) * zT + (k112 * zT + k122 * nu) * nu + k12 * nu) / V
        # quadratic forms [zeta_i, nu_i] K2 [zeta_j, nu_j]'
        qEE <- V * zE^2
        qET <- zE * (V * zT + k12 * nu)
        qTT <- V * zT^2 + 2 * k12 * zT * nu + k22 * nu^2
        # tail derivatives from the upper sums (avoids cancellation when the tail is small)
        gE <- dk * zE
        upper <- -seq_len(m)
        ret$tE <- rowSums((p * gE)[, upper, drop=FALSE])
        ret$tEE <- rowSums((p * (gE^2 + dk * zEE - qEE))[, upper, drop=FALSE])
        dk <- dk[, seq_len(m), drop=FALSE]
        dt <- dt[, seq_len(m), drop=FALSE]
        ret$gE <- dk * zE
        ret$gT <- dk * zT + dt * nu
        ret$gEE <- dk * zEE - qEE
        ret$gET <- dk * zET - qET
        ret$gTT <- dk * zTT + dt * nu - qTT
    }
    ret
}

# design matrix for eta (including fixed effects)
count_design <- function(x, Theta, useDesign = TRUE){
    if(nrow(x@fixed.design) > 1L && useDesign && ncol(x@fixed.design) > 0L)
        Theta <- cbind(x@fixed.design, Theta)
    Theta
}

setMethod(
    f = "print",
    signature = signature(x = 'countIRT'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'countIRT'),
    definition = function(object){
        print(object)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'countIRT'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'countIRT'),
    definition = function(x){
        x@par[x@nfact + 1L]
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'countIRT'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=-1, sdlog=.3), rnorm(1L, 1, .5),
                 if(is(x, 'negbin')) rlnorm(1L, -2, .3) else rnorm(count_ndisp(x), 0, .2))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'countIRT'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'countIRT', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        Theta <- count_design(x, Theta, useDesign)
        count_kernel(x, count_eta(x, Theta) + ot)$P
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'countIRT', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        Theta <- count_design(x, Theta)
        X <- cbind(Theta, 1)
        ker <- count_kernel(x, count_eta(x, Theta) + offterm, derivs=TRUE)
        m <- x@ncat - 1L
        # the tail category is unobserved in the estimation data
        r <- x@dat[, seq_len(m), drop=FALSE]
        nd <- count_ndisp(x)
        np <- length(x@par)
        npX <- ncol(X)
        grad <- numeric(np)
        grad[seq_len(npX)] <- as.vector(crossprod(X, rowSums(r * ker$gE)))
        if(nd) grad[np] <- sum(r * ker$gT)
        grad[!x@est] <- 0
        hess <- matrix(0, np, np)
        if(estHess && any(x@est)){
            H <- matrix(0, np, np)
            H[seq_len(npX), seq_len(npX)] <- crossprod(X * rowSums(r * ker$gEE), X)
            if(nd){
                H[seq_len(npX), np] <- H[np, seq_len(npX)] <-
                    as.vector(crossprod(X, rowSums(r * ker$gET)))
                H[np, np] <- sum(r * ker$gTT)
            }
            hess[x@est, x@est] <- H[x@est, x@est]
        }
        ret <- list(grad=grad, hess=hess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'countIRT', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        N <- nrow(Theta)
        m <- x@ncat - 1L
        ker <- count_kernel(x, count_eta(x, Theta), derivs=TRUE)
        P <- ker$P[, seq_len(m), drop=FALSE]
        g1 <- P * ker$gE
        g2 <- P * (ker$gE^2 + ker$gEE)
        A <- matrix(a, N, length(a), byrow=TRUE)
        grad <- hess <- vector('list', m + 1L)
        for(k in seq_len(m)){
            grad[[k]] <- g1[,k] * A
            hess[[k]] <- g2[,k] * A^2
        }
        grad[[m + 1L]] <- ker$tE * A
        hess[[m + 1L]] <- ker$tEE * A^2
        list(grad=grad, hess=hess)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'countIRT', Theta = 'matrix'),
    definition = function(x, Theta){
        # expected score E = m - sum_{k < m} (m - k) P_k
        m <- x@ncat - 1L
        ker <- count_kernel(x, count_eta(x, Theta), derivs=TRUE)
        wP <- ker$P[, seq_len(m), drop=FALSE] *
            matrix(m - 0L:(m - 1L), nrow(Theta), m, byrow=TRUE)
        ret <- -rowSums(wP * ker$gE) * cbind(Theta, 1)
        if(count_ndisp(x)) ret <- cbind(ret, -rowSums(wP * ker$gT))
        unname(ret)
    }
)

# starting values from the observed counts: with theta ~ N(0, 1) the marginal moments of a
# Poisson item are E(y) = exp(d + a'a/2) and Var(y) = E(y) + E(y)^2 (exp(a'a) - 1)
count_start_values <- function(itemtype, fulldata, itemloc, i, lambdas, estLambdas){
    cols <- itemloc[i]:(itemloc[i+1L] - 1L)
    X <- fulldata[, cols, drop=FALSE]
    cnts <- rep(seq_along(cols) - 1L, colSums(X))
    mu <- max(mean(cnts), .05)
    v <- if(length(cnts) > 1L) var(cnts) else mu
    L <- log1p(max(v - mu, .05 * mu) / mu^2)
    if(itemtype == 'negbin') L <- L / 2
    nfact <- length(lambdas)
    dir <- lambdas * estLambdas
    if(all(dir == 0)) dir <- as.numeric(estLambdas)
    if(all(dir == 0)) dir <- rep(0, nfact) else dir <- dir / sqrt(sum(dir^2))
    a <- if(itemtype == 'rpcm') as.numeric(estLambdas) else sqrt(min(L, 1)) * dir
    val <- c(a, log(mu) - if(itemtype == 'rpcm') min(L, 1) / 2 else sum(a^2) / 2)
    fp <- c(estLambdas & itemtype != 'rpcm', TRUE)
    nms <- c(paste('a', seq_len(nfact), sep=''), 'd')
    if(itemtype == 'negbin'){
        val <- c(val, max(expm1(L), .01))
        fp <- c(fp, TRUE)
        nms <- c(nms, 'alpha')
    } else if(itemtype == 'cmp'){
        val <- c(val, 0)
        fp <- c(fp, TRUE)
        nms <- c(nms, 'log_nu')
    }
    names(val) <- nms
    list(par=val, est=fp, lbound=c(rep(-Inf, length(val) - 1L), if(itemtype == 'negbin') 0 else -Inf))
}

# moment estimate of the latent variance for 'rpcm' models, where Var(y) = E(y) + E(y)^2 (exp(s2) - 1)
rpcm_start_variance <- function(fulldata, itemloc){
    s2 <- sapply(seq_len(length(itemloc) - 1L), function(i){
        cols <- itemloc[i]:(itemloc[i+1L] - 1L)
        X <- fulldata[, cols, drop=FALSE]
        cnts <- rep(seq_along(cols) - 1L, colSums(X))
        mu <- max(mean(cnts), .05)
        v <- if(length(cnts) > 1L) var(cnts) else mu
        log1p(max(v - mu, .01 * mu) / mu^2)
    })
    min(max(median(s2), .01), 1)
}

count_fixed_starts <- function(sv, mm, nitems, mmnames){
    dstart <- sv$value[sv$parname == 'd']
    if(length(dstart) != nitems) return(sv)
    Xbar <- rowsum(mm, rep(seq_len(nitems), each=nrow(mm) / nitems)) / (nrow(mm) / nitems)
    beta <- try(qr.coef(qr(Xbar), dstart), silent=TRUE)
    if(is(beta, 'try-error')) return(sv)
    beta[is.na(beta)] <- 0
    for(i in seq_along(mmnames))
        sv$value[sv$parname == mmnames[i]] <- beta[i]
    sv
}

# draw counts directly from the model (no truncation); used by simdata()
count_draw <- function(x, Theta){
    lam <- exp(count_eta(x, Theta))
    if(is(x, 'poisson')) return(rpois(length(lam), lam))
    tau <- x@par[length(x@par)]
    if(is(x, 'negbin'))
        return(if(tau < 1e-12) rpois(length(lam), lam) else rnbinom(length(lam), size=1/tau, mu=lam))
    # cmp: inverse cdf over a grid wide enough for each mean
    nu <- exp(tau)
    ret <- numeric(length(lam))
    u <- runif(length(lam))
    mumax <- max(lam)
    M <- min(ceiling(mumax + 15 * sqrt(mumax / nu + 1) + 30), 1e6)
    chunks <- split(seq_along(lam), ceiling(seq_along(lam) / 500))
    for(ch in chunks){
        P <- count_kernel_cmp(log(lam[ch]), tau, M, FALSE)
        P <- exp(P$lP)
        cP <- t(apply(P, 1L, cumsum))
        ret[ch] <- rowSums(cP < u[ch])
    }
    ret
}
