# Item classes for dichotomous responses

setClass("dich", contains = 'AllItemsClass')

define_itemtype('1PL', class='dich', itemclass=1L, compiled=c('trace', 'deriv'), ncat=2L,
                ordinal=TRUE, fixed_effects=TRUE, fixed_slopes=TRUE)

define_itemtype('2PL', class='dich', itemclass=1L, compiled=c('trace', 'deriv'), ncat=2L,
                ordinal=TRUE, fixed_effects=TRUE)

define_itemtype('3PL', class='dich', itemclass=1L, compiled=c('trace', 'deriv'), ncat=2L,
                ordinal=TRUE, fixed_effects=TRUE, free_g=TRUE, null_itemtype='2PL')

define_itemtype('3PLu', class='dich', itemclass=1L, compiled=c('trace', 'deriv'), ncat=2L,
                ordinal=TRUE, fixed_effects=TRUE, free_u=TRUE, null_itemtype='2PL')

define_itemtype('4PL', class='dich', itemclass=1L, compiled=c('trace', 'deriv'), ncat=2L,
                ordinal=TRUE, fixed_effects=TRUE, free_g=TRUE, free_u=TRUE, null_itemtype='2PL')

# also used for the 5PL and nested logit models, which add parameters to these
dich_pars <- function(item, free_g = item$free_g, free_u = item$free_u){
    slopes <- item$slopes
    est_slopes <- item$est_slopes
    if(item$fixed_slopes){
        slopes <- as.numeric(slopes != 0)
        est_slopes <- rep(FALSE, item$nfact)
    }
    par <- c(slopes, item$intercepts, item$guess, item$upper)
    names(par) <- c(slope_names(item$nfact), 'd', 'g', 'u')
    list(par=par, est=c(est_slopes, TRUE, free_g, free_u))
}

setMethod(
    f = "InitItem",
    signature = signature(x = 'dich'),
    definition = function(x, item){
        pars <- dich_pars(item)
        set_pars(x, par=pars$par, est=pars$est)
    }
)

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

setClass("partcomp", contains = 'AllItemsClass',
         representation = representation(cpow='integer',
                                         fixed.ind='integer',
                                         factor.ind='integer'))

define_itemtype('PC1PL', class='partcomp', itemclass=7L, compiled='trace', ncat=2L,
                ordinal=TRUE, fixed_effects='itemdesign', free_variance=TRUE, fixed_slopes=TRUE)

define_itemtype('PC2PL', class='partcomp', itemclass=7L, compiled='trace', ncat=2L,
                ordinal=TRUE, fixed_effects='itemdesign')

define_itemtype('PC3PL', class='partcomp', itemclass=7L, compiled='trace', ncat=2L,
                ordinal=TRUE, fixed_effects='itemdesign', free_g=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'partcomp'),
    definition = function(x, item){
        nfact <- item$nfact
        slopes <- item$slopes
        if(item$fixed_slopes) slopes[item$est_slopes] <- 1
        par <- c(slopes, rep(1, nfact), item$guess, 999)
        names(par) <- c(slope_names(nfact), paste0('d', seq_len(nfact)), 'g', 'u')
        set_pars(x, par=par, est=c(item$est_slopes & !item$fixed_slopes, item$est_slopes,
                                   item$free_g, FALSE))
    }
)

setMethod(
    f = "AddFixedEffects",
    signature = signature(x = 'partcomp'),
    definition = function(x, item){
        x <- callNextMethod()
        set_components(x, item)
    }
)

# only the components of the factors that the item loads on are used. The fixed effects are for
# single components, and are named after the factors. Used for partcomp and PCgraded
set_components <- function(x, item){
    nfact <- item$nfact
    nfixedeffects <- item$nfixedeffects
    pick <- seq_len(nfact) + nfixedeffects
    cpow <- as.integer(x@par[pick] != 0)
    x@par[pick + nfact] <- cpow * x@par[pick + nfact]
    fixed.ind <- integer(0)
    if(nfixedeffects > 0){ # one longer for last index - 1
        named <- vapply(paste0(item$test$factorNames, '.'), \(x)
            any(grepl(x, colnames(item$fixed.design))), logical(1L))
        if(!all(named))
            stop(sprintf(paste0('itemtype \'%s\' requires item.formula to be a list with one ',
                                'formula for each latent trait, e.g., list(%s ~ x)'),
                         item$itemtype, item$test$factorNames[!named][1L]), call.=FALSE)
        fixed.ind <- as.integer(c(sapply(paste0(item$test$factorNames, '.'), \(x)
            min(grep(x, colnames(item$fixed.design)))), nfixedeffects + 1))
        for(j in which(cpow != 1L)){
            pick2 <- fixed.ind[j]:(fixed.ind[j+1L] - 1)
            x@est[pick2] <- FALSE
            x@par[pick2] <- 0
        }
    }
    x@cpow <- cpow
    x@fixed.ind <- fixed.ind
    x@factor.ind <- seq_len(nfact) + as.integer(nfixedeffects)
    x
}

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

setClass("ideal", contains = 'AllItemsClass')

define_itemtype('ideal', compiled=c('trace', 'deriv'), ncat=2L, ordinal=TRUE,
                fixed_effects='mixedmirt')

setMethod(
    f = "InitItem",
    signature = signature(x = 'ideal'),
    definition = function(x, item){
        par <- c(item$slopes / 2, -0.5)
        names(par) <- c(slope_names(item$nfact), 'd')
        set_pars(x, par=par, est=c(item$est_slopes, TRUE), ubound=c(rep(Inf, item$nfact), 0))
    }
)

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

setClass("fivePL", contains = 'AllItemsClass',
         representation = representation())

define_itemtype('5PL', class='fivePL', ncat=2L, unidimensional=TRUE, ordinal=TRUE,
                null_itemtype='2PL')

setMethod(
    f = "InitItem",
    signature = signature(x = 'fivePL'),
    definition = function(x, item){
        pars <- dich_pars(item, free_g=TRUE, free_u=TRUE)
        set_pars(x, par=c(pars$par, logS=0), est=c(pars$est, TRUE))
    }
)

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
    P <- g + (u-g) * exp(S * plogis(a * Theta + d, log.p=TRUE))
    P <- pmin(pmax(as.vector(P), 1e-10), 1 - 1e-10)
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

define_itemtype('CLL', class='cll', ncat=2L, unidimensional=TRUE, ordinal=TRUE)

setMethod(
    f = "InitItem",
    signature = signature(x = 'cll'),
    definition = function(x, item){
        set_pars(x, par=c(b=-item$intercepts), est=TRUE)
    }
)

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

# possible responses for binomial trials items: 0, ..., n, where n is the largest count
btm_categories <- function(x, ncat, args, itemname){
    if(any(x < 0, na.rm=TRUE))
        stop('btm and btmspline items require non-negative counts of successes', call.=FALSE)
    if(is.null(ncat)) 0L:max(x, na.rm=TRUE) else 0L:(ncat - 1L)
}

define_itemtype('btm', raw_counts=TRUE, fixed_effects=TRUE, categories=btm_categories)

setMethod(
    f = "InitItem",
    signature = signature(x = 'btm'),
    definition = function(x, item){
        par <- c(item$slopes, btm_start_intercept(item$test$fulldata, item$test$itemloc, item$i))
        names(par) <- c(slope_names(item$nfact), 'd')
        set_pars(x, par=par, est=c(item$est_slopes, TRUE))
    }
)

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
# Inverse binomial model (Spray, 1990). Each examinee makes repeated, independent
# attempts until r successes are obtained (r is fixed by the design and declared with
# item_args, e.g., item_args = list(item1 = list(size = 5))). The item response is the
# number of failures before the r-th success, x = 0, 1, 2, ..., so that
#   P(x = k | theta) = choose(k + r - 1, k) * p^r * (1 - p)^k
# with logit(p) = a' theta + d the success probability (larger a' theta implies fewer
# failures). The support is unbounded, so the categories are 0, ..., m - 1 and a last
# category holding the tail, P(x >= m), where m = min(max(x) + 1, cap). Counts above the
# cap (item_args element 'cap', default 100) are treated as right-censored, x >= cap, so
# the likelihood for the observed counts is exact (or censored) while the trace lines sum to 1.
# With eta = logit(p):
#   dlogP_k/deta = r (1 - p) - k p,   d2logP_k/deta2 = -(r + k) p (1 - p)
# and for the tail, T = P(x >= m) = 1 - I_p(r, m),
#   dT/deta = -p^r (1 - p)^m / B(r, m),   d2T/deta2 = dT/deta * (r (1 - p) - m p)

setClass("ibm", contains = 'btm',
         representation = representation(size='numeric'))

# possible responses: the failure counts 0, ..., m - 1 plus a final category for the tail P(x >= m),
# where m = min(largest count + 1, cap) unless customK is used (counts above the cap were
# censored at the cap in ESTIMATION())
ibm_categories <- function(x, ncat, args, itemname){
    if(any(x < 0, na.rm=TRUE))
        stop('ibm items require non-negative counts of failures', call.=FALSE)
    if(is.null(ncat)) return(0L:min(max(x, na.rm=TRUE) + 1L, ibm_cap(args, itemname)))
    if(ncat - 1L < max(x, na.rm=TRUE))
        stop(sprintf('customK for ibm item %s must be larger than its largest count', itemname),
             call.=FALSE)
    0L:(ncat - 1L)
}

define_itemtype('ibm', raw_counts=TRUE, fixed_effects=TRUE, categories=ibm_categories,
                item_args=function(args, itemname) ibm_args(args, itemname))

setMethod(
    f = "InitItem",
    signature = signature(x = 'ibm'),
    definition = function(x, item){
        x@size <- item$args$size
        par <- c(item$slopes, ibm_start_intercept(item$test$fulldata, item$test$itemloc, item$i,
                                                  size=x@size))
        names(par) <- c(slope_names(item$nfact), 'd')
        set_pars(x, par=par, est=c(item$est_slopes, TRUE))
    }
)

ibm_args <- function(args, itemname){
    if(is.null(args) || !length(args))
        stop(sprintf(paste0('ibm item %s requires the number of required successes via item_args, ',
                            'e.g., item_args = list(%s = list(size = 5))'), itemname, itemname),
             call.=FALSE)
    if(!is.list(args) || is.null(names(args)) || !all(names(args) %in% c('size', 'cap')))
        stop(sprintf('Invalid item_args element(s) for ibm item %s. Supported: size, cap', itemname),
             call.=FALSE)
    size <- args$size
    if(length(size) != 1L || !is.numeric(size) || !is.finite(size) || size <= 0)
        stop(sprintf('item_args size for ibm item %s must be a single positive number', itemname),
             call.=FALSE)
    list(size=size, cap=ibm_cap(args, itemname))
}

# largest number of failures counted individually; larger counts are censored at the cap
ibm_cap <- function(args, itemname){
    cap <- if(is.null(args$cap)) 100 else args$cap
    if(length(cap) != 1L || !is.numeric(cap) || is.na(cap) || cap < 1 ||
       (is.finite(cap) && cap != round(cap)))
        stop(sprintf('item_args cap for ibm item %s must be a positive integer (or Inf)', itemname),
             call.=FALSE)
    cap
}

# censor the ibm counts above their cap (stored as the cap value, the tail category)
ibm_cap_data <- function(data, itemtype, item_args){
    itemtype <- rep_len(if(is.null(itemtype)) '' else itemtype, ncol(data))
    for(i in which(itemtype == 'ibm')){
        cap <- ibm_cap(item_args[[colnames(data)[i]]], colnames(data)[i])
        if(!is.finite(cap)) next
        pick <- !is.na(data[,i]) & data[,i] > cap
        data[pick, i] <- as.integer(cap)
    }
    data
}

# probabilities (N x ncat) and their first/second derivatives in eta
ibm_eta_derivs <- function(eta, ncat, r, derivs = TRUE){
    m <- ncat - 1L
    k <- 0L:(m - 1L)
    N <- length(eta)
    lp <- plogis(eta, log.p=TRUE)
    l1mp <- plogis(eta, lower.tail=FALSE, log.p=TRUE)
    lP <- outer(r * lp, rep(1, m)) + outer(l1mp, k) +
        matrix(lchoose(k + r - 1, k), N, m, byrow=TRUE)
    P <- cbind(exp(lP), pbeta(exp(lp), r, m, lower.tail=FALSE))
    P[P < 1e-50] <- 1e-50
    if(!derivs) return(list(P=P))
    p <- exp(lp)
    dev <- outer(r * (1 - p), rep(1, m)) - outer(p, k)
    g1 <- g2 <- matrix(0, N, ncat)
    g1[, 1L:m] <- P[, 1L:m] * dev
    g2[, 1L:m] <- P[, 1L:m] * (dev^2 - outer(p * (1 - p), r + k))
    g1[, ncat] <- -exp(r * lp + m * l1mp - lbeta(r, m))
    g2[, ncat] <- g1[, ncat] * (r * (1 - p) - m * p)
    list(P=P, g1=g1, g2=g2)
}

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'ibm'),
    definition = function(x){
        par <- c(rlnorm(x@nfact, meanlog=-.2, sdlog=.5), rnorm(1L, 1))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'ibm', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(nrow(x@fixed.design) > 1L && useDesign)
            Theta <- cbind(x@fixed.design, Theta)
        ibm_eta_derivs(btm_eta(x, Theta) + ot, x@ncat, x@size, derivs=FALSE)$P
    }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'ibm', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        if(nrow(x@fixed.design) > 1L && ncol(x@fixed.design) > 0L)
            Theta <- cbind(x@fixed.design, Theta)
        X <- cbind(Theta, 1)
        dd <- ibm_eta_derivs(btm_eta(x, Theta) + offterm, x@ncat, x@size)
        r_P <- x@dat / dd$P
        grad <- as.vector(crossprod(X, rowSums(r_P * dd$g1)))
        grad[!x@est] <- 0
        hess <- matrix(0, ncol(X), ncol(X))
        if(estHess && any(x@est)){
            w <- rowSums(r_P * dd$g2) - rowSums(x@dat * (dd$g1 / dd$P)^2)
            est <- x@est
            hess[est, est] <- crossprod(X[, est, drop=FALSE] * w, X[, est, drop=FALSE])
        }
        ret <- list(grad=grad, hess=hess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'ibm', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- ExtractLambdas(x)
        N <- nrow(Theta)
        deta <- matrix(a, N, length(a), byrow=TRUE)
        dd <- ibm_eta_derivs(btm_eta(x, Theta), x@ncat, x@size)
        grad <- hess <- vector('list', x@ncat)
        for(k in seq_len(x@ncat)){
            grad[[k]] <- dd$g1[,k] * deta
            hess[[k]] <- dd$g2[,k] * deta^2
        }
        list(grad=grad, hess=hess)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'ibm', Theta = 'matrix'),
    definition = function(x, Theta){
        # derivative of the expected category score (the tail category scored as m)
        dd <- ibm_eta_derivs(btm_eta(x, Theta), x@ncat, x@size)
        unname(as.vector(dd$g1 %*% (0L:(x@ncat - 1L))) * cbind(Theta, 1))
    }
)

# starting intercept (logit scale) from the mean number of failures, E(x) = r (1 - p) / p
ibm_start_intercept <- function(fulldata, itemloc, i, size){
    cols <- itemloc[i]:(itemloc[i+1L] - 1L)
    X <- fulldata[, cols, drop=FALSE]
    resp <- rowSums(X) > 0
    xbar <- sum(colSums(X[resp, , drop=FALSE]) * (seq_along(cols) - 1L)) / sum(resp)
    qlogis(min(max(size / (size + xbar), .01), .99))
}
