# Item classes for dichotomous responses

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
