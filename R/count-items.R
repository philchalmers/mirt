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

count_itemtypes <- function() c('poisson', 'rpcm', 'negbin', 'cmp')

# itemtypes that keep their raw counts as categories (no remapping, minimum of 0)
raw_count_itemtypes <- function() c('btm', 'btmspline', 'ibm', count_itemtypes())

setClass("countIRT", contains = c('AllItemsClass', 'VIRTUAL'))
setClass("poisson", contains = 'countIRT')
setClass("negbin", contains = 'countIRT')
setClass("cmp", contains = 'countIRT')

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
        else matrix(dnbinom(rep(k, each=N), size=1/alpha, mu=lam, log=TRUE), N, m)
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
    names(val) <- names(fp) <- nms
    list(val=val, fp=fp)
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

count_item <- function(itemtype, startvalues, freepars, nfact, K, nfixedeffects, fixed.design){
    cls <- if(itemtype == 'rpcm') 'poisson' else itemtype
    np <- length(startvalues)
    lbound <- rep(-Inf, np)
    ubound <- rep(Inf, np)
    if(cls == 'negbin') lbound[np] <- 0
    new(cls, par=startvalues, est=freepars,
        parnames=names(freepars), nfact=nfact, ncat=K,
        nfixedeffects=nfixedeffects, any.prior=FALSE, itemclass=9L,
        prior.type=rep(0L, np),
        fixed.design=fixed.design,
        lbound=lbound, ubound=ubound,
        prior_1=rep(NaN, np), prior_2=rep(NaN, np))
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
