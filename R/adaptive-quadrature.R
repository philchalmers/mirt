# Adaptive Gauss-Hermite quadrature for the EM algorithm (method = 'AQEM') and for
# EAP scoring (fscores(..., AQ = TRUE))
#
# Each unique response pattern i gets its own product Gauss-Hermite grid, centred at a
# location m_i and scaled by a matrix A_i that describe the pattern's posterior
# (Schilling and Bock, 2005). For standard normal Gauss-Hermite nodes z_q with weights
# w_q (summing to 1),
#
#   int L_i(theta) g(theta) dtheta  ~=  sum_q a_iq L_i(theta_iq),   theta_iq = m_i + A_i z_q
#   a_iq = |A_i| w_q g(theta_iq) / phi(z_q)
#
# where g() is the latent density and phi() the standard normal density. Two ways of
# choosing m_i and A_i are available:
#
#   'mode': m_i is the posterior mode and A_i A_i' the inverse of the negative Hessian of
#           log[L_i(theta) g(theta)] at the mode (Liu and Pierce, 1994; Pinheiro and Bates,
#           1995). The rule stays well defined with only 2 nodes per dimension.
#   'mean': m_i and A_i A_i' are the posterior mean and covariance, refined by fixed-point
#           iteration on the adapted grid (Naylor and Smith, 1982; Rabe-Hesketh, Skrondal,
#           and Pickles, 2005). This needs at least 3 nodes per dimension, because with 2
#           nodes the estimated covariance can only shrink.
#
# The grids are rebuilt only when m_i or A_i move by more than a tolerance, so near
# convergence the EM algorithm works on a fixed set of nodes and remains monotone.
#
# The nodes of all patterns are stacked into one matrix (rows (k-1)*Q + 1:Q belong to the
# k-th pattern with nonzero frequency), which is passed around as gTheta[[g]]. The M-step
# needs no changes: items and the latent density are fitted to the expected counts at
# the stacked nodes exactly as for the fixed-grid EM. The bookkeeping lives in
# attr(gTheta[[g]], 'AQ'), which Estep() uses to dispatch to Estep.AQ().
#
# A 'state' is list(pat, mu, L): the pattern rows (in tabdatalong), the locations (one row
# per pattern) and the scale matrices A_i stored by column in the rows of L. A_i is lower
# triangular for 'mean' and upper triangular for 'mode'; only its diagonal enters |A_i|.

# nodes and weights for the standard normal density (probabilists' Hermite polynomials),
# via the Golub-Welsch eigenvalue method
GH_normal <- function(n){
    n <- as.integer(n)
    if(n == 1L) return(list(x = 0, w = 1))
    off <- sqrt(seq_len(n - 1L))
    Jm <- matrix(0, n, n)
    Jm[cbind(1L:(n-1L), 2L:n)] <- off
    Jm[cbind(2L:n, 1L:(n-1L))] <- off
    e <- eigen(Jm, symmetric = TRUE)
    o <- order(e$values)
    x <- e$values[o]
    x[abs(x) < 1e-12] <- 0
    w <- e$vectors[1L, o]^2
    list(x = x, w = w / sum(w))
}

# default number of adaptive nodes per dimension for estimation
select_AQ_quadpts <- function(nfact)
    switch(as.character(nfact), '1'=11, '2'=7, '3'=5, '4'=4, '5'=3, '6'=3, 2)

# default adaptive nodes per dimension for scoring in fscores(AQ = TRUE)
select_AQ_fscores_quadpts <- function(nfact)
    switch(as.character(nfact), '1'=21, '2'=11, '3'=7, '4'=5, '5'=4, 3)

# product grid of standard normal nodes and the log of w_q / phi(z_q). Nodes whose
# product weight is below prune * max(weight) are dropped (Jaeckel, 2005) and the
# remaining weights rescaled to sum to 1
AQ_basegrid <- function(npts, nfact, prune = 0){
    gh <- GH_normal(npts)
    Z <- thetaComb(gh$x, nfact)
    lw <- rowSums(matrix(log(gh$w)[thetaComb(seq_len(npts), nfact)], ncol=nfact))
    if(prune > 0){
        keep <- lw >= max(lw) + log(prune)
        Z <- Z[keep, , drop=FALSE]
        lw <- lw[keep]
        lw <- lw - log(sum(exp(lw)))
    }
    lw0 <- lw - mirt_dmvnorm(Z, numeric(nfact), diag(nfact), log = TRUE)
    list(Z = Z, lw0 = lw0, Q = nrow(Z), nfact = nfact)
}

# starting state: every pattern centred at the latent mean and scaled by the latent covariance
AQ_initstate <- function(gp, pat){
    nfact <- length(gp$gmeans)
    n <- length(pat)
    L <- t(chol(gp$gcov))
    list(pat = pat,
         mu = matrix(gp$gmeans, n, nfact, byrow = TRUE),
         L = matrix(as.vector(L), n, nfact^2, byrow = TRUE))
}

# column-major position of element (i, j) of a nfact x nfact matrix
AQ_idx <- function(i, j, nfact) (j - 1L) * nfact + i

# stacked nodes for a state
AQ_build <- function(state, base, prodlist = list(), tabdata = NULL){
    nfact <- base$nfact
    Q <- base$Q
    n <- length(state$pat)
    Theta <- matrix(0, n * Q, nfact)
    for(a in seq_len(nfact)){
        th <- rep(state$mu[, a], each = Q)
        for(b in seq_len(nfact)){
            Lab <- state$L[, AQ_idx(a, b, nfact)]
            if(all(Lab == 0)) next
            th <- th + rep(Lab, each = Q) * rep(base$Z[, b], times = n)
        }
        Theta[, a] <- th
    }
    diagL <- state$L[, AQ_idx(seq_len(nfact), seq_len(nfact), nfact), drop=FALSE]
    logdet <- rowSums(log(abs(diagL)))
    lw <- rep(logdet, each = Q) + rep(base$lw0, times = n)
    if(length(prodlist)) Theta <- prodterms(Theta, prodlist)
    attr(Theta, 'AQ') <- list(pat = state$pat, Q = Q, lw = lw, nfact = nfact,
                              tabdata = tabdata)
    Theta
}

# Cholesky factors (lower) of n symmetric matrices stored by column in the rows of S
AQ_vchol <- function(S, nfact, eps = 1e-10){
    n <- nrow(S)
    L <- matrix(0, n, nfact^2)
    ok <- rep(TRUE, n)
    for(j in seq_len(nfact)){
        s <- S[, AQ_idx(j, j, nfact)]
        if(j > 1L)
            s <- s - rowSums(L[, AQ_idx(j, seq_len(j-1L), nfact), drop=FALSE]^2)
        ok <- ok & is.finite(s) & s > eps
        Ljj <- sqrt(pmax(s, eps))
        L[, AQ_idx(j, j, nfact)] <- Ljj
        if(j < nfact){
            for(i in (j+1L):nfact){
                s <- S[, AQ_idx(i, j, nfact)]
                if(j > 1L){
                    k <- seq_len(j-1L)
                    s <- s - rowSums(L[, AQ_idx(i, k, nfact), drop=FALSE] *
                                         L[, AQ_idx(j, k, nfact), drop=FALSE])
                }
                L[, AQ_idx(i, j, nfact)] <- s / Ljj
            }
        }
    }
    list(L = L, ok = ok & is.finite(rowSums(L)))
}

# inverses of n lower triangular matrices stored by column in the rows of L
AQ_vtrinv <- function(L, nfact){
    M <- matrix(0, nrow(L), nfact^2)
    for(j in seq_len(nfact)){
        M[, AQ_idx(j, j, nfact)] <- 1 / L[, AQ_idx(j, j, nfact)]
        if(j < nfact){
            for(i in (j+1L):nfact){
                k <- j:(i-1L)
                M[, AQ_idx(i, j, nfact)] <- -rowSums(L[, AQ_idx(i, k, nfact), drop=FALSE] *
                                                         M[, AQ_idx(k, j, nfact), drop=FALSE]) /
                    L[, AQ_idx(i, i, nfact)]
            }
        }
    }
    M
}

# posterior means and Cholesky factors of the posterior covariances from an E-step on
# the current grid. Patterns with a degenerate posterior keep their previous values.
AQ_moments <- function(Theta, post, state, Q){
    nfact <- attr(Theta, 'AQ')$nfact
    n <- length(state$pat)
    blk <- rep(seq_len(n), each = Q)
    th <- Theta[, seq_len(nfact), drop=FALSE]
    sw <- rowsum(post, blk, reorder = FALSE)[, 1L]
    mu <- rowsum(post * th, blk, reorder = FALSE) / sw
    d <- th - mu[blk, , drop=FALSE]
    S <- matrix(0, n, nfact^2)
    for(j in seq_len(nfact)){
        for(i in j:nfact){
            S[, AQ_idx(i, j, nfact)] <- S[, AQ_idx(j, i, nfact)] <-
                rowsum(post * d[, i] * d[, j], blk, reorder = FALSE)[, 1L] / sw
        }
    }
    ch <- AQ_vchol(S, nfact)
    L <- ch$L
    ok <- ch$ok & is.finite(sw) & sw > .5 & is.finite(rowSums(mu))
    mu[!ok, ] <- state$mu[!ok, ]
    L[!ok, ] <- state$L[!ok, ]
    change <- max(abs(mu - state$mu), abs(L - state$L))
    list(pat = state$pat, mu = mu, L = L, change = change)
}

# offsets for central-difference gradients and Hessians: 0, +-e_a, and +-(e_a + e_b)
AQ_stencil <- function(nfact){
    I <- diag(nfact)
    sten <- rbind(numeric(nfact), I, -I)
    if(nfact > 1L){
        pairs <- which(upper.tri(I), arr.ind = TRUE)
        P <- t(apply(pairs, 1L, function(x){ v <- numeric(nfact); v[x] <- 1; v }))
        sten <- rbind(sten, P, -P)
    }
    sten
}

# log[L_i(theta) g(theta)] at S rows per pattern
AQ_logpost <- function(Theta, pat, S, pars, tabdata, gp, itemloc, CUSTOM.IND, prodlist,
                       omp_threads, item_weights_long = NULL){
    Theta2 <- if(length(prodlist)) prodterms(Theta, prodlist) else Theta
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta2, itemloc=itemloc,
                                  CUSTOM.IND=CUSTOM.IND, omp_threads=omp_threads)
    if(!is.null(item_weights_long)) itemtrace <- t(t(itemtrace)^item_weights_long)
    ll <- .Call('AQloglik', itemtrace, tabdata, as.integer(pat - 1L), as.integer(S),
                as.integer(omp_threads))
    ll + mirt_dmvnorm(Theta, gp$gmeans, gp$gcov, log = TRUE, stable = FALSE)
}

# posterior modes by damped Newton-Raphson (warm started at state$mu), with central
# difference derivatives evaluated for all patterns at once, and the scale matrices
# A_i = L_i^{-T}, where L_i L_i' is the negative Hessian at the mode
AQ_mode <- function(state, pars, tabdata, gp, itemloc, CUSTOM.IND, prodlist, omp_threads,
                    item_weights_long = NULL, maxit = 20L, tol = 1e-5, h = 1e-3){
    nfact <- length(gp$gmeans)
    n <- length(state$pat)
    sten <- AQ_stencil(nfact)
    S <- nrow(sten)
    mu <- state$mu
    Hneg <- matrix(NA_real_, n, nfact^2)
    active <- rep(TRUE, n)
    pairs <- which(upper.tri(diag(nfact)), arr.ind = TRUE)
    np <- nrow(pairs)
    logpost <- function(Theta, pat, S)
        AQ_logpost(Theta, pat=pat, S=S, pars=pars, tabdata=tabdata, gp=gp, itemloc=itemloc,
                   CUSTOM.IND=CUSTOM.IND, prodlist=prodlist, omp_threads=omp_threads,
                   item_weights_long=item_weights_long)
    for(it in seq_len(maxit)){
        ia <- which(active)
        na <- length(ia)
        m <- mu[ia, , drop=FALSE]
        Th <- m[rep(seq_len(na), each = S), , drop=FALSE] +
            h * sten[rep(seq_len(S), times = na), , drop=FALSE]
        f <- matrix(logpost(Th, pat=state$pat[ia], S=S), na, S, byrow = TRUE)
        f0 <- f[, 1L]
        grad <- matrix(0, na, nfact)
        H <- matrix(0, na, nfact^2)
        for(a in seq_len(nfact)){
            fp <- f[, 1L + a]
            fm <- f[, 1L + nfact + a]
            grad[, a] <- (fp - fm) / (2 * h)
            H[, AQ_idx(a, a, nfact)] <- (fp - 2 * f0 + fm) / h^2
        }
        for(p in seq_len(np)){
            a <- pairs[p, 1L]; b <- pairs[p, 2L]
            fpp <- f[, 1L + 2L*nfact + p]
            fmm <- f[, 1L + 2L*nfact + np + p]
            Hab <- (fpp - f[, 1L + a] - f[, 1L + b] + 2 * f0 - f[, 1L + nfact + a] -
                        f[, 1L + nfact + b] + fmm) / (2 * h^2)
            H[, AQ_idx(a, b, nfact)] <- H[, AQ_idx(b, a, nfact)] <- Hab
        }
        Hneg[ia, ] <- -H
        # Newton direction (-H) delta = grad; prior-scaled gradient where -H is not PD
        ch <- AQ_vchol(-H, nfact)
        M <- AQ_vtrinv(ch$L, nfact)
        y <- matrix(0, na, nfact)
        for(i in seq_len(nfact))
            for(j in seq_len(i))
                y[, i] <- y[, i] + M[, AQ_idx(i, j, nfact)] * grad[, j]
        delta <- matrix(0, na, nfact)
        for(a in seq_len(nfact))
            for(i in a:nfact)
                delta[, a] <- delta[, a] + M[, AQ_idx(i, a, nfact)] * y[, i]
        if(any(!ch$ok))
            delta[!ch$ok, ] <- grad[!ch$ok, , drop=FALSE] %*% gp$gcov
        delta[!is.finite(delta)] <- 0
        delta <- delta / pmax(1, apply(abs(delta), 1L, max))
        # backtracking line search
        step <- rep(1, na)
        acc <- rep(FALSE, na)
        for(ls in seq_len(12L)){
            todo <- which(!acc)
            fn <- logpost(m[todo, , drop=FALSE] + step[todo] * delta[todo, , drop=FALSE],
                          pat=state$pat[ia[todo]], S=1L)
            good <- is.finite(fn) & fn >= f0[todo] - 1e-10
            acc[todo[good]] <- TRUE
            step[todo[!good]] <- step[todo[!good]] / 2
            if(all(acc)) break
        }
        step[!acc] <- 0
        mu[ia, ] <- m + step * delta
        done <- apply(abs(step * delta), 1L, max) < tol
        active[ia[done]] <- FALSE
        if(!any(active)) break
    }
    ch <- AQ_vchol(Hneg, nfact)
    perm <- as.vector(t(matrix(seq_len(nfact^2), nfact)))
    L <- AQ_vtrinv(ch$L, nfact)[, perm, drop=FALSE]
    ok <- ch$ok & is.finite(rowSums(mu))
    mu[!ok, ] <- state$mu[!ok, ]
    L[!ok, ] <- state$L[!ok, ]
    change <- max(abs(mu - state$mu), abs(L - state$L))
    list(pat = state$pat, mu = mu, L = L, change = change)
}

# complete-data log-likelihood of the items for the M-step. Each node row belongs to one
# pattern, so r1[row, ] is r1g[row] times that pattern's response indicators, and
# sum(r1 * log(P)) reduces to sum(r1g * loglik(row)), which skips the unobserved categories
LogLikMstep.AQ <- function(x, Theta, itemloc, rs, CUSTOM.IND){
    info <- attr(Theta, 'AQ')
    if(is.null(info$tabdata)){
        suppressWarnings(log_itemtrace <- log(computeItemtrace(pars=x, Theta=Theta,
                                              itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)))
        return(sum(rs$r1 * log_itemtrace))
    }
    itemtrace <- computeItemtrace(pars=x, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    ll <- .Call('AQloglik', itemtrace, info$tabdata, as.integer(info$pat - 1L),
                as.integer(info$Q), .mirtClusterEnv$omp_threads)
    sum(rs$r1g * ll)
}

# E-step for one group on an adapted grid; the adaptive weights carry the latent density
Estep.AQ <- function(pars, tabdata, freq, Theta, itemloc, CUSTOM.IND, omp_threads,
                     itemtrace = NULL){
    info <- attr(Theta, 'AQ')
    J <- length(pars) - 1L
    nfact <- info$nfact
    gp <- ExtractGroupPars(pars[[J+1L]])
    logprior <- info$lw + mirt_dmvnorm(Theta[, seq_len(nfact), drop=FALSE], gp$gmeans,
                                       gp$gcov, log = TRUE, stable = FALSE)
    if(is.null(itemtrace))
        itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                      CUSTOM.IND=CUSTOM.IND, omp_threads=omp_threads)
    tmp <- .Call('EstepAQ', itemtrace, logprior, tabdata, as.numeric(freq[info$pat]),
                 as.integer(info$pat - 1L), as.integer(info$Q), as.integer(omp_threads))
    expected <- logexpected <- numeric(nrow(tabdata))
    expected[info$pat] <- tmp$expected
    logexpected[info$pat] <- tmp$logexpected
    list(r1 = tmp$r1, r1g = tmp$r1g, expected = expected, logexpected = logexpected,
         post = tmp$post)
}

# E-step for all groups with grid adaptation. For type = 'mode' the modes and curvatures
# are updated for the current parameters, the grids rebuilt if they moved by at least
# tol, and one E-step is run. For type = 'mean' the posterior moments from the E-step are
# compared with those the grids were built from, and the grids rebuilt and the E-step
# rerun until they agree within tol (or maxit E-steps were used). With adapt = FALSE the
# grids are kept as they are, and 'change' reports how far they are from the adapted ones.
# Returns the grids, the matching E-step, the states the grids were built from, whether
# any grid was rebuilt, and the last change in the grid locations and scales.
AQ_Estep_adapt <- function(pars, Data, gTheta, state, base, itemloc, CUSTOM.IND,
                           omp_threads, prodlist, tol, maxit, type = 'mode', adapt = TRUE){
    ngroups <- length(pars)
    J <- length(itemloc) - 1L
    rebuilt <- FALSE
    change <- 0
    if(type == 'mode'){
        for(g in seq_len(ngroups)){
            new <- AQ_mode(state[[g]], pars=pars[[g]], tabdata=Data$tabdatalong,
                           gp=ExtractGroupPars(pars[[g]][[J+1L]]), itemloc=itemloc,
                           CUSTOM.IND=CUSTOM.IND, prodlist=prodlist, omp_threads=omp_threads,
                           maxit=maxit)
            change <- max(change, new$change)
            if(adapt && new$change >= tol){
                state[[g]] <- new
                gTheta[[g]] <- AQ_build(state[[g]], base=base, prodlist=prodlist,
                                        tabdata=Data$tabdatalong)
                rebuilt <- TRUE
            }
        }
        maxit <- 1L
    }
    if(!adapt) maxit <- 1L
    for(it in seq_len(maxit)){
        rlist <- vector('list', ngroups)
        LL <- 0
        newstate <- state
        if(type == 'mean') change <- 0
        for(g in seq_len(ngroups)){
            freq <- Data$Freq[[g]]
            rlist[[g]] <- Estep.AQ(pars=pars[[g]], tabdata=Data$tabdatalong, freq=freq,
                                   Theta=gTheta[[g]], itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                   omp_threads=omp_threads)
            pick_nz <- freq != 0
            LL <- LL + sum(freq[pick_nz] * rlist[[g]]$logexpected[pick_nz], na.rm = TRUE)
            if(type == 'mean'){
                newstate[[g]] <- AQ_moments(gTheta[[g]], post=rlist[[g]]$post, state=state[[g]],
                                            Q=base$Q)
                change <- max(change, newstate[[g]]$change)
            }
        }
        if(type != 'mean' || change < tol || it == maxit) break
        state <- newstate
        rebuilt <- TRUE
        for(g in seq_len(ngroups))
            gTheta[[g]] <- AQ_build(state[[g]], base=base, prodlist=prodlist,
                                    tabdata=Data$tabdatalong)
    }
    for(g in seq_len(ngroups))
        rlist[[g]]$post <- NULL
    list(gTheta=gTheta, state=state, Elist=list(rlist=rlist, LL=LL), rebuilt=rebuilt,
         change=change)
}

# models that the adaptive E-step supports: Gaussian latent traits (any number of groups),
# without bifactor dimension reduction or latent regression
AQEM_check <- function(opts, lrPars, itemtype, prodlist){
    if(opts$dentype != 'Gaussian')
        stop('method = \'AQEM\' only supports Gaussian latent trait distributions ',
             '(not bfactor(), dentype = \'', opts$odentype, '\', or custom group densities)',
             call.=FALSE)
    if(length(lrPars))
        stop('method = \'AQEM\' does not support latent regression models', call.=FALSE)
    if(!is.null(opts$technical$customTheta))
        stop('customTheta cannot be combined with method = \'AQEM\'', call.=FALSE)
    if(!is.null(opts$customPriorFun))
        stop('customPriorFun cannot be combined with method = \'AQEM\'', call.=FALSE)
    # posteriors with latent product terms can be far from normal (even bimodal), and the
    # adapted grids then fail to settle
    if(length(prodlist))
        stop('method = \'AQEM\' does not support latent product terms; use method = \'EM\' or \'QMCEM\'',
             call.=FALSE)
    if(any(itemtype %in% c('spline', 'monospline', 'btmspline')))
        stop('spline-based itemtypes are not supported with method = \'AQEM\'', call.=FALSE)
    if(!(opts$AQ_type %in% c('mode', 'mean')))
        stop('technical$AQ_type must be \'mode\' or \'mean\'', call.=FALSE)
    if(!is.null(opts$quadpts)){
        # one node per pattern would treat the modes as known values in the M-step
        minpts <- if(opts$AQ_type == 'mode') 2L else 3L
        if(opts$quadpts < minpts || opts$quadpts != round(opts$quadpts))
            stop(sprintf('quadpts must be an integer >= %i for method = \'AQEM\' with AQ_type = \'%s\'',
                         minpts, opts$AQ_type), call.=FALSE)
    }
    invisible(TRUE)
}

# EAP estimates by adaptive Gauss-Hermite quadrature. Each pattern's grid starts at its
# posterior mode, scaled by the curvature there, and is then moved to the posterior mean
# and scaled by the posterior covariance until both settle (for quadpts >= 3), so the
# returned means and covariances are the fixed point of the adaptive rule. Returns
# cbind(EAP, SE, converged), or the vectorized posterior covariances when
# return.acov = TRUE. Patterns are processed in blocks to limit memory use.
EAP_AQ <- function(pars, tabdata, itemloc, CUSTOM.IND, gp, prodlist, quadpts,
                   item_weights_long, return.acov = FALSE, tol = 1e-6, maxit = 100L,
                   max_rows = 2e5){
    nfact <- length(gp$gmeans)
    base <- AQ_basegrid(npts=quadpts, nfact=nfact)
    npat <- nrow(tabdata)
    weights <- if(any(item_weights_long != 1)) item_weights_long else NULL
    mu <- matrix(NA_real_, npat, nfact)
    acov <- matrix(NA_real_, npat, nfact^2)
    converged <- rep(1, npat)
    if(quadpts < 3L) maxit <- 1L
    blocksize <- max(1L, floor(max_rows / max(base$Q, nrow(AQ_stencil(nfact)))))
    blocks <- split(seq_len(npat), ceiling(seq_len(npat) / blocksize))
    for(idx in blocks){
        state <- AQ_initstate(gp, pat=idx)
        state <- AQ_mode(state, pars=pars, tabdata=tabdata, gp=gp, itemloc=itemloc,
                         CUSTOM.IND=CUSTOM.IND, prodlist=prodlist, omp_threads=1L,
                         item_weights_long=weights, maxit=100L, tol=1e-8)
        active <- rep(TRUE, length(idx))
        for(it in seq_len(maxit)){
            ia <- which(active)
            sub <- list(pat=state$pat[ia], mu=state$mu[ia, , drop=FALSE],
                        L=state$L[ia, , drop=FALSE])
            Theta <- AQ_build(sub, base=base, prodlist=prodlist)
            info <- attr(Theta, 'AQ')
            logprior <- info$lw + mirt_dmvnorm(Theta[, seq_len(nfact), drop=FALSE], gp$gmeans,
                                               gp$gcov, log=TRUE, stable=FALSE)
            itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                          CUSTOM.IND=CUSTOM.IND)
            if(!is.null(weights)) itemtrace <- t(t(itemtrace)^weights)
            tmp <- .Call('EstepAQ', itemtrace, logprior, tabdata, rep(1, length(ia)),
                         as.integer(sub$pat - 1L), as.integer(base$Q), 1L)
            blk <- rep(seq_along(ia), each = base$Q)
            th <- Theta[, seq_len(nfact), drop=FALSE]
            m <- rowsum(tmp$post * th, blk, reorder = FALSE)
            d <- th - m[blk, , drop=FALSE]
            for(a in seq_len(nfact))
                for(b in seq_len(a))
                    acov[idx[ia], AQ_idx(a, b, nfact)] <- acov[idx[ia], AQ_idx(b, a, nfact)] <-
                        rowsum(tmp$post * d[, a] * d[, b], blk, reorder = FALSE)[, 1L]
            mu[idx[ia], ] <- m
            if(it == maxit) break
            new <- AQ_moments(Theta, post=tmp$post, state=sub, Q=base$Q)
            delta <- pmax(apply(abs(new$mu - sub$mu), 1L, max),
                          apply(abs(new$L - sub$L), 1L, max))
            state$mu[ia, ] <- new$mu
            state$L[ia, ] <- new$L
            active[ia] <- delta >= tol
            if(!any(active)) break
        }
        if(maxit > 1L) converged[idx[active]] <- 0
    }
    if(return.acov) return(acov)
    SE <- sqrt(acov[, AQ_idx(seq_len(nfact), seq_len(nfact), nfact), drop=FALSE])
    cbind(mu, SE, converged)
}
