# Zh corrected for the use of estimated trait scores (lz*; Snijders, 2001; Sinharay, 2016).
#
# With W = LL - E(LL), S the gradient of LL with respect to Theta, INFO = Var(S) the expected test
# information, and b = Cov(W, S) = sum(log(P) * dP),
#
#   Zh.star = (W - b' INFO^-1 S) / sqrt(Var(W) - b' INFO^-1 b)
#
# To first order the numerator does not change with Theta, so any estimator that converges to the
# true scores can be used. Snijders' r0 term is -S evaluated at the estimates: 0 for ML, and the
# gradient of the log-prior for MAP. The observed S is used so that the estimator need not be known.
personfit_Zh_star <- function(pars, Theta, itemtrace, fulldata, itemloc, missing_loc, W, sigma2,
                              prodlist = list(), h = 1e-5){
    N <- nrow(Theta)
    nfact <- ncol(Theta)
    S <- b <- matrix(0, N, nfact)
    INFO <- array(0, c(N, nfact, nfact))
    trace <- function(item, Theta){
        if(length(prodlist)) Theta <- prodterms(Theta, prodlist)
        if(item@nfixedeffects > 0)
            Theta <- cbind(item@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
        ProbTrace(x=item, Theta=Theta)
    }
    for(i in seq_along(pars)){
        ind <- itemloc[i]:(itemloc[i+1L] - 1L)
        P <- itemtrace[ ,ind, drop=FALSE]
        dP <- lapply(seq_len(nfact), function(k){
            up <- down <- Theta
            up[ ,k] <- up[ ,k] + h
            down[ ,k] <- down[ ,k] - h
            ret <- (trace(pars[[i]], up) - trace(pars[[i]], down)) / (2*h)
            ret[missing_loc[ ,i], ] <- 0
            ret
        })
        for(k in seq_len(nfact)){
            S[ ,k] <- S[ ,k] + rowSums(fulldata[ ,ind, drop=FALSE] * dP[[k]] / P)
            b[ ,k] <- b[ ,k] + rowSums(log(P) * dP[[k]])
            for(l in seq_len(k))
                INFO[ ,k,l] <- INFO[ ,l,k] <- INFO[ ,k,l] + rowSums(dP[[k]] * dP[[l]] / P)
        }
    }
    cS <- cb <- numeric(N)
    for(n in seq_len(N)){
        # generalized inverse, as a trait may have no information (e.g., missing responses)
        ev <- eigen(matrix(INFO[n, , ], nfact), symmetric=TRUE)
        keep <- ev$values > max(ev$values[1L], 0) * 1e-8
        if(!any(keep)) next
        V <- ev$vectors[ ,keep, drop=FALSE]
        cvec <- V %*% (crossprod(V, b[n, ]) / ev$values[keep])
        cS[n] <- sum(cvec * S[n, ])
        cb[n] <- sum(cvec * b[n, ])
    }
    tau2 <- sigma2 - cb
    # not defined when the likelihood is fixed given the trait estimate (e.g., Rasch items that are
    # equally difficult)
    tau2[tau2 < 1e-6 * sigma2] <- NA
    (W - cS) / sqrt(tau2)
}
