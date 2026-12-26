# Discrete latent variables with person-level covariates (mdirt()). The probability that person i is in
# class q is proportional to exp(D[q,] %*% c + sum_k Theta[q,k] * X[i,] %*% beta[,k]), where c are the
# parameters of the group object. For ordinary latent classes Theta is an identity matrix, which gives a
# multinomial logit model with the last class as the reference

# design matrix for the group parameters, one row for each class
lr_discrete_design <- function(gp, nclass){
    if(!length(gp@structure)) return(rbind(diag(nclass - 1L), 0))
    D <- gp@structure
    D[nclass, ] <- 0
    D
}

# class probabilities (one row for each person)
lr_discrete_probs <- function(gp, Theta, mus){
    eta <- mus %*% t(Theta)
    eta <- t(t(eta) + as.vector(lr_discrete_design(gp, nrow(Theta)) %*% gp@par))
    P <- exp(eta - apply(eta, 1L, max))
    P / rowSums(P)
}

# posterior class probabilities given the responses
lr_discrete_posterior <- function(pars, Theta, prior, itemloc, fulldata, CUSTOM.IND){
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    lp <- fulldata %*% t(log(pmax(itemtrace, 1e-300))) + log(pmax(prior, 1e-300))
    P <- exp(lp - apply(lp, 1L, max))
    P / rowSums(P)
}

# which regression coefficients are estimated. With ordinary latent classes the intercepts of the
# classes are the regression intercepts, and otherwise the group parameters
lr_discrete_est <- function(lrPars, Theta){
    est <- matrix(lrPars@est, nrow(lrPars@beta), ncol(lrPars@beta))
    F <- ncol(Theta)
    est[1L, ] <- lr_is_classes(Theta)
    if(qr(cbind(1, Theta))$rank <= F) est[ , F] <- FALSE
    est
}

lr_is_classes <- function(Theta) nrow(Theta) == ncol(Theta) && all(Theta == diag(nrow(Theta)))

# derivatives of the complete-data log-likelihood with respect to c and beta (in this order)
lr_discrete_deriv <- function(gp, lrPars, Theta, posterior, w, estHess = TRUE){
    if(is.null(w)) w <- rep(1, nrow(posterior))
    w <- as.numeric(w)
    X <- lrPars@X
    U <- cbind(lr_discrete_design(gp, nrow(Theta)), Theta)
    nc <- length(gp@par)
    P <- lr_discrete_probs(gp, Theta=Theta, mus=X %*% lrPars@beta)
    resid <- w * (posterior - P) %*% U
    # columns of X that belong to each column of U, and positions in the parameter vector
    Xs <- c(rep(list(matrix(1, nrow(X))), nc), rep(list(X), ncol(Theta)))
    size <- sapply(Xs, ncol)
    index <- split(seq_len(sum(size)), rep(seq_along(size), size))
    grad <- unlist(lapply(seq_along(Xs), function(a) crossprod(Xs[[a]], resid[ , a])))
    hess <- NULL
    if(estHess){
        hess <- matrix(0, length(grad), length(grad))
        means <- P %*% U
        for(a in seq_along(Xs)){
            for(b in seq_len(a)){
                v <- as.vector(P %*% (U[ , a] * U[ , b])) - means[ , a] * means[ , b]
                hess[index[[a]], index[[b]]] <- -crossprod(Xs[[a]], w * v * Xs[[b]])
                hess[index[[b]], index[[a]]] <- t(hess[index[[a]], index[[b]]])
            }
        }
    }
    list(grad=grad, hess=hess, logLik=sum(w * posterior * log(pmax(P, 1e-300))))
}

# M-step: Newton-Raphson for c and beta given the posterior class probabilities
lr_discrete_update <- function(gp, lrPars, Theta, posterior, w, maxit = 10L, tol = 1e-8){
    est <- c(gp@est, lrPars@est)
    nc <- length(gp@par)
    set <- function(par){
        gp@par <- par[seq_len(nc)]
        lrPars@beta[] <- par[-seq_len(nc)]
        lr_discrete_deriv(gp, lrPars, Theta=Theta, posterior=posterior, w=w)
    }
    par <- c(gp@par, lrPars@par)
    cur <- set(par)
    for(it in seq_len(maxit)){
        if(!any(est)) break
        H <- -cur$hess[est, est, drop=FALSE]
        step <- try(solve(H, cur$grad[est]), silent=TRUE)
        if(is(step, 'try-error')) step <- as.vector(MPinv(H) %*% cur$grad[est])
        for(half in 0L:10L){
            new <- par
            new[est] <- par[est] + step / 2^half
            tmp <- set(new)
            if(is.finite(tmp$logLik) && tmp$logLik >= cur$logLik) break
        }
        if(!is.finite(tmp$logLik) || tmp$logLik < cur$logLik) break
        par <- new
        cur <- tmp
        if(max(abs(step)) < tol) break
    }
    list(group=par[seq_len(nc)], beta=par[-seq_len(nc)])
}

# class probabilities in the whole sample. With covariates the prior has one row for each person
lr_discrete_marginal <- function(mod, g = 1L){
    prior <- mod@Internals$Prior[[g]]
    if(!is.matrix(prior) || nrow(prior) != nrow(mod@Data$data)) return(prior)
    w <- fit_weights(mod)
    if(is.null(w)) w <- rep(1, nrow(prior))
    colSums(prior * as.numeric(w)) / sum(w)
}
