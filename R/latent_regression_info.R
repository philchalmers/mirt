# Information for the latent distribution of latent regression models, theta_i ~ N(X_i beta, Sigma).
# These replace the derivatives of an ordinary Gaussian group, which assume that all persons have
# the same latent mean.

# posterior means of each person, and the cross-products of theta - mus summed over persons
lr_moments <- function(pars, lrPars, Theta, prior, itemloc, fulldata, CUSTOM.IND, sw, mus){
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    cont.ind <- crm_cont_ind(pars)
    ret <- if(length(cont.ind))
        crm_EAPgroup(pars, itemtrace=itemtrace, fulldata=fulldata, Theta=Theta, prior=prior,
                     mu=mus, cont.ind=cont.ind)
        else .Call('EAPgroup', itemtrace, fulldata, Theta, prior, mus)
    nfact <- lrPars@nfact
    w <- if(is.null(sw)) rep(1, nrow(mus)) else as.numeric(sw)
    S <- matrix(0, nfact, nfact)
    S[lower.tri(S, TRUE)] <- colSums(w * ret[[2L]])
    S <- S + t(S) - diag(diag(S), nfact)
    list(resid=ret[[1L]] - mus, S=S, w=w)
}

# from a symmetric matrix of derivatives to the unique elements of Sigma
lr_unique_cov <- function(G) (2*G - diag(diag(G), nrow(G)))[lower.tri(G, TRUE)]

# complete-data gradient at the parameters in lrPars and gp
lr_complete_grad <- function(gp, lrPars, moments){
    inv <- solve(ExtractGroupPars(gp)$gcov)
    dsig <- (inv %*% moments$S %*% inv - sum(moments$w) * inv) / 2
    grad <- c(numeric(lrPars@nfact), lr_unique_cov(dsig))
    if(gp@any.prior)
        grad <- DerivativePriors(x=gp, grad=grad, hess=matrix(0, length(grad), length(grad)))$grad
    beta <- crossprod(lrPars@X, moments$w * moments$resid) %*% inv
    list(group=grad, beta=as.vector(beta))
}

# complete-data Hessian, including the cross-derivatives of Sigma and beta (cross; Sigma by row)
lr_complete_hess <- function(gp, lrPars, moments){
    nfact <- lrPars@nfact
    inv <- solve(ExtractGroupPars(gp)$gcov)
    np <- length(gp@par)
    group <- matrix(0, np, np)
    cross <- matrix(0, np, length(lrPars@par))
    XR <- crossprod(lrPars@X, moments$w * moments$resid)
    unique <- which(lower.tri(inv, TRUE), arr.ind=TRUE)
    for(i in seq_len(nrow(unique))){
        E <- matrix(0, nfact, nfact)
        E[unique[i, 1L], unique[i, 2L]] <- E[unique[i, 2L], unique[i, 1L]] <- 1
        dinv <- -inv %*% E %*% inv
        tmp <- dinv %*% moments$S %*% inv
        group[nfact + i, -seq_len(nfact)] <-
            lr_unique_cov((tmp + t(tmp) - sum(moments$w) * dinv) / 2)
        cross[nfact + i, ] <- as.vector(XR %*% dinv)
    }
    if(gp@any.prior) group <- DerivativePriors(x=gp, grad=numeric(np), hess=group)$hess
    list(group=group, cross=cross,
         beta=-kronecker(inv, crossprod(lrPars@X, moments$w * lrPars@X)))
}
