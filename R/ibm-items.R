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
