# ----------------------------------------------------------------
# Continuous response model (Samejima, 1973) in the parameterization of Wang and Zeng (1998).
# A response y in the open interval (L, U) is transformed to z = logit((y - L) / (U - L)), and
#   f(z | theta) = a / (alpha sqrt(2 pi)) exp(-a^2 / 2 (theta - b - z / alpha)^2),
# i.e., z | theta ~ N(alpha (theta - b), (alpha / a)^2), with a > 0 and alpha > 0. The bounds
# (default 0 and 1) are set with item_args = list(item = list(bounds = c(L, U))).
#
# Data: continuous responses have no categories. Each 'crm' item occupies three columns in the
# indicator matrices (fulldata/tabdata), of which only the first is used: it equals 1 when the
# response is observed. The transformed responses z (and the log-Jacobian of the transform) are
# stored in the item object, aligned with the rows of tabdata (rows are never collapsed into
# patterns when any item is continuous). The item's trace lines on the quadrature grid are all
# 1, and its person-specific densities enter the E-step directly (Estep.crm()). In return, the
# E-step fills the item's three expected-data columns with the sufficient statistics of its
# M-step at each quadrature node q,
#   n_q = sum_i w_iq o_i,   S1_q = sum_i w_iq o_i z_i,   S2_q = sum_i w_iq o_i z_i^2,
# where w_iq are the posterior weights and o_i indicates an observed response, so every place
# that copies an item's expected counts into x@dat hands the M-step what it needs.


# the (a, b, alpha) parameters of a crm item, which follow any fixed effect coefficients
crm_abalpha <- function(x){
    k <- x@nfixedeffects
    x@par[if(length(k)) k + 1:3 else 1:3]
}

setClass("crm", contains = 'AllItemsClass',
         representation = representation(z='numeric', logjac='numeric', bounds='numeric',
                                         squeeze_n='numeric'))

define_itemtype('crm', continuous=TRUE, unidimensional=TRUE, fixed_effects='mixedmirt',
                categories=function(x, ncat, args, itemname) 0L:2L,
                item_args=function(args, itemname) crm_args(args, itemname))

setMethod(
    f = "InitItem",
    signature = signature(x = 'crm'),
    definition = function(x, item){
        # placeholder; data-based values are set by crm_load_data()
        x@bounds <- item$args$bounds
        set_pars(x, par=c(a1=1, b=0, alpha=1), est=rep(TRUE, 3L), lbound=c(1e-8, -Inf, 1e-8))
    }
)

crm_args <- function(args, itemname){
    if(is.null(args)) args <- list()
    if(!is.list(args))
        stop(sprintf('item_args element for item %s must be a list', itemname), call.=FALSE)
    bad <- setdiff(names(args), c('bounds', 'squeeze'))
    if(length(bad) || (length(args) && is.null(names(args))))
        stop(sprintf('Invalid item_args element(s) for crm item %s: %s. Supported: bounds, squeeze',
                     itemname, paste(bad, collapse=', ')), call.=FALSE)
    bounds <- if(is.null(args$bounds)) c(0, 1) else args$bounds
    if(!is.numeric(bounds) || length(bounds) != 2L || any(!is.finite(bounds)) ||
       bounds[1L] >= bounds[2L])
        stop(sprintf('item_args bounds for item %s must be two finite values with lower < upper',
                     itemname), call.=FALSE)
    squeeze <- if(is.null(args$squeeze)) FALSE else args$squeeze
    if(!is.logical(squeeze) || length(squeeze) != 1L || is.na(squeeze))
        stop(sprintf('item_args squeeze for item %s must be TRUE or FALSE', itemname), call.=FALSE)
    list(bounds=as.numeric(bounds), squeeze=squeeze)
}

# transform the raw responses of one item to the logit scale; returns z and the log-Jacobian
# log|dz/dy| (NA where y is missing)
crm_transform <- function(y, args, itemname){
    L <- args$bounds[1L]
    U <- args$bounds[2L]
    u <- (y - L) / (U - L)
    obs <- !is.na(u)
    if(args$squeeze){
        n <- sum(obs)
        u <- (u * (n - 1) + .5) / n
    }
    out <- obs & (u <= 0 | u >= 1)
    if(any(out)){
        rows <- which(out)
        stop(sprintf(paste0('crm item %s has responses on or outside its bounds [%s, %s] in rows: %s. ',
                            'Change the bounds or use item_args = list(%s = list(squeeze = TRUE))'),
                     itemname, format(L), format(U),
                     paste(head(rows, 10L), collapse=', '),
                     itemname), call.=FALSE)
    }
    z <- qlogis(u)
    logjac <- -(log(U - L) + log(u) + log1p(-u))
    if(args$squeeze) logjac <- logjac + log((sum(obs) - 1) / sum(obs))
    list(z=z, logjac=logjac)
}

# replace the raw responses of continuous items by 0 (observed) or NA (missing) so that the
# rest of the data checks treat them as single-category columns; returns the modified data
# and the raw continuous responses (NA columns for discrete items)
crm_split_data <- function(data, itemtype){
    iscont <- rep_len(if(is.null(itemtype)) '' else itemtype, ncol(data)) %in%
        continuous_itemtypes()
    if(!any(iscont)) return(list(data=data, contdata=NULL))
    contdata <- matrix(NA_real_, nrow(data), ncol(data), dimnames=dimnames(data))
    contdata[, iscont] <- data[, iscont]
    data[, iscont] <- ifelse(is.na(data[, iscont]), NA, 0)
    list(data=data, contdata=contdata)
}

# start values from the observed z: with theta ~ N(0, 1), E(z) = -alpha b and
# Var(z) = alpha^2 (1 + 1 / a^2); taking half of the variance as explained (a = 1) gives
# alpha = sd(z) / sqrt(2) and b = -mean(z) / alpha
crm_start_values <- function(z){
    m <- mean(z, na.rm=TRUE)
    s <- sd(z, na.rm=TRUE)
    if(!is.finite(s) || s <= 0) s <- 1
    alpha <- s / sqrt(2)
    c(a1=1, b=-m / alpha, alpha=alpha)
}

# log-densities of the observed responses at each row of Theta (N x nrow(Theta)), including
# the log-Jacobian so that the likelihood is on the scale of the supplied responses. Missing
# responses contribute 0
crm_logdens <- function(x, Theta){
    p <- crm_abalpha(x)
    a <- p[1L]
    b <- p[2L]
    alpha <- p[3L]
    z <- x@z
    if(length(x@nfixedeffects) && x@nfixedeffects > 0L) z <- z - crm_eta(x)
    obs <- !is.na(z)
    ret <- matrix(0, length(z), nrow(Theta))
    if(!any(obs)) return(ret)
    dev <- outer(z[obs] / alpha, as.vector(Theta[, 1L]) - b, function(zz, tt) tt - zz)
    ret[obs, ] <- log(a) - log(alpha) - .5 * log(2 * pi) - .5 * a^2 * dev^2 + x@logjac[obs]
    ret
}

# fill the expected-data columns of the continuous items with their sufficient statistics,
# given posterior weights W (npat x nquad, already multiplied by the pattern frequencies)
crm_suffstats <- function(r1, W, pars, itemloc, cont.ind){
    for(i in cont.ind){
        z <- pars[[i]]@z
        obs <- !is.na(z)
        z[!obs] <- 0
        cols <- itemloc[i]:(itemloc[i] + 2L)
        r1[, cols] <- crossprod(W, cbind(as.numeric(obs), z, z^2))
    }
    r1
}

# expected complete-data log-likelihood from the sufficient statistics (nquad x 3), up to a
# constant
crm_complete_LL <- function(x, Theta, stats){
    p <- crm_abalpha(x)
    a <- p[1L]
    b <- p[2L]
    alpha <- p[3L]
    u <- as.vector(Theta[, 1L]) - b
    Q <- stats[, 1L] * u^2 - 2 * u * stats[, 2L] / alpha + stats[, 3L] / alpha^2
    sum(stats[, 1L]) * (log(a) - log(alpha)) - a^2 / 2 * sum(Q)
}

setMethod(
    f = "print",
    signature = signature(x = 'crm'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'crm'),
    definition = function(object){
        print(object)
    }
)

# the 'slope' passed to the summary and loading functions; scaled by 1.702 so that the
# standardized loading reported by summary() is the correlation between z and theta,
# alpha / sqrt(alpha^2 + (alpha / a)^2) = a / sqrt(1 + a^2)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'crm'),
    definition = function(x, include_fixed = TRUE){
        crm_abalpha(x)[1L] * 1.702
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'crm'),
    definition = function(x){
        p <- crm_abalpha(x)
        -p[2L] * p[3L]
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'crm'),
    definition = function(x){
        k <- x@nfixedeffects
        p <- crm_abalpha(x)
        par <- c(x@par[seq_len(k)], rlnorm(1L, 0, .3), rnorm(1L, p[2L], .5),
                 p[3L] * rlnorm(1L, 0, .2))
        x@par[x@est] <- par[x@est]
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'crm'),
    definition = function(x){
        stop('Null model not defined for crm items', call.=FALSE)
    }
)

# crm items have no category trace lines: computeItemtrace() uses constant columns during
# estimation, and the person-specific densities enter through Estep.crm()
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'crm', Theta = 'matrix'),
    definition = function(x, Theta, ...){
        stop(paste0('Trace lines are not defined for crm items; see expected.item() for ',
                    'the expected response'), call.=FALSE)
    }
)

# complete-data derivatives from the sufficient statistics in x@dat (nquad x 3). With
# u_q = theta_q - b and Q_q = n_q u_q^2 - 2 u_q S1_q / alpha + S2_q / alpha^2,
#   LL = sum_q n_q (log a - log alpha) - a^2 / 2 sum_q Q_q
setMethod(
    f = "Deriv",
    signature = signature(x = 'crm', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        p <- crm_abalpha(x)
        a <- p[1L]
        b <- p[2L]
        alpha <- p[3L]
        k <- x@nfixedeffects
        person <- k > 0L || length(offterm) > 1L
        if(person){
            # mixedmirt(): one row of Theta per person, and the fixed (X beta) and random
            # (offterm) effects shift the mean of z, so the statistics use z - eta
            z <- x@z - crm_eta(x, if(length(offterm) > 1L) offterm else 0)
            obs <- !is.na(z)
            z[!obs] <- 0
            n <- as.numeric(obs)
            S1 <- z
            S2 <- z^2
        } else {
            n <- x@dat[, 1L]
            S1 <- x@dat[, 2L]
            S2 <- x@dat[, 3L]
        }
        u <- as.vector(Theta[, 1L]) - b
        Q <- n * u^2 - 2 * u * S1 / alpha + S2 / alpha^2
        N <- sum(n)
        grad <- c(numeric(k),
                  N / a - a * sum(Q),
                  a^2 * sum(n * u - S1 / alpha),
                  -N / alpha - a^2 * sum(u * S1 / alpha^2 - S2 / alpha^3))
        H <- matrix(0, k + 3L, k + 3L)
        ind <- k + 1:3
        if(estHess){
            H[ind[1L], ind[1L]] <- -N / a^2 - sum(Q)
            H[ind[1L], ind[2L]] <- 2 * a * sum(n * u - S1 / alpha)
            H[ind[1L], ind[3L]] <- -2 * a * sum(u * S1 / alpha^2 - S2 / alpha^3)
            H[ind[2L], ind[2L]] <- -a^2 * N
            H[ind[2L], ind[3L]] <- a^2 * sum(S1) / alpha^2
            H[ind[3L], ind[3L]] <- N / alpha^2 + a^2 * sum(2 * u * S1 / alpha^3 - 3 * S2 / alpha^4)
        }
        if(k > 0L){
            # with r = theta - b - (z - eta) / alpha and eta = X beta + offterm,
            # dLL/dbeta = -a^2 / alpha sum r X
            X <- x@fixed.design
            if(nrow(X) == 1L) X <- X[rep(1L, length(n)), , drop=FALSE]
            r <- n * (u - S1 / alpha)
            grad[seq_len(k)] <- -a^2 / alpha * colSums(r * X)
            if(estHess){
                pb <- seq_len(k)
                H[pb, pb] <- -a^2 / alpha^2 * crossprod(X * n, X)
                H[pb, ind[1L]] <- -2 * a / alpha * colSums(r * X)
                H[pb, ind[2L]] <- a^2 / alpha * colSums(n * X)
                H[pb, ind[3L]] <- -a^2 * colSums((S1 / alpha^3 - r / alpha^2) * X)
            }
        }
        grad[!x@est] <- 0
        hess <- matrix(0, k + 3L, k + 3L)
        if(estHess && any(x@est)){
            H[lower.tri(H)] <- t(H)[lower.tri(H)]
            hess[x@est, x@est] <- H[x@est, x@est]
        }
        ret <- list(grad=grad, hess=hess)
        if(x@any.prior) ret <- DerivativePriors(x=x, grad=ret$grad, hess=ret$hess)
        ret
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'crm', Theta = 'matrix'),
    definition = function(x, Theta){
        stop('Not yet supported for crm items', call.=FALSE)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'crm', Theta = 'matrix'),
    definition = function(x, Theta){
        stop('Not yet supported for crm items', call.=FALSE)
    }
)

# E-step when continuous items are present. Rows of tabdata are persons, and the
# person-specific log-densities of the continuous items are added to the log-likelihood of
# the discrete responses at each node. Returns the same elements as the C++ E-step, with the
# continuous items' expected-data columns holding their sufficient statistics
Estep.crm <- function(pars, tabdata, freq, Theta, prior, itemloc, wmiss, itemtrace,
                      cont.ind, Etable = TRUE){
    LL <- tabdata %*% t(log(pmax(itemtrace, .Machine$double.xmin)))
    for(i in cont.ind)
        LL <- LL + crm_logdens(pars[[i]], Theta)
    LL <- if(is.matrix(prior)) LL + log(prior)
        else sweep(LL, 2L, log(prior), '+')
    m <- apply(LL, 1L, max)
    P <- exp(LL - m)
    s <- rowSums(P)
    logexpected <- log(s) + m
    expected <- pmax(exp(logexpected), .Machine$double.xmin)
    r1 <- matrix(0, ncol(LL), ncol(tabdata))
    r1g <- numeric(ncol(LL))
    if(Etable){
        W <- P * (freq / s)
        W[freq < .Machine$double.xmin, ] <- 0
        r1 <- crossprod(W, tabdata)
        r1g <- as.vector(crossprod(W, wmiss * rowSums(tabdata)))
        r1 <- crm_suffstats(r1, W, pars, itemloc, cont.ind)
    }
    list(r1=unname(r1), r1g=r1g, expected=expected, logexpected=logexpected)
}

crm_cont_ind <- function(pars){
    which(vapply(pars, function(x) class(x)[1L] == 'crm', logical(1L)))
}

# store the transformed responses in the continuous item objects and set data-based starting
# values (later replaced by any START, pars, or GenRandomPars input)
crm_load_data <- function(pars, contdata, item_args){
    itemnames <- colnames(contdata)
    for(i in seq_along(itemnames)){
        if(!is(pars[[i]], 'crm')) next
        args <- crm_args(item_args[[itemnames[i]]], itemnames[i])
        tr <- crm_transform(contdata[, i], args, itemnames[i])
        pars[[i]]@z <- tr$z
        pars[[i]]@logjac <- tr$logjac
        pars[[i]]@bounds <- args$bounds
        pars[[i]]@squeeze_n <- if(args$squeeze) sum(!is.na(contdata[, i])) else 0
        pars[[i]]@par[pars[[i]]@nfixedeffects + 1:3] <- crm_start_values(tr$z)
    }
    pars
}

# stop for post-estimation functions that do not yet support continuous items
crm_unsupported <- function(x, what){
    if(!is(x, 'AllModelClass')) return(invisible(NULL))
    if(any(x@Model$itemtype %in% continuous_itemtypes()))
        stop(sprintf('%s() is not yet supported for models with continuous itemtypes (e.g., \'crm\')',
                     what), call.=FALSE)
    invisible(NULL)
}

# MH-RM helpers --------------------------------------------------------------

# person-specific shift of the mean of z from item-level fixed effects (mixedmirt(), rows of
# x@fixed.design aligned with x@z) and random effects (offterm)
crm_eta <- function(x, offterm = 0){
    eta <- offterm
    k <- x@nfixedeffects
    if(length(k) && k > 0L)
        eta <- eta + as.vector(x@fixed.design %*% x@par[seq_len(k)])
    eta
}

# keep the responses of the rows in pick (one group) in the continuous items
crm_subset_rows <- function(pars, pick){
    for(i in crm_cont_ind(pars)){
        pars[[i]]@z <- pars[[i]]@z[pick]
        pars[[i]]@logjac <- pars[[i]]@logjac[pick]
    }
    pars
}

crm_restore_rows <- function(pars, orgpars){
    for(i in crm_cont_ind(pars)){
        pars[[i]]@z <- orgpars[[i]]@z
        pars[[i]]@logjac <- orgpars[[i]]@logjac
    }
    pars
}

# person-level sufficient statistics (N x 3) for the complete-data derivatives given one
# draw of theta per person, i.e., Deriv() with each person as a 'node'
crm_person_stats <- function(x){
    z <- x@z
    obs <- !is.na(z)
    z[!obs] <- 0
    cbind(as.numeric(obs), z, z^2)
}

# log-density of each person's response at their own theta (rows aligned)
crm_logdens_person <- function(x, Theta, offterm = 0){
    p <- crm_abalpha(x)
    a <- p[1L]
    b <- p[2L]
    alpha <- p[3L]
    z <- x@z - crm_eta(x, offterm)
    ret <- log(a) - log(alpha) - .5 * log(2 * pi) -
        .5 * a^2 * (Theta[, 1L] - b - z / alpha)^2 + x@logjac
    ret[is.na(z)] <- 0
    ret
}

# marginal log-likelihood of one group by fixed quadrature (continuous items require a
# unidimensional Gaussian latent trait)
crm_marginal_logLik <- function(pars, fulldata, pick, itemloc, CUSTOM.IND, quadpts = 121L,
                                mus = NULL){
    pars <- crm_subset_rows(pars, pick)
    gp <- ExtractGroupPars(pars[[length(pars)]])
    mu <- gp$gmeans[1L]
    s <- sqrt(gp$gcov[1L, 1L])
    if(is.null(mus)){
        Theta <- matrix(seq(mu - 6 * s, mu + 6 * s, length.out=quadpts))
        prior <- dnorm(Theta[, 1L], mu, s)
        prior <- prior / sum(prior)
    } else {
        # latent regression: person-specific prior means on a grid covering all of them
        Theta <- matrix(seq(min(mus) - 6 * s, max(mus) + 6 * s,
                            length.out=quadpts + ceiling(10 * diff(range(mus)) / s)))
        prior <- outer(mus, Theta[, 1L], function(m, t) dnorm(t, m, s))
        prior <- prior / rowSums(prior)
    }
    itemtrace <- computeItemtrace(pars, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    ret <- Estep.crm(pars, tabdata=fulldata, freq=rep(1, nrow(fulldata)), Theta=Theta,
                     prior=prior, itemloc=itemloc, wmiss=rep(1, nrow(fulldata)),
                     itemtrace=itemtrace, cont.ind=crm_cont_ind(pars), Etable=FALSE)
    sum(ret$logexpected)
}

# Latent regression helper ----------------------------------------------------

# R version of the C++ EAPgroup() used by the latent regression M-step when continuous items
# are present: person-specific posterior means and E[(theta - mu_i)^2] given the per-person
# prior weights (N x nquad). Continuous items require nfact == 1
crm_EAPgroup <- function(pars, itemtrace, fulldata, Theta, prior, mu, cont.ind){
    LL <- log(pmax(prior, .Machine$double.xmin)) +
        fulldata %*% t(log(pmax(itemtrace, .Machine$double.xmin)))
    for(i in cont.ind)
        LL <- LL + crm_logdens(pars[[i]], Theta)
    P <- exp(LL - apply(LL, 1L, max))
    P <- P / rowSums(P)
    theta <- as.vector(Theta[, 1L])
    scores <- as.vector(P %*% theta)
    vars <- as.vector(P %*% theta^2) - scores^2 + (scores - mu[, 1L])^2
    list(scores=matrix(scores), scores2=matrix(vars))
}

# marginal log-likelihood of mixedmirt() models with continuous items and random effects.
# As in calcLogLik(), the random effects are drawn from their estimated distributions and the
# person likelihoods are averaged over the draws; within each draw the latent trait is
# integrated out with adaptive Gauss-Hermite quadrature centred on each person's posterior
# (Monte Carlo over theta is very noisy because continuous responses are so informative)
crm_mixed_logLik <- function(pars, fulldata, itemloc, CUSTOM.IND, random, lrPars, lr.random,
                             draws, nGH = 21L){
    J <- length(pars) - 1L
    N <- nrow(fulldata)
    gp <- ExtractGroupPars(pars[[J + 1L]])
    sig <- sqrt(gp$gcov[1L, 1L])
    mu0 <- if(.hasSlot(lrPars, 'beta')) as.vector(lrPars@X %*% lrPars@beta)
        else rep(gp$gmeans[1L], N)
    cont <- crm_cont_ind(pars)
    anydisc <- length(cont) < J
    ll_fun <- function(theta, ot){
        ll <- matrix(0, N, ncol(theta))
        if(anydisc){
            for(q in seq_len(ncol(theta))){
                it <- computeItemtrace(pars, Theta=theta[, q, drop=FALSE], itemloc=itemloc,
                                       offterm=ot, CUSTOM.IND=CUSTOM.IND)
                ll[, q] <- rowSums(fulldata * log(pmax(it, .Machine$double.xmin)))
            }
        }
        for(i in cont){
            x <- pars[[i]]
            p <- crm_abalpha(x)
            z <- x@z - crm_eta(x, if(nrow(ot) > 1L) ot[, i] else 0)
            obs <- !is.na(z)
            dev <- theta[obs, , drop=FALSE] - p[2L] - z[obs] / p[3L]
            ll[obs, ] <- ll[obs, ] + log(p[1L]) - log(p[3L]) - .5 * log(2 * pi) -
                .5 * p[1L]^2 * dev^2 + x@logjac[obs]
        }
        ll
    }
    row_lse <- function(M){
        m <- apply(M, 1L, max)
        m + log(rowSums(exp(M - m)))
    }
    # centre and spread of each person's posterior, with the random effects at their last
    # MH-RM draws
    ot0 <- if(length(random)) OffTerm(random, J=J, N=N) else matrix(0, 1L, J)
    g <- seq(-6, 6, length.out=121L)
    theta <- outer(mu0, sig * g, '+')
    lp <- ll_fun(theta, ot0) + matrix(dnorm(g, log=TRUE), N, length(g), byrow=TRUE)
    w <- exp(lp - apply(lp, 1L, max))
    w <- w / rowSums(w)
    m <- rowSums(w * theta)
    s <- pmax(sqrt(pmax(rowSums(w * theta^2) - m^2, 0)) * 1.5, sig * 12 / 120)
    gh <- crm_gauss_hermite(nGH)
    LL <- matrix(0, N, draws)
    for(d in seq_len(draws)){
        mus <- mu0
        if(length(lr.random)){
            for(i in seq_along(lr.random)){
                mat <- matrix(0, lr.random[[i]]@ndim, lr.random[[i]]@ndim)
                mat[lower.tri(mat, TRUE)] <- lr.random[[i]]@par
                mat <- makeSymMat(mat)
                mus <- mus + mirt_rmvnorm(nrow(lr.random[[i]]@drawvals),
                                          sigma=mat)[lr.random[[i]]@mtch]
            }
        }
        ot <- matrix(0, 1L, J)
        if(length(random)){
            for(i in seq_along(random)){
                mat <- matrix(0, random[[i]]@ndim, random[[i]]@ndim)
                mat[lower.tri(mat, TRUE)] <- random[[i]]@par
                mat <- makeSymMat(mat)
                random[[i]]@drawvals <- mirt_rmvnorm(nrow(random[[i]]@drawvals), sigma=mat)
            }
            ot <- OffTerm(random, J=J, N=N)
        }
        theta <- m + outer(s, gh$x)
        lw <- matrix(log(gh$w) - dnorm(gh$x, log=TRUE), N, nGH, byrow=TRUE) + log(s) +
            dnorm(theta, mus, sig, log=TRUE)
        LL[, d] <- row_lse(ll_fun(theta, ot) + lw)
    }
    person <- row_lse(LL) - log(draws)
    list(logLik=sum(person), SElogLik=sqrt(var(person) / draws))
}

# ----------------------------------------------------------------
# Post-estimation support for continuous response (crm) items: latent trait scoring,
# information, expected responses, and simulation. crm items have no category trace lines, so
# these functions work with the person-specific densities of the continuous responses instead.
#
# Under the crm, z | theta ~ N(alpha (theta - b), (alpha / a)^2), so the Fisher information for
# theta is the constant a^2, and the conditional quantiles of the response are available in
# closed form on the logit scale.

# expected response E(y | theta) and, optionally, Var(y | theta) on the scale of the raw
# responses, y = L + (U - L) plogis(z), by Gauss-Hermite quadrature over z
crm_expected <- function(x, Theta, include.var = FALSE, nGH = 61L){
    p <- crm_abalpha(x)
    a <- p[1L]
    b <- p[2L]
    alpha <- p[3L]
    L <- x@bounds[1L]
    U <- x@bounds[2L]
    gh <- crm_gauss_hermite(nGH)
    mu <- alpha * (as.vector(Theta[, 1L]) - b)
    s <- alpha / a
    u <- plogis(outer(mu, s * gh$x, '+'))
    m1 <- as.vector(u %*% gh$w)
    E <- L + (U - L) * m1
    if(include.var){
        m2 <- as.vector(u^2 %*% gh$w)
        return(list(E=E, VAR=(U - L)^2 * pmax(m2 - m1^2, 0)))
    }
    E
}

# nodes and weights for integrals against the standard normal density
crm_gauss_hermite <- function(n){
    i <- seq_len(n - 1L)
    J <- matrix(0, n, n)
    J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i / 2)
    e <- eigen(J, symmetric=TRUE)
    list(x=sqrt(2) * e$values, w=e$vectors[1L, ]^2)
}

# conditional quantiles of the raw response
crm_quantile <- function(x, Theta, p){
    pars <- crm_abalpha(x)
    a <- pars[1L]
    b <- pars[2L]
    alpha <- pars[3L]
    L <- x@bounds[1L]
    U <- x@bounds[2L]
    z <- alpha * (as.vector(Theta[, 1L]) - b) + qnorm(p) * alpha / a
    L + (U - L) * plogis(z)
}

# transform new raw responses (e.g., from fscores(response.pattern)) with the bounds and
# squeeze settings used when the item was estimated
crm_transform_item <- function(x, y){
    args <- list(bounds=x@bounds, squeeze=FALSE)
    if(length(x@squeeze_n) && x@squeeze_n > 0){
        L <- x@bounds[1L]
        U <- x@bounds[2L]
        n <- x@squeeze_n
        y <- L + (U - L) * (((y - L) / (U - L)) * (n - 1) + .5) / n
        tr <- crm_transform(y, args, 'response.pattern')
        tr$logjac <- tr$logjac + log((n - 1) / n)
        return(tr)
    }
    crm_transform(y, args, 'response.pattern')
}

# Scoring --------------------------------------------------------------------

# log-likelihood of each person's responses at each node of a grid (N x nrow(Theta))
crm_grid_LL <- function(pars, tabdata, Theta, itemloc, CUSTOM.IND, item_weights_long,
                        item_weights){
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    logtrace <- t(log(pmax(itemtrace, .Machine$double.xmin))) * item_weights_long
    LL <- tabdata %*% logtrace
    for(i in crm_cont_ind(pars))
        LL <- LL + item_weights[i] * crm_logdens(pars[[i]], Theta)
    LL
}

# log-likelihood of each person's responses at their own theta (persons in idx)
crm_person_LL <- function(pars, tabdata, theta, idx, itemloc, CUSTOM.IND, item_weights_long,
                          item_weights){
    Theta <- matrix(theta)
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    itemtrace <- t(t(log(pmax(itemtrace, .Machine$double.xmin))) * item_weights_long)
    LL <- rowSums(tabdata[idx, , drop=FALSE] * itemtrace)
    for(i in crm_cont_ind(pars)){
        x <- pars[[i]]
        z <- x@z[idx]
        obs <- !is.na(z)
        p <- crm_abalpha(x)
        ll <- log(p[1L]) - log(p[3L]) - .5 * log(2 * pi) -
            .5 * p[1L]^2 * (theta - p[2L] - z / p[3L])^2 + x@logjac[idx]
        LL[obs] <- LL[obs] + item_weights[i] * ll[obs]
    }
    LL
}

# test information of each person's observed items at their own theta
crm_person_info <- function(pars, tabdata, theta, idx, itemloc){
    J <- length(itemloc) - 1L
    info <- numeric(length(theta))
    Theta <- matrix(theta)
    for(i in seq_len(J)){
        obs <- rowSums(tabdata[idx, itemloc[i]:(itemloc[i + 1L] - 1L), drop=FALSE]) > 0
        if(!any(obs)) next
        info[obs] <- info[obs] + iteminfo(pars[[i]], Theta[obs, , drop=FALSE])
    }
    info
}

# maximize fn(theta, idx) separately for each person with Newton-Raphson steps on numerical
# derivatives, halving steps that decrease the objective. Returns the estimates, the second
# derivative at the solution, and a convergence code (1 = converged)
crm_newton <- function(fn, start, max_theta, maxit = 100L, tol = 1e-6){
    theta <- start
    N <- length(theta)
    conv <- !is.finite(theta)
    h <- 1e-4
    f0 <- rep(NA_real_, N)
    idx <- which(!conv)
    if(length(idx)) f0[idx] <- fn(theta[idx], idx)
    for(iter in seq_len(maxit)){
        idx <- which(!conv)
        if(!length(idx)) break
        th <- theta[idx]
        fp <- fn(th + h, idx)
        fm <- fn(th - h, idx)
        g <- (fp - fm) / (2 * h)
        H <- (fp - 2 * f0[idx] + fm) / h^2
        step <- ifelse(H < 0, -g / H, sign(g) * .5)
        step <- pmax(pmin(step, 1), -1)
        for(k in seq_len(20L)){
            new <- pmax(pmin(th + step, max_theta), -max_theta)
            fnew <- fn(new, idx)
            bad <- !is.finite(fnew) | fnew < f0[idx] - 1e-10
            if(!any(bad)) break
            step[bad] <- step[bad] / 2
        }
        bad <- !is.finite(fnew) | fnew < f0[idx] - 1e-10
        new[bad] <- th[bad]
        fnew[bad] <- f0[idx][bad]
        theta[idx] <- new
        f0[idx] <- fnew
        conv[idx] <- abs(new - th) < tol | bad
    }
    code <- ifelse(conv, 1L, 4L)
    hh <- 1e-3
    H <- rep(NA_real_, N)
    idx <- which(is.finite(theta))
    if(length(idx)){
        f0 <- fn(theta[idx], idx)
        H[idx] <- (fn(theta[idx] + hh, idx) - 2 * f0 + fn(theta[idx] - hh, idx)) / hh^2
    }
    list(theta=theta, hess=H, code=code)
}

# latent trait estimates for one group of a model containing continuous items. tabdata holds
# the indicator data of the group's rows, and the continuous items' responses are aligned with
# them. Returns a list with the estimates (N x 1), standard errors, and convergence codes
crm_score_group <- function(pars, tabdata, itemloc, CUSTOM.IND, method, mu, sigma, quadpts,
                            theta_lim, item_weights, max_theta, custom_den = NULL,
                            custom_theta = NULL, plausible.draws = 0L, plausible.type = 'normal',
                            ...){
    K <- diff(itemloc)
    item_weights_long <- rep(item_weights, K)
    N <- nrow(tabdata)
    empty <- rowSums(tabdata) == 0
    Theta <- if(is.null(custom_theta)) matrix(seq(theta_lim[1L], theta_lim[2L], length.out=quadpts))
        else as.matrix(custom_theta)
    if(ncol(Theta) != 1L)
        stop('custom_theta must have one column for models with crm items', call.=FALSE)
    theta <- as.vector(Theta)
    mu <- rep_len(as.vector(mu), N)
    sd <- sqrt(as.numeric(sigma))
    logprior <- if(!is.null(custom_den)){
        lp <- log(pmax(as.vector(custom_den(Theta, mean=mu[1L], sigma=as.matrix(sigma))),
                       .Machine$double.xmin))
        matrix(lp, N, length(theta), byrow=TRUE)
    } else outer(mu, theta, function(m, t) dnorm(t, m, sd, log=TRUE))
    LL <- crm_grid_LL(pars, tabdata=tabdata, Theta=Theta, itemloc=itemloc,
                      CUSTOM.IND=CUSTOM.IND, item_weights_long=item_weights_long,
                      item_weights=item_weights)
    LP <- LL + logprior
    P <- exp(LP - apply(LP, 1L, max))
    P <- P / rowSums(P)
    eap <- as.vector(P %*% theta)
    eap_se <- sqrt(pmax(as.vector(P %*% theta^2) - eap^2, 0))
    if(plausible.draws > 0L){
        draws <- vector('list', plausible.draws)
        if(plausible.type == 'MH'){
            # exact draws from the (unidimensional) posterior by inverse-CDF sampling on the
            # grid, with uniform jitter within each grid cell
            cP <- t(apply(P, 1L, cumsum))
            delta <- if(length(theta) > 1L) mean(diff(theta)) else 0
            for(d in seq_len(plausible.draws)){
                u <- runif(N)
                pick <- rowSums(cP < u) + 1L
                pick <- pmin(pick, length(theta))
                draws[[d]] <- theta[pick] + runif(N, -delta / 2, delta / 2)
            }
        } else {
            fs <- if(method == 'EAP') list(theta=eap, se=eap_se)
                else crm_score_group(pars, tabdata=tabdata, itemloc=itemloc,
                                     CUSTOM.IND=CUSTOM.IND, method=method, mu=mu, sigma=sigma,
                                     quadpts=quadpts, theta_lim=theta_lim,
                                     item_weights=item_weights, max_theta=max_theta,
                                     custom_den=custom_den, custom_theta=custom_theta)
            for(d in seq_len(plausible.draws))
                draws[[d]] <- rnorm(N, fs$theta, fs$se)
        }
        for(d in seq_len(plausible.draws))
            draws[[d]][empty] <- NA
        return(draws)
    }
    if(method == 'EAP'){
        est <- eap
        se <- eap_se
        code <- rep(1L, N)
    } else {
        fn <- switch(method,
                     MAP=function(th, idx){
                         lp <- if(!is.null(custom_den))
                             log(pmax(as.vector(custom_den(matrix(th), mean=mu[1L],
                                                           sigma=as.matrix(sigma))),
                                      .Machine$double.xmin))
                         else dnorm(th, mu[idx], sd, log=TRUE)
                         crm_person_LL(pars, tabdata, th, idx, itemloc, CUSTOM.IND,
                                       item_weights_long, item_weights) + lp
                     },
                     ML=function(th, idx)
                         crm_person_LL(pars, tabdata, th, idx, itemloc, CUSTOM.IND,
                                       item_weights_long, item_weights),
                     WLE=function(th, idx)
                         crm_person_LL(pars, tabdata, th, idx, itemloc, CUSTOM.IND,
                                       item_weights_long, item_weights) +
                         .5 * log(crm_person_info(pars, tabdata, th, idx, itemloc)),
                     stop(sprintf('method = \'%s\' is not supported for models with crm items',
                                  method), call.=FALSE))
        start <- eap
        start[empty] <- NA
        opt <- crm_newton(fn, start=start, max_theta=max_theta)
        est <- opt$theta
        se <- rep(NA_real_, N)
        ok <- !is.na(opt$hess) & opt$hess < 0
        se[ok] <- 1 / sqrt(-opt$hess[ok])
        code <- opt$code
        if(method %in% c('ML', 'WLE')){
            # estimates that run into the max_theta bound diverged (e.g., all discrete
            # responses in the extreme category and no continuous responses)
            diverged <- is.finite(est) & abs(est) > .95 * max_theta
            est[diverged] <- Inf * sign(est[diverged])
            se[diverged] <- NA
            code[diverged] <- 1L
        }
    }
    est[empty] <- se[empty] <- NA
    list(theta=est, se=se, code=code)
}

# the group pieces needed for scoring: item objects with the group's continuous responses,
# indicator data, prior mean(s), and variance
crm_group_info <- function(object, g, gmean = NULL, gcov = NULL){
    if(is(object, 'MultipleGroupClass')){
        pars <- object@ParObjects$pars[[g]]@ParObjects$pars
        pick <- object@Data$group == object@Data$groupNames[g]
        pars <- crm_subset_rows(pars, pick)
        tabdata <- object@Data$fulldata[[g]]
    } else {
        pars <- object@ParObjects$pars
        tabdata <- object@Data$fulldata[[1L]]
    }
    gp <- ExtractGroupPars(pars[[length(pars)]])
    mu <- gp$gmeans[1L]
    lrPars <- object@ParObjects$lrPars
    if(!is(object, 'MultipleGroupClass') && .hasSlot(lrPars, 'beta'))
        mu <- as.vector(lrPars@X %*% lrPars@beta)
    if(!is.null(gmean)) mu <- gmean
    sigma <- if(!is.null(gcov)) gcov else gp$gcov
    list(pars=pars, tabdata=tabdata, mu=mu, sigma=sigma)
}

# fscores() for models with continuous items. The latent trait is unidimensional and every
# row of the data is its own response pattern, so the estimates are computed per person
fscores_crm <- function(object, method, full.scores, response.pattern,
                        append_response.pattern, plausible.draws, plausible.type, quadpts,
                        item_weights, returnER, T_as_X, mean, cov, verbose, full.scores.SE,
                        theta_lim, MI, return.acov, custom_den, custom_theta, expected.info,
                        max_theta, covdata, ...){
    dots <- list(...)
    if(is(object, 'MixedClass') || is(object, 'MixtureClass') || is(object, 'DiscreteClass'))
        stop('fscores() for crm items only supports mirt() and multipleGroup() models',
             call.=FALSE)
    if(method == 'WML') method <- 'WLE'
    if(!(method %in% c('EAP', 'MAP', 'ML', 'WLE', 'plausible')))
        stop(sprintf('method = \'%s\' is not supported for models with crm items %s', method,
                     '(use EAP, MAP, ML, WLE, or plausible)'), call.=FALSE)
    for(arg in c('QMC', 'AQ', 'use_dentype_estimate'))
        if(isTRUE(dots[[arg]]))
            stop(sprintf('%s = TRUE is not supported for models with crm items', arg),
                 call.=FALSE)
    if(method == 'plausible'){
        plausible.draws <- 1L
        method <- 'EAP'
    }
    if(plausible.draws > 0L && !(plausible.type %in% c('normal', 'MH')))
        stop('plausible.type not supported', call.=FALSE)
    if(return.acov && MI > 0)
        stop('simultaneous impute and return.acov option not supported', call.=FALSE)
    if(is.null(quadpts)) quadpts <- 121L
    CUSTOM.IND <- object@Internals$CUSTOM.IND
    itemloc <- object@Model$itemloc
    J <- length(itemloc) - 1L
    if(!is.null(response.pattern)){
        if(is(object, 'MultipleGroupClass'))
            stop('response.pattern input cannot be used with multiple-group models', call.=FALSE)
        if(.hasSlot(object@ParObjects$lrPars, 'beta'))
            stop('response.pattern input is not supported for latent regression models with crm items',
                 call.=FALSE)
        if(is.data.frame(response.pattern)) response.pattern <- as.matrix(response.pattern)
        if(!is.matrix(response.pattern)) response.pattern <- matrix(response.pattern, 1L)
        if(ncol(response.pattern) != J)
            stop('response.pattern must have one column per item', call.=FALSE)
        colnames(response.pattern) <- extract.mirt(object, 'itemnames')
        pars <- object@ParObjects$pars
        tabdata <- crm_tabdata(object, response.pattern, pars)
        for(i in crm_cont_ind(pars)){
            tr <- crm_transform_item(pars[[i]], response.pattern[, i])
            pars[[i]]@z <- tr$z
            pars[[i]]@logjac <- tr$logjac
        }
        gp <- ExtractGroupPars(pars[[J + 1L]])
        mu <- if(is.null(mean)) gp$gmeans[1L] else mean
        sigma <- if(is.null(cov)) gp$gcov else cov
        res <- crm_score_group(pars, tabdata=tabdata, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                               method=method, mu=mu, sigma=sigma, quadpts=quadpts,
                               theta_lim=theta_lim, item_weights=item_weights,
                               max_theta=max_theta, custom_den=custom_den,
                               custom_theta=custom_theta, plausible.draws=plausible.draws,
                               plausible.type=plausible.type)
        if(plausible.draws > 0L){
            res <- lapply(res, function(x) matrix(x, dimnames=list(NULL, 'F1')))
            return(if(plausible.draws == 1L) res[[1L]] else res)
        }
        if(expected.info){
            fin <- is.finite(res$theta)
            res$se[fin] <- 1 / sqrt(testinfo(object, res$theta[fin]))
        }
        if(return.acov)
            return(lapply(res$se, function(s) matrix(s^2)))
        ret <- cbind(F1=res$theta, SE_F1=res$se)
        if(append_response.pattern) ret <- cbind(response.pattern, ret)
        return(as.mirt_matrix(ret))
    }
    ngroups <- if(is(object, 'MultipleGroupClass')) object@Data$ngroups else 1L
    group <- if(ngroups > 1L) object@Data$group else rep(1L, nrow(object@Data$data))
    groupNames <- if(ngroups > 1L) object@Data$groupNames else 1L
    nMI <- max(MI, 1L)
    if(MI > 0){
        if(length(object@vcov) == 1L)
            stop('Stop an information matrix must be computed for imputations', call.=FALSE)
        if(!object@OptimInfo$secondordertest)
            stop('Information matrix is not positive definite', call.=FALSE)
        imputenums <- as.numeric(sapply(colnames(object@vcov), function(x)
            strsplit(x, split='\\.')[[1L]][2L]))
        pre.ev <- eigen(object@vcov)
    }
    N <- nrow(object@Data$data)
    est_list <- se_list <- vector('list', nMI)
    draws <- NULL
    code <- rep(1L, N)
    for(mi in seq_len(nMI)){
        est <- se <- rep(NA_real_, N)
        if(plausible.draws > 0L)
            draws <- replicate(plausible.draws, rep(NA_real_, N), simplify=FALSE)
        infos <- lapply(seq_len(ngroups), function(g)
            crm_group_info(object, g, gmean=if(ngroups > 1L) mean[[g]] else mean,
                           gcov=if(ngroups > 1L) cov[[g]] else cov))
        if(MI > 0){
            # one draw of the parameters for all groups, so that equality constraints hold
            allpars <- do.call(c, lapply(infos, function(x) x$pars))
            while(TRUE){
                ipars <- try(imputePars(pars=allpars, imputenums=imputenums,
                                        constrain=object@Model$constrain, pre.ev=pre.ev),
                             silent=TRUE)
                if(!is(ipars, 'try-error') &&
                   all(vapply(ipars[crm_cont_ind(ipars)], function(x) all(crm_abalpha(x)[c(1L, 3L)] > 0),
                              logical(1L)))) break
            }
            for(g in seq_len(ngroups))
                infos[[g]]$pars <- ipars[(g - 1L) * (J + 1L) + seq_len(J + 1L)]
        }
        for(g in seq_len(ngroups)){
            info <- infos[[g]]
            pars <- info$pars
            rows <- which(group == groupNames[g])
            res <- crm_score_group(pars, tabdata=info$tabdata, itemloc=itemloc,
                                   CUSTOM.IND=CUSTOM.IND, method=method, mu=info$mu,
                                   sigma=info$sigma, quadpts=quadpts, theta_lim=theta_lim,
                                   item_weights=item_weights, max_theta=max_theta,
                                   custom_den=custom_den, custom_theta=custom_theta,
                                   plausible.draws=plausible.draws,
                                   plausible.type=plausible.type)
            if(plausible.draws > 0L){
                for(d in seq_len(plausible.draws)) draws[[d]][rows] <- res[[d]]
                next
            }
            est[rows] <- res$theta
            se[rows] <- res$se
            code[rows] <- res$code
        }
        if(plausible.draws > 0L) break
        est_list[[mi]] <- matrix(est)
        se_list[[mi]] <- matrix(se)
    }
    completely_missing <- extract.mirt(object, 'completely_missing')
    leave_missing <- isTRUE(dots$leave_missing)
    if(plausible.draws > 0L){
        draws <- lapply(draws, function(x){
            x <- matrix(x, dimnames=list(NULL, 'F1'))
            if(!leave_missing) x <- add_completely.missing_back(x, completely_missing)
            x
        })
        return(if(plausible.draws == 1L) draws[[1L]] else draws)
    }
    if(MI > 0){
        tmp <- averageMI(est_list, se_list, as.data.frame=FALSE)
        est <- as.vector(tmp[[1L]])
        se <- as.vector(tmp[[2L]])
    }
    if(expected.info){
        if(ngroups > 1L)
            stop('expected.info is not supported for multiple-group models with crm items',
                 call.=FALSE)
        fin <- is.finite(est)
        se[fin] <- 1 / sqrt(testinfo(object, est[fin]))
    }
    if(any(is.na(est) & !is.nan(est)))
        warning('NAs returned for response patterns with no data. Consider removing',
                call.=FALSE)
    if(returnER || (!full.scores && verbose)){
        fin <- is.finite(est)
        T <- est[fin]
        E <- se[fin]
        reliability <- if(T_as_X) 1 - mean(E^2) / var(T) else var(T) / (var(T) + mean(E^2))
        names(reliability) <- 'F1'
        if(returnER) return(reliability)
        cat("\nMethod: ", method)
        cat("\n\nEmpirical Reliability:\n\n")
        print(round(reliability, 4))
    }
    if(return.acov){
        ret <- lapply(se, function(s) matrix(s^2))
        names(ret) <- seq_along(ret)
        return(ret)
    }
    scores <- matrix(est, dimnames=list(NULL, 'F1'))
    SEscores <- matrix(se, dimnames=list(NULL, 'SE_F1'))
    if(!full.scores){
        ret <- cbind(crm_raw_data(object), scores, SEscores)
        return(as.mirt_matrix(ret))
    }
    if(full.scores.SE) scores <- cbind(scores, SEscores)
    if(!leave_missing){
        scores <- add_completely.missing_back(scores, completely_missing)
        code <- as.vector(add_completely.missing_back(matrix(code), completely_missing))
    }
    if(any(na.omit(code) != 1L)){
        whc <- which(code != 1L)
        attr(scores, 'converge_info_code') <- code
        warning(paste0("The following factor score estimates failed to converge successfully:\n    ",
                       paste0(whc, collapse=',')), call.=FALSE)
        attr(scores, 'failed2converge') <- whc
    }
    as.mirt_matrix(scores)
}

# data with the raw responses of the continuous items (rows of the estimation data)
crm_raw_data <- function(object){
    dat <- object@Data$data
    cont <- object@Data$contdata
    if(is.null(cont)) return(dat)
    iscont <- object@Model$itemtype %in% continuous_itemtypes()
    storage.mode(dat) <- 'double'
    dat[, iscont] <- cont[, iscont]
    dat
}

# indicator data for new response patterns (raw values, continuous items included)
crm_tabdata <- function(object, response.pattern, pars){
    K <- extract.mirt(object, 'K')
    mins <- extract.mirt(object, 'mins')
    itemloc <- object@Model$itemloc
    tabdata <- matrix(0L, nrow(response.pattern), sum(K))
    for(i in seq_along(K)){
        y <- response.pattern[, i]
        if(is(pars[[i]], 'crm')){
            tabdata[!is.na(y), itemloc[i]] <- 1L
            next
        }
        y <- y - mins[i]
        if(any(!is.na(y) & !(y %in% (seq_len(K[i]) - 1L))))
            stop(sprintf('response.pattern contains invalid categories for item %d', i),
                 call.=FALSE)
        obs <- which(!is.na(y))
        tabdata[cbind(obs, itemloc[i] + y[obs])] <- 1L
    }
    tabdata
}

# Plots ----------------------------------------------------------------------

# itemplot() for a crm item. items is a list with the item object of each group
crm_itemplot <- function(object, item, type, theta_lim, npts, CE, CEalpha, CEdraws,
                         auto.key, par.strip.text, par.settings, main = NULL,
                         add.ylab2 = TRUE, ...){
    multi <- is(object, 'MultipleGroupClass')
    gnames <- if(multi) object@Data$groupNames else 'all'
    items <- lapply(seq_along(gnames), function(g)
        if(multi) extract.item(object, item, group=g) else extract.item(object, item))
    iname <- extract.mirt(object, 'itemnames')[item]
    Theta <- matrix(seq(theta_lim[1L], theta_lim[2L], length.out=npts))
    if(!(type %in% c('trace', 'score', 'info', 'SE', 'infoSE', 'infotrace')))
        stop(sprintf('type = \'%s\' is not supported for crm items', type), call.=FALSE)
    if(type == 'infotrace') type <- 'info'
    bounds <- items[[1L]]@bounds
    ybump <- diff(bounds) / 15
    dat <- do.call(rbind, lapply(seq_along(gnames), function(g){
        x <- items[[g]]
        data.frame(Theta=Theta[, 1L], score=crm_expected(x, Theta),
                   info=iteminfo(x, Theta), group=gnames[g])
    }))
    dat$SE <- 1 / sqrt(dat$info)
    dat$group <- factor(dat$group, levels=gnames)
    if(type == 'trace'){
        if(is.null(main))
            main <- paste('Conditional Response Distribution for Item', item)
        probs <- c(.1, .25, .5, .75, .9)
        labs <- c('10%', '25%', '50%', '75%', '90%', 'E(y)')
        dat2 <- do.call(rbind, lapply(seq_along(gnames), function(g){
            x <- items[[g]]
            q <- sapply(probs, function(p) crm_quantile(x, Theta, p))
            data.frame(Theta=Theta[, 1L], y=c(as.vector(q), crm_expected(x, Theta)),
                       stat=factor(rep(labs, each=nrow(Theta)), levels=labs), group=gnames[g])
        }))
        dat2$group <- factor(dat2$group, levels=gnames)
        form <- if(multi) y ~ Theta | group else y ~ Theta
        return(xyplot(form, dat2, groups=dat2$stat, type='l',
                      lty=c(3, 2, 1, 2, 3, 1), lwd=c(1, 1, 1, 1, 1, 2),
                      col=c(rep('#0080ff', 5), 'red'),
                      ylim=c(bounds[1L] - ybump, bounds[2L] + ybump), main=main,
                      xlab=expression(theta), ylab=paste0(iname, ' response'),
                      auto.key=FALSE, par.strip.text=par.strip.text,
                      par.settings=par.settings, ...))
    }
    if(CE){
        if(multi) stop('CE = TRUE is not supported for multiple-group crm item plots', call.=FALSE)
        x <- items[[1L]]
        if(!length(x@SEpar)) stop('Must calculate the information matrix first.', call.=FALSE)
        parnums <- as.numeric(do.call(rbind, strsplit(colnames(object@vcov), '\\.'))[, 2L])
        pn <- x@parnum[x@est]
        constrain <- object@Model$constrain
        for(con in constrain)
            pn[pn %in% con] <- con[1L]
        pick <- match(pn, parnums)
        V <- object@vcov[pick, pick, drop=FALSE]
        V <- (V + t(V)) / 2
        delta <- mirt_rmvnorm(CEdraws, mean=x@par[x@est], sigma=V)
        dens <- mirt_dmvnorm(delta, x@par[x@est], V)
        cut <- quantile(dens, CEalpha)
        delta <- delta[dens > cut, , drop=FALSE]
        CEscore <- CEinfo <- matrix(NA, nrow(delta), nrow(Theta))
        for(i in seq_len(nrow(delta))){
            x@par[x@est] <- delta[i, ]
            if(any(crm_abalpha(x)[c(1L, 3L)] <= 0)) next
            CEscore[i, ] <- crm_expected(x, Theta)
            CEinfo[i, ] <- iteminfo(x, Theta)
        }
        dat$lower <- switch(type, score=apply(CEscore, 2L, min, na.rm=TRUE),
                            info=apply(CEinfo, 2L, min, na.rm=TRUE),
                            SE=1 / sqrt(apply(CEinfo, 2L, max, na.rm=TRUE)), NA)
        dat$upper <- switch(type, score=apply(CEscore, 2L, max, na.rm=TRUE),
                            info=apply(CEinfo, 2L, max, na.rm=TRUE),
                            SE=1 / sqrt(apply(CEinfo, 2L, min, na.rm=TRUE)), NA)
    }
    band_panel <- function(x, y, lower, upper, ...){
        panel.polygon(c(x, rev(x)), c(upper, rev(lower)), col="#E6E6E6", border=FALSE, ...)
        panel.xyplot(x, y, type='l', lty=1, ...)
    }
    if(type == 'infoSE'){
        if(is.null(main))
            main <- paste('Information and Standard Errors for Item', item)
        obj1 <- xyplot(info ~ Theta, dat, groups=dat$group, type='l', main=main,
                       xlab=expression(theta), ylab=expression(I(theta)),
                       par.settings=par.settings, ...)
        obj2 <- xyplot(SE ~ Theta, dat, groups=dat$group, type='l', ylab=expression(SE(theta)),
                       par.settings=par.settings, ...)
        if(!requireNamespace("latticeExtra", quietly = TRUE))
            stop('latticeExtra package is not available. Please install.', call.=FALSE)
        return(doubleYScale_mirt(obj1, obj2, add.ylab2=add.ylab2))
    }
    yvar <- switch(type, score='score', info='info', SE='SE')
    if(is.null(main))
        main <- switch(type, score=paste('Expected Response for Item', item),
                       info=paste('Information for Item', item),
                       SE=paste('Standard Errors for Item', item))
    ylab <- switch(type, score=expression(E(y ~ "|" ~ theta)), info=expression(I(theta)),
                   SE=expression(SE(theta)))
    ylim <- if(type == 'score') c(bounds[1L] - ybump, bounds[2L] + ybump)
        else c(0, 1.1 * max(dat[[yvar]], if(CE) dat$upper))
    form <- as.formula(paste(yvar, '~ Theta'))
    if(CE)
        return(xyplot(form, dat, upper=dat$upper, lower=dat$lower, panel=band_panel,
                      ylim=ylim, main=main, xlab=expression(theta), ylab=ylab,
                      par.strip.text=par.strip.text, par.settings=par.settings, ...))
    xyplot(form, dat, groups=dat$group, type='l', ylim=ylim, main=main,
           xlab=expression(theta), ylab=ylab, auto.key=if(multi) auto.key else FALSE,
           par.strip.text=par.strip.text, par.settings=par.settings, ...)
}

# Simulation -----------------------------------------------------------------

# draw continuous responses: z = alpha (theta - b) + e, e ~ N(0, (alpha / a)^2), returned on
# the raw response scale y = L + (U - L) plogis(z)
crm_draw <- function(x, Theta){
    p <- crm_abalpha(x)
    a <- p[1L]
    b <- p[2L]
    alpha <- p[3L]
    z <- alpha * (as.vector(Theta[, 1L]) - b) + rnorm(nrow(Theta), 0, alpha / a)
    x@bounds[1L] + diff(x@bounds) * plogis(z)
}
