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

continuous_itemtypes <- function() c('crm')

setClass("crm", contains = 'AllItemsClass',
         representation = representation(z='numeric', logjac='numeric', bounds='numeric'))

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
    a <- x@par[1L]
    b <- x@par[2L]
    alpha <- x@par[3L]
    z <- x@z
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
    a <- x@par[1L]
    b <- x@par[2L]
    alpha <- x@par[3L]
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
        x@par[1L] * 1.702
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'crm'),
    definition = function(x){
        -x@par[2L] * x@par[3L]
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'crm'),
    definition = function(x){
        par <- c(rlnorm(1L, 0, .3), rnorm(1L, x@par[2L], .5), x@par[3L] * rlnorm(1L, 0, .2))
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
        stop('Trace lines are not defined for crm items', call.=FALSE)
    }
)

# complete-data derivatives from the sufficient statistics in x@dat (nquad x 3). With
# u_q = theta_q - b and Q_q = n_q u_q^2 - 2 u_q S1_q / alpha + S2_q / alpha^2,
#   LL = sum_q n_q (log a - log alpha) - a^2 / 2 sum_q Q_q
setMethod(
    f = "Deriv",
    signature = signature(x = 'crm', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        a <- x@par[1L]
        b <- x@par[2L]
        alpha <- x@par[3L]
        n <- x@dat[, 1L]
        S1 <- x@dat[, 2L]
        S2 <- x@dat[, 3L]
        u <- as.vector(Theta[, 1L]) - b
        Q <- n * u^2 - 2 * u * S1 / alpha + S2 / alpha^2
        N <- sum(n)
        grad <- c(N / a - a * sum(Q),
                  a^2 * sum(n * u - S1 / alpha),
                  -N / alpha - a^2 * sum(u * S1 / alpha^2 - S2 / alpha^3))
        grad[!x@est] <- 0
        hess <- matrix(0, 3L, 3L)
        if(estHess && any(x@est)){
            H <- matrix(0, 3L, 3L)
            H[1L, 1L] <- -N / a^2 - sum(Q)
            H[1L, 2L] <- 2 * a * sum(n * u - S1 / alpha)
            H[1L, 3L] <- -2 * a * sum(u * S1 / alpha^2 - S2 / alpha^3)
            H[2L, 2L] <- -a^2 * N
            H[2L, 3L] <- a^2 * sum(S1) / alpha^2
            H[3L, 3L] <- N / alpha^2 + a^2 * sum(2 * u * S1 / alpha^3 - 3 * S2 / alpha^4)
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
    which(vapply(pars, function(x) is(x, 'crm'), logical(1L)))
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
        pars[[i]]@par <- crm_start_values(tr$z)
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
crm_logdens_person <- function(x, Theta){
    a <- x@par[1L]
    b <- x@par[2L]
    alpha <- x@par[3L]
    z <- x@z
    ret <- log(a) - log(alpha) - .5 * log(2 * pi) -
        .5 * a^2 * (Theta[, 1L] - b - z / alpha)^2 + x@logjac
    ret[is.na(z)] <- 0
    ret
}

# marginal log-likelihood of one group by fixed quadrature (continuous items require a
# unidimensional Gaussian latent trait)
crm_marginal_logLik <- function(pars, fulldata, pick, itemloc, CUSTOM.IND, quadpts = 121L){
    pars <- crm_subset_rows(pars, pick)
    gp <- ExtractGroupPars(pars[[length(pars)]])
    mu <- gp$gmeans[1L]
    s <- sqrt(gp$gcov[1L, 1L])
    Theta <- matrix(seq(mu - 6 * s, mu + 6 * s, length.out=quadpts))
    prior <- dnorm(Theta[, 1L], mu, s)
    prior <- prior / sum(prior)
    itemtrace <- computeItemtrace(pars, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    ret <- Estep.crm(pars, tabdata=fulldata, freq=rep(1, nrow(fulldata)), Theta=Theta,
                     prior=prior, itemloc=itemloc, wmiss=rep(1, nrow(fulldata)),
                     itemtrace=itemtrace, cont.ind=crm_cont_ind(pars), Etable=FALSE)
    sum(ret$logexpected)
}
