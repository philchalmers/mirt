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
