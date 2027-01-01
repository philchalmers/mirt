#' Overall model fit statistics (M2 family)
#'
#' Tests how well a model fits the data as a whole, and returns related fit indices such as the
#' RMSEA, SRMSR, TLI, and CFI. These statistics only use information from single items and pairs of
#' items, which makes them more trustworthy than the traditional G2 statistic when there
#' are many possible response patterns.
#'
#' Three versions of the statistic are available. M2 (Maydeu-Olivares and Joe, 2006) is
#' used when all items are dichotomous. For polytomous items, M2* (Cai and Hansen,
#' 2013) first collapses the response categories, and C2 (Cai and Monro, 2014) is a compromise
#' between the two. C2 is mainly useful when there are too few degrees of freedom to compute M2*,
#' such as for short tests with many response categories.
#'
#' Single and multiple-group models are supported, as well as missing data
#' (in which case each item, or pair of items, is weighted by the number of cases that observed it).
#' If the shape of the latent trait distribution was estimated (e.g., using Davidian curves or
#' empirical histograms), pass \code{use_dentype_estimate = TRUE} to use this estimate in the
#' computations (where applicable).
#'
#' @return a data.frame with the M2-type statistic, along with the degrees of freedom,
#'   p-value, RMSEA (with 90\% confidence interval), SRMSR for each group,
#'   and the TLI and CFI fit indices if \code{calcNull = TRUE}. The statistic is in the column
#'   \code{X2}, which was called \code{M2} in earlier versions of \code{mirt}; \code{M2} still
#'   works as a deprecated alias
#'
#' @aliases M2
#' @param obj an estimated model object from the mirt package of class
#'   \code{SingleGroupClass}, \code{MultipleGroupClass}, or \code{DiscreteClass}.
#'   \code{MixedClass} and \code{MixtureClass} objects, as well as latent regression
#'   models, are not currently supported
#' @param type type of fit statistic to compute. Options are "M2" (limited to
#'   dichotomous response data), "M2*" for the version that collapses the response categories, and
#'   "C2" for the hybrid of M2 and M2* (see above)
#' @param quadpts number of quadrature points per dimension to use in the computations. If
#'   \code{NULL}, a suitable value will be chosen based on the number of dimensions
#'   (see \code{\link{fscores}})
#' @param calcNull logical; fit the null (independence) model as well?
#'   This is required for the TLI and CFI. Only valid when all items
#'   have a suitable null model (e.g., those created via \code{\link{createItem}} will not)
#' @param theta_lim lower and upper limits of the latent trait range used for each dimension
# @param impute a number indicating how many imputations to perform
#   (passed to \code{\link{imputeMissing}}) when there are missing data present. This requires
#   a precomputed \code{Theta} input. Will return a data.frame object with the mean estimates
#   of the stats and their imputed standard deviations
#' @param CI numeric value from 0 to 1 indicating the range of the confidence interval for
#'   RMSEA. Default returns the 90\% interval
#' @param residmat logical; return the residual matrix used to compute the SRMSR statistic?
#'   Only the lower triangle of the residual correlation matrix will be returned
#'   (the upper triangle is filled with NA's)
#' @param QMC logical; use quasi-Monte Carlo integration? Useful for higher dimensional models.
#'   If \code{quadpts} not specified, 5000 nodes are used by default
#' @param QMC.type see \code{\link{mirt}} for details
#' @param suppress a numeric value used to highlight pairs of items with large residuals.
#'   Residuals that are smaller than this value (in absolute value) will be set to \code{NA}.
#'   Must be used in conjunction with the argument \code{residmat = TRUE}
#' @param ... additional arguments to pass
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Cai, L. & Hansen, M. (2013). Limited-information goodness-of-fit testing of
#' hierarchical item factor models. \emph{British Journal of Mathematical and Statistical
#' Psychology, 66}, 245-276.
#'
#' Cai, L. & Monro, S. (2014). \emph{A new statistic for evaluating item response theory
#' models for ordinal data}. National Center for Research on Evaluation, Standards,
#' & Student Testing. Technical Report.
#'
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Maydeu-Olivares, A. & Joe, H. (2006). Limited information goodness-of-fit testing in
#' multidimensional contingency tables. \emph{Psychometrika, 71}, 713-732.
#' @keywords model fit
#' @export M2
#' @examples
#' \donttest{
#' dat <- as.matrix(expand.table(LSAT7))
#' (mod1 <- mirt(dat, 1))
#' M2(mod1)
#' resids <- M2(mod1, residmat=TRUE) #lower triangle of residual correlation matrix
#' resids
#' summary(resids[lower.tri(resids)])
#'
#' # M2 with missing data present
#' dat[sample(1:prod(dim(dat)), 250)] <- NA
#' mod2 <- mirt(dat, 1)
#' M2(mod2)
#'
#' # C2 statistic (useful when polytomous IRT models have too few df)
#' pmod <- mirt(Science, 1)
#' # This fails with too few df:
#' # M2(pmod)
#' # This, however, works:
#' M2(pmod, type = 'C2')
#'
#' }
M2 <- function(obj, type="M2*", calcNull = TRUE, quadpts = NULL, theta_lim = c(-6, 6),
                CI = .9, residmat = FALSE, QMC = FALSE, QMC.type = 'Halton', suppress = 1, ...){
    crm_unsupported(obj, 'M2')
    impute <- 0
    if(is(obj, 'MixtureClass'))
        stop('Mixture IRT models not yet supported', call.=FALSE)
    fn <- function(Theta, obj, ...){
        dat <- imputeMissing(obj, Theta, warn=FALSE)
        tmpobj <- obj
        tmpobj@Data$data <- dat
        if(is(obj, 'MultipleGroupClass')){
            for(g in seq_len(length(obj@Data$groupNames)))
                tmpobj@ParObjects$pars[[g]]@Data$data <- dat[obj@Data$groupNames[g] == obj@Data$group,
                                                  , drop=FALSE]
        }
        return(M2(tmpobj, ...))
    }
    M2internal <- function(obj, calcNull, quadpts, theta_lim,
                           residmat, QMC, discrete, type,
                           use_dentype_estimate = FALSE, ...){
        ret <- list()
        group <- if(is.null(attr(obj, 'MG'))) 1 else attr(obj, 'MG')
        nitems <- ncol(obj@Data$data)
        # if(any(is.na(obj@Data$data)))
        #     stop('M2 can not be calculated for data with missing values.', call.=FALSE)
        adj <- obj@Data$mins
        dat <- t(t(obj@Data$data) - adj)
        w <- fit_weights(obj)
        if(is.null(w)) w <- rep(1, nrow(dat))
        N.full <- sum(w)
        N <- colSums(w * !is.na(dat))
        cN <- crossprod_miss(w * !is.na(dat), !is.na(dat))
        pbar <- colSums(w * dat, na.rm = TRUE) / N
        cross <- crossprod_miss(w * dat, dat)
        p <- c(pbar, cross[lower.tri(cross)]/cN[lower.tri(cross)])
        prodlist <- attr(obj@ParObjects$pars, 'prodlist')
        K <- obj@Data$K
        pars <- obj@ParObjects$pars
        if(is.null(quadpts))
            quadpts <- select_quadpts(obj@Model$nfact)
        if(obj@Model$nfact > 3L && !QMC && !discrete)
            warning('High-dimensional models should use quasi-Monte Carlo integration. Pass QMC=TRUE',
                    call.=FALSE)
        if(!discrete)
            gstructgrouppars <- ExtractGroupPars(pars[[nitems+1L]])
        estpars <- c()
        for(i in seq_len(nitems+1L)){
            if(i <= nitems)
                estpars <- c(estpars, pars[[i]]@est)
            else estpars <- c(estpars, rep(FALSE, length(pars[[i]]@est)))
        }
        Theta0 <- NULL
        bfactorlist <- obj@Internals$bfactor
        if(.hasSlot(obj@Model$lrPars, 'beta'))
            stop('Latent regression models not yet supported', call.=FALSE)
        # if(!discrete && obj@ParObjects$pars[[extract.mirt(obj, 'nitems')+1L]]@dentype == 'custom')
        #     stop('M2() does not currently support custom group densities', call.=FALSE)
        if(!discrete && !use_dentype_estimate){
            #         if(is.null(bfactorlist$Priorbetween[[1L]])){
            if(TRUE){ #TODO bifactor reduction possibility? Not as effective at computing marginals
                prior <- Priorbetween <- sitems <- specific <- NULL
                gstructgrouppars <- ExtractGroupPars(pars[[nitems+1L]])
                if(pars[[nitems+1L]]@dentype == 'custom'){
                    if(any(pars[[nitems+1L]]@est))
                        stop('custom group objects with estimated parameters not supported', call.=FALSE)
                    den_fun <- function(Theta, ...){
                        x <- obj@ParObjects$pars[[extract.mirt(obj, 'nitems')+1L]]
                        as.vector(x@den(x, Theta=Theta))
                    }
                    if(!is.null(obj@Internals$theta_lim))
                        theta_lim <- obj@Internals$theta_lim
                    theta <- as.matrix(quad_nodes(theta_lim, quadpts, pars[[nitems+1L]]))
                    Theta <- thetaComb(theta, obj@Model$nfact)
                    Prior <- den_fun(Theta)
                    Prior <- Prior/sum(Prior)
                } else {
                    if(QMC){
                        Theta0 <- QMC_quad(npts=quadpts, nfact=obj@Model$nfact, random.type=QMC.type)
                        Theta <- Theta_meanSigma_shift(Theta0, gstructgrouppars$gmeans,
                                                       gstructgrouppars$gcov)
                        Prior <- rep(1/nrow(Theta), nrow(Theta))
                    } else {
                        theta <- as.matrix(seq(theta_lim[1L], theta_lim[2L], length.out = quadpts))
                        Theta <- thetaComb(theta, obj@Model$nfact)
                        Prior <- mirt_dmvnorm(Theta,gstructgrouppars$gmeans, gstructgrouppars$gcov)
                        Prior <- Prior/sum(Prior)
                    }
                }
                if(length(prodlist) > 0L)
                    Theta <- prodterms(Theta, prodlist)
            } else {
                Theta <- obj@Model$Theta
                prior <- bfactorlist$prior[[group]]; Priorbetween <- bfactorlist$Priorbetween[[group]]
                sitems <- bfactorlist$sitems; specific <- bfactorlist$specific;
                Prior <- bfactorlist$Prior[[group]]
            }
        } else {
            Theta <- obj@Model$Theta
            Prior <- obj@Internals$Prior[[1L]]
        }
        if(type == "M2*"){
            E1 <- E11 <- numeric(nitems)
            E2 <- matrix(NA, nitems, nitems)
            EIs <- EIs2 <- E11s <- matrix(0, nrow(Theta), nitems)
            DP <- matrix(0, nrow(Theta), length(estpars))
            wherepar <- c(1L, numeric(nitems))
            ind <- 1L
            for(i in seq_len(nitems)){
                x <- extract.item(obj, i)
                scs <- 1L:x@ncat - 1L
                Thetastar <- Theta
                if(x@nfixedeffects > 0)
                    Thetastar <- cbind(x@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
                EIs[,i] <- expected.item(x, Thetastar, min=0L)
                prob <- ProbTrace(x, Thetastar)
                E11s[,i] <- colSums((1L:ncol(prob)-1L)^2 * t(prob))
                cfs <- scs * scs
                EIs2[,i] <- t(cfs %*% t(prob))
                tmp <- length(x@parnum)
                DP[ ,ind:(ind+tmp-1L)] <- dP(x, Thetastar)
                ind <- ind + tmp
                wherepar[i+1L] <- ind
            }
            ind <- 1L
            for(i in seq_len(nitems)){
                E1[i] <- sum(EIs[,i] * Prior)
                E11[i] <- sum(E11s[,i] * Prior)
                for(j in seq_len(nitems)){
                    if(i >= j){
                        E2[i,j] <- sum(EIs[,i] * EIs[,j] * Prior)
                        ind <- ind + 1L
                    }
                }
            }
            e <- c(E1, E2[lower.tri(E2)])
            E2[is.na(E2)] <- 0
            E2 <- E2 + t(E2)
            diag(E2) <- E11
            R <- cov2cor(cross/cN - outer(pbar, pbar))
            Kr <- cov2cor(E2 - outer(E1, E1))
            SRMSR <- sqrt( sum((R[lower.tri(R)] - Kr[lower.tri(Kr)])^2) / sum(lower.tri(R)))
            if(residmat){
                ret <- matrix(NA, nrow(R), nrow(R))
                ret[lower.tri(ret)] <- R[lower.tri(R)] - Kr[lower.tri(Kr)]
                colnames(ret) <- rownames(ret) <- colnames(obj@Data$dat)
                if(suppress < 1)
                    ret[lower.tri(ret)][abs(ret[lower.tri(ret)]) < suppress] <- NA
                return(ret)
            }
            delta1 <- matrix(0, nitems, length(estpars))
            delta2 <- matrix(0, length(p) - nitems, length(estpars))
            ind <- 1L
            offset <- pars[[1L]]@parnum[1L] - 1L
            for(i in seq_len(nitems)){
                dp <- colSums(DP[ , wherepar[i]:(wherepar[i+1L]-1L), drop=FALSE] * Prior)
                delta1[i, pars[[i]]@parnum - offset] <- dp
                for(j in seq_len(nitems)){
                    if(i < j){
                        dp <- colSums(DP[ , wherepar[i]:(wherepar[i+1L]-1L), drop=FALSE] * EIs[,j] * Prior)
                        delta2[ind, pars[[i]]@parnum - offset] <- dp
                        dp <- colSums(DP[ , wherepar[j]:(wherepar[j+1L]-1L), drop=FALSE] * EIs[,i] * Prior)
                        delta2[ind, pars[[j]]@parnum - offset] <- dp
                        ind <- ind + 1L
                    }
                }
            }
        } else if(type == "C2"){
            nK <- sum(K-1L)
            PIs <- matrix(0, nrow(Theta), nK)
            E1 <- E11 <- numeric(nitems)
            E2 <- matrix(NA, nitems, nitems)
            EIs <- EIs2 <- E11s <- matrix(0, nrow(Theta), nitems)
            DP <- matrix(0, nrow(Theta), length(estpars))
            DPIs <- vector('list', nitems)
            wherepar <- c(1L, numeric(nitems))
            ind <- pind <- 1L
            for(i in seq_len(nitems)){
                x <- extract.item(obj, i)
                scs <- 1L:x@ncat - 1L
                Thetastar <- Theta
                if(x@nfixedeffects > 0)
                    Thetastar <- cbind(x@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
                EIs[,i] <- expected.item(x, Thetastar, min=0L)
                prob <- ProbTrace(x, Thetastar)
                PIs[,pind:(pind+ncol(prob)-2L)] <- prob[,-1L]
                E11s[,i] <- colSums((1L:ncol(prob)-1L)^2 * t(prob))
                cfs <- scs * scs
                EIs2[,i] <- t(cfs %*% t(prob))
                tmp <- length(x@parnum)
                DP[ ,ind:(ind+tmp-1L)] <- dP(x, Thetastar)
                pind <- pind + K[i] - 1L
                ind <- ind + tmp
                wherepar[i+1L] <- ind
            }
            ind <- 1L
            for(i in seq_len(nitems)){
                E1[i] <- sum(EIs[,i] * Prior)
                E11[i] <- sum(E11s[,i] * Prior)
                for(j in seq_len(nitems)){
                    if(i >= j){
                        E2[i,j] <- sum(EIs[,i] * EIs[,j] * Prior)
                        ind <- ind + 1L
                    }
                }
            }
            P1 <- colSums(PIs * Prior)
            e <- c(P1, E2[lower.tri(E2)])
            if(all(sapply(obj@ParObjects$pars, class) %in% c(ordinal_classes(), 'GroupPars'))){
                E2[is.na(E2)] <- 0
                E2 <- E2 + t(E2)
                diag(E2) <- E11
                R <- cov2cor(cross/cN - outer(pbar, pbar))
                Kr <- cov2cor(E2 - outer(E1, E1))
                SRMSR <- sqrt( sum((R[lower.tri(R)] - Kr[lower.tri(Kr)])^2) / sum(lower.tri(R)))
            } else SRMSR <- NULL
            delta1 <- matrix(0, nK, length(estpars))
            delta2 <- matrix(0, length(p) - nitems, length(estpars))
            ind <- pind1 <- pind2 <- 1L
            offset <- pars[[1L]]@parnum[1L] - 1L
            for(i in seq_len(nitems)){
                x <- extract.item(obj, i)
                Thetastar <- Theta
                if(x@nfixedeffects > 0)
                    Thetastar <- cbind(x@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
                dp <- M2_dP(x, Thetastar, Prior)
                delta1[pind1:(pind1+nrow(dp)-1L), pars[[i]]@parnum - offset] <- dp
                pind1 <- pind1 + nrow(dp)
                pind2 <- pind2 + ncol(dp)
                for(j in seq_len(nitems)){
                    if(i < j){
                        dp <- colSums(DP[ , wherepar[i]:(wherepar[i+1L]-1L), drop=FALSE] *
                                          EIs[,j] * Prior)
                        delta2[ind, pars[[i]]@parnum - offset] <- dp
                        dp <- colSums(DP[ , wherepar[j]:(wherepar[j+1L]-1L), drop=FALSE] *
                                          EIs[,i] * Prior)
                        delta2[ind, pars[[j]]@parnum - offset] <- dp
                        ind <- ind + 1L
                    }
                }
            }
            itemloc <- obj@Model$itemloc
            itemloc <- itemloc[-length(itemloc)]
            was_na <- is.na(extract.mirt(obj, 'data'))
            fulldata <- obj@Data$fulldata[[1L]]
            for(i in 1:(nitems)){
                pick <- if(i == nitems) itemloc[i]:ncol(fulldata)
                    else itemloc[i]:(itemloc[i+1]-1)
                fulldata[was_na[,i], pick] <- NA
            }
            N <- colSums(w * !is.na(fulldata))[-itemloc]
            p <- c(colSums(w * fulldata[,-itemloc], na.rm=TRUE) / N,
                   cross[lower.tri(cross)]/cN[lower.tri(cross)])
        } else {
            # M2 TODO
        }
        delta <- rbind(delta1, delta2)
        # free latent mean/(co)variance parameters (e.g., COV_11 in a Rasch model) also
        # change the model-implied moments, so their columns belong in delta (df already
        # counts them). They enter only through the latent density: numerical derivatives
        gpars <- pars[[nitems+1L]]
        if(!discrete && !use_dentype_estimate && gpars@dentype == 'Gaussian' && any(gpars@est)){
            first_items <- if(type == "C2") PIs else EIs
            moments <- function(lpar){
                gp <- gpars
                gp@par[gp@est] <- lpar
                gs <- ExtractGroupPars(gp)
                EIs_ <- EIs
                first_ <- first_items
                if(QMC){
                    # nodes move with the latent parameters; re-evaluate the items
                    Th <- Theta_meanSigma_shift(Theta0, gs$gmeans, gs$gcov)
                    if(length(prodlist) > 0L) Th <- prodterms(Th, prodlist)
                    Pr <- rep(1/nrow(Th), nrow(Th))
                    probs <- vector('list', nitems)
                    for(i in seq_len(nitems)){
                        x <- extract.item(obj, i)
                        Thetastar <- Th
                        if(x@nfixedeffects > 0)
                            Thetastar <- cbind(x@fixed.design[rep(1, nrow(Th)), , drop=FALSE], Th)
                        EIs_[,i] <- expected.item(x, Thetastar, min=0L)
                        probs[[i]] <- ProbTrace(x, Thetastar)[ ,-1L, drop=FALSE]
                    }
                    first_ <- if(type == "C2") do.call(cbind, probs) else EIs_
                } else {
                    Pr <- mirt_dmvnorm(Theta[ ,seq_len(gp@nfact), drop=FALSE], gs$gmeans, gs$gcov)
                    Pr <- Pr/sum(Pr)
                }
                E2_ <- crossprod(EIs_ * Pr, EIs_)
                c(colSums(first_ * Pr), E2_[lower.tri(E2_)])
            }
            lpar <- gpars@par[gpars@est]
            central <- function(i, h){
                up <- down <- lpar
                up[i] <- up[i] + h
                down[i] <- down[i] - h
                (moments(up) - moments(down)) / (2 * h)
            }
            latent_cols <- gpars@parnum[gpars@est] - offset
            for(i in seq_along(lpar)) # one Richardson step
                delta[ ,latent_cols[i]] <- (4 * central(i, 5e-5) - central(i, 1e-4)) / 3
            estpars[latent_cols] <- TRUE
        }
        abcats <- do.call(c, lapply(1:nitems, function(x) rep(x, each=K[x]-1))) - 1L
        abcats2 <- do.call(c, lapply(K, function(x) 2L:x - 1L))
        Xi2els <- if(type == "M2*"){
            .Call('buildXi2els', nrow(delta1), nrow(delta2), nitems, EIs, EIs2, Prior)
        } else .Call('buildXi2els_C2', nrow(delta1), nrow(delta2), ncol(PIs), nitems,
                     PIs, EIs, EIs2, Prior, abcats, abcats2)
        Xi2 <- rbind(cbind(Xi2els$Xi11, Xi2els$Xi12), cbind(t(Xi2els$Xi12), Xi2els$Xi22))
        Nstar <- c(N, cN[lower.tri(cN)])
        # With missing data each moment is a mean over the n_k persons who answered its
        # items, so Cov(m_k, m_l) = Xi_kl * n_kl / (n_k * n_l), where n_kl counts the
        # persons who answered the items of both moments (MCAR/MAR given the model).
        # On the sqrt(n_k)-scaled residuals this is Xi_kl * n_kl / sqrt(n_k * n_l)
        obsI <- !is.na(dat)
        if(!all(obsI)){
            map1 <- if(nrow(delta1) == nitems) seq_len(nitems) else rep(seq_len(nitems), K - 1L)
            pr <- which(lower.tri(diag(nitems)), arr.ind=TRUE)
            O <- cbind(obsI[ , map1, drop=FALSE], obsI[ , pr[,1L], drop=FALSE] &
                           obsI[ , pr[,2L], drop=FALSE]) * 1
            Nkl <- crossprod(w * O, O)
            Xi2 <- Xi2 * Nkl / sqrt(outer(Nstar, Nstar))
        }
        # contributions of the persons to the residuals p - e
        contrib <- NULL
        if(!is.null(obj@Data$survey_design)){
            pr <- which(lower.tri(diag(nitems)), arr.ind=TRUE)
            first <- if(type == "C2") fulldata[ ,-itemloc, drop=FALSE] else dat
            y <- cbind(first, dat[ ,pr[,1L], drop=FALSE] * dat[ ,pr[,2L], drop=FALSE])
            contrib <- w * t((t(y) - e) / sqrt(Nstar))
            contrib[is.na(contrib)] <- 0
        }
        ret <- list(contrib=contrib, Xi2=Xi2, delta=delta, estpars=estpars,
                    p=sqrt(Nstar)*p, e=sqrt(Nstar)*e, SRMSR=SRMSR, N=Nstar,
                    N.ratio=Nstar/N.full, N.full=N.full)
        ret
    }

    #main
    if(residmat) type <- "M2*"
    stopifnot(type %in% c('M2*', 'M2', 'C2'))
    if(all(extract.mirt(obj, 'K') == 2)) type <- 'M2*'
    if(type == "M2"){
        if(!all(extract.mirt(obj, 'K') == 2L))
            stop("M2 statistic currently not supported for polytomous data. Use M2* or C2 instead",
                 call.=FALSE)
    }
    if(missing(obj)) missingMsg('obj')
    # the statistic is rescaled for the strata and clusters below
    design <- obj@Data$survey_design
    if(is.null(design)) message_fit_weights(obj, 'M2')
    if(is(obj, 'MixedClass'))
        stop('MixedClass objects are not yet supported', call.=FALSE)
    if(is(obj, 'MixtureClass'))
        stop('MixtureClass objects are not yet supported', call.=FALSE)
    if(QMC && is.null(quadpts)) quadpts <- 5000L
    if(nrow(extract.mirt(obj, 'data')) == 0L) stop('No data!', call.=FALSE)
    discrete <- FALSE
    if(is(obj, 'DiscreteClass')){
        if(has_lr_population(obj))
            stop('Latent regression models not yet supported', call.=FALSE)
        discrete <- TRUE
        class(obj) <- 'MultipleGroupClass'
    }
    alpha <- (1 - CI)/2
    pars <- obj@ParObjects$pars
    ngroups <- extract.mirt(obj, 'ngroups')
    ret <- vector('list', ngroups)
    for(g in seq_len(ngroups)){
        if(ngroups > 1L || discrete){
            attr(pars[[g]], 'MG') <- g
            pars[[g]]@Internals$bfactor <- obj@Internals$bfactor
            if(discrete){
                pars[[g]]@Internals$Prior <- list(obj@Internals$Prior[[g]])
                pars[[g]]@Model$Theta <- obj@Model$Theta
            }
            pars[[g]]@Data <- list(data=obj@Data$data[obj@Data$group == obj@Data$groupNames[g], ],
                                   mins=obj@Data$mins, K=obj@Data$K,
                                   fulldata=list(obj@Data$fulldata[[g]]), sw=obj@Data$sw[g],
                                   sampling_weights=obj@Data$sampling_weights,
                                   survey_design=design)
            if(is(obj, 'MixtureClass')) pars[[g]]@Data$data <- extract.mirt(obj, 'data')
            ret[[g]] <- M2internal(pars[[g]], calcNull=FALSE, quadpts=quadpts, theta_lim=theta_lim,
                                   residmat=residmat, QMC=QMC, discrete=discrete, type=type, ...)
        } else {
            ret[[g]] <- M2internal(obj, calcNull=FALSE, quadpts=quadpts, theta_lim=theta_lim,
                                   residmat=residmat, QMC=QMC, discrete=discrete, type=type, ...)
        }
        # build
        if(!residmat){
            if(g == 1L){
                estpars <- ret[[1L]]$estpars
                delta <- ret[[1L]]$delta
                Xi2 <- ret[[1L]]$Xi2
                dims_delta <- dim(delta)
                dims_Xi2 <- dim(Xi2)
                p <- ret[[1L]]$p
                e <- ret[[1L]]$e
                if(ngroups > 1L){
                    tmp <- matrix(0, dims_delta[1L]*ngroups, dims_delta[2L]*ngroups)
                    tmp[1L:dims_delta[1L], 1L:dims_delta[2L]] <- delta
                    delta <- tmp
                    tmp <- matrix(0, dims_Xi2[1L]*ngroups, dims_Xi2[2L]*ngroups)
                    tmp[1L:dims_Xi2[1L], 1L:dims_Xi2[2L]] <- Xi2
                    Xi2 <- tmp
                }
            } else {
                estpars <- c(estpars, ret[[g]]$estpars)
                p <- c(p, ret[[g]]$p)
                e <- c(e, ret[[g]]$e)
                delta[(1L + (g-1L)*dims_delta[1L]):(g*dims_delta[1L]),
                      (1L + (g-1L)*dims_delta[2L]):(g*dims_delta[2L])] <- ret[[g]]$delta
                Xi2[(1L + (g-1L)*dims_Xi2[1L]):(g*dims_Xi2[1L]),
                      (1L + (g-1L)*dims_Xi2[2L]):(g*dims_Xi2[2L])] <- ret[[g]]$Xi2
            }
        }
    }
    if(residmat){
        if(ngroups == 1L) return(ret[[1L]])
        names(ret) <- obj@Data$groupNames
        return(ret)
    }
    constrain <- model_constrain(obj)
    if(length(constrain)){
        for(i in seq_len(length(constrain))){
            delta[ ,constrain[[i]][1L]] <- delta[ ,constrain[[i]][1L]] +
                constrain_sign(constrain[[i]]) * rowSums(delta[ ,constrain[[i]][-1L], drop=FALSE])
            estpars[constrain[[i]][-1L]] <- FALSE
        }
    }
    delta <- delta[ ,estpars, drop=FALSE]
    delta <- delta * unlist(lapply(ret, function(x) sqrt(x$N)))
    # the Jacobian can be rank deficient
    qrd <- qr(delta, tol=1e-12)
    if((qrd$rank + 1L) > nrow(delta))
        stop('Statistic cannot be calculated (too few degrees of freedom)',
             call.=FALSE)
    N <- sum(sapply(ret, function(x) x$N.full))
    M2 <- if(is.null(design)) M2_projected(p - e, delta=delta, Xi2=Xi2, qrd=qrd) else NULL
    if(is.null(M2)){
        deltac <- qr.Q(qrd, complete=TRUE)[,(qrd$rank + 1L):nrow(delta), drop=FALSE]
        C2 <- try(deltac %*% solve(t(deltac) %*% Xi2 %*% deltac) %*% t(deltac), TRUE)
        if(is(C2, 'try-error'))
            stop('Could not invert orthogonal complement matrix', call.=FALSE)
        M2 <- abs(t(p - e) %*% C2 %*% (p - e))
    }
    # parameters that do not affect the moments (rank deficiency) do not use up df
    df <- length(p) - (extract.mirt(obj, 'nestpars') - (ncol(delta) - qrd$rank))
    # df <- qr(deltac)$rank
    if(!is.null(design)){
        # first-order correction, as in Rao and Scott (1984). The weights within M2internal() were
        # already divided by their design effect, so 'scale' is for the remaining effect
        contrib <- matrix(0, nrow(obj@Data$data), length(p))
        for(g in seq_len(ngroups)){
            pick <- if(ngroups > 1L) obj@Data$group == obj@Data$groupNames[g]
                else rep(TRUE, nrow(contrib))
            contrib[pick, (g-1L)*ncol(ret[[g]]$contrib) + seq_len(ncol(ret[[g]]$contrib))] <-
                ret[[g]]$contrib
        }
        contrib <- design_totals(contrib, design)
        scale <- sum((contrib %*% C2) * contrib) / df
        M2 <- M2 / scale
        N <- N / scale
    }
    newret <- list(X2=M2, df=df)
    newret$p <- 1 - pchisq(M2, df)
    newret$RMSEA <- rmsea(X2=M2, df=df, N=N)   # CHECKME this seems off with missing data
    RMSEA.90_CI <- RMSEA.CI(M2, df, N, ci.lower=alpha, ci.upper=1-alpha)
    newret[[paste0("RMSEA_", alpha*100)]]  <- RMSEA.90_CI[1L]
    newret[[paste0("RMSEA_", (1-alpha)*100)]] <- RMSEA.90_CI[2L]
    if(!is.null(ret[[1L]]$SRMSR)){
        SRMSR <- numeric(ngroups)
        for(g in seq_len(ngroups))
            SRMSR[g] <- ret[[g]]$SRMSR
        if(ngroups > 1){
            names(SRMSR) <- obj@Data$groupNames
            SRMSR <- as.list(SRMSR)
        }
        newret$SRMSR <- SRMSR
    }
    if(calcNull){
        null.mod <- try(computeNullModel(data=obj@Data$data, group=obj@Data$group,
                                         key=obj@Internals$key,
                                         survey.weights=obj@Internals$survey.weights,
                                         survey.weights.type=extract.mirt(obj, 'survey.weights.type'),
                                         survey.strata=obj@Internals$survey.strata,
                                         survey.clusters=obj@Internals$survey.clusters))
        if(is(null.mod, 'try-error'))
            stop('Null model did not converge or is not supported', call.=FALSE)
        null.fit <- suppressMessages(M2(null.mod, calcNull=FALSE, type=type, quadpts=2))
        if(null.fit$X2 > newret$X2){
            newret$TLI <- tli(X2=newret$X2, X2.null=null.fit$X2, df=newret$df,
                              df.null=null.fit$df)
            newret$CFI <- cfi(X2=newret$X2, X2.null=null.fit$X2, df=newret$df,
                              df.null=null.fit$df)
        } else warning('Null model chi-squared value smaller than fitted model', call.=FALSE)
    }
    newret <- as.mirt_M2(as.data.frame(newret))
    rownames(newret) <- type
    newret
}

# r' Dc (Dc' Xi2 Dc)^-1 Dc' r, where Dc is an orthogonal complement of delta. This equals the
# residual sum of squares after regressing U^-T r on U^-T delta, where Xi2 = U'U, which avoids
# forming and inverting matrices the size of Dc. Returns NULL if Xi2 is (nearly) singular
M2_projected <- function(r, delta, Xi2, qrd){
    U <- try(chol(Xi2), TRUE)
    if(is(U, 'try-error') || rcond(U, triangular=TRUE) < 1e-7) return(NULL)
    delta <- delta[ ,qrd$pivot[seq_len(qrd$rank)], drop=FALSE]
    # scaled since the columns can differ by orders of magnitude
    delta <- t(t(delta) / sqrt(colSums(delta^2)))
    X <- backsolve(U, cbind(r, delta), transpose=TRUE)
    qrX <- qr(X[ ,-1L, drop=FALSE], tol=1e-12)
    if(qrX$rank < ncol(delta)) return(NULL)
    matrix(sum(qr.resid(qrX, X[ ,1L])^2))
}

# derivatives of the marginal probabilities sum(P_k * Prior) for k = 2, ..., ncat (rows) with
# respect to the item parameters. The gradient of the complete-data log-likelihood is
# sum(dat_k / P_k * dP_k), and therefore gives these derivatives when dat_k = P_k * Prior
M2_dP <- function(x, Theta, Prior){
    x@any.prior <- FALSE
    P <- ProbTrace(x, Theta)
    dat <- matrix(0, nrow(P), ncol(P))
    ret <- lapply(2L:ncol(P), function(k){
        dat[ ,k] <- P[ ,k] * Prior
        x@dat <- dat
        as.vector(Deriv(x, Theta=Theta)$grad)
    })
    do.call(rbind, ret)
}
