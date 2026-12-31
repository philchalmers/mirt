setMethod(
	f = "fscores.internal",
	signature = 'SingleGroupClass',
	definition = function(object, rotate, Target, item_weights,
	                      full.scores = FALSE, method = "EAP",
                          quadpts = NULL, response.pattern = NULL,
	                      append_response.pattern = TRUE,
	                      theta_lim, MI, pis=NULL, mixture=FALSE, covdata,
	                      returnER = FALSE, verbose = TRUE, gmean, gcov,
	                      plausible.draws, full.scores.SE, return.acov = FALSE,
                          QMC, QMC.type, custom_den = NULL, custom_theta = NULL,
	                      min_expected, plausible.type, start, EAPsum.scores,
	                      use_dentype_estimate, leave_missing = FALSE, expected.info,
	                      project = NULL, AQ = FALSE, ...)
	{
        den_fun <- mirt_dmvnorm
        item_weights_long <- rep(item_weights, extract.mirt(object, "K"))
        if(extract.mirt(object, 'ngroups') == 1L && !mixture){
            if(object@ParObjects$pars[[extract.mirt(object, 'nitems')+1L]]@dentype == 'custom'){
                den_fun <- function(Theta, ...){
                    obj <- object@ParObjects$pars[[extract.mirt(object, 'nitems')+1L]]
                    as.vector(obj@den(obj, Theta=Theta))
                }
                if(!is.null(object@Internals$theta_lim))
                    theta_lim <- object@Internals$theta_lim
            }
            if(use_dentype_estimate && object@ParObjects$pars[[extract.mirt(object, 'nitems')+1L]]@dentype %in% c('EH', 'EHW') &&
               object@Model$nfact == 1L && !is.null(object@Internals$Prior)){
                EH_grid <- as.vector(object@Model$Theta)
                EH_logden <- splinefun(EH_grid, log(pmax(as.vector(object@Internals$Prior[[1L]]), 1e-300)) -
                                           log(EH_grid[2L] - EH_grid[1L]), method='natural')
                den_fun <- function(Theta, ...) exp(EH_logden(as.vector(Theta)))
            }
        }
        if(!is.null(custom_den)) den_fun <- custom_den
        if(use_dentype_estimate && !(method %in% c('EAP', 'EAPsum', 'EAPsum_2.0', 'plausible', 'MAP')))
            stop("use_dentype_estimate only supported for EAP, EAPsum, MAP, or plausible method",
                 call.=FALSE)
        if(method == 'classify')
            return.acov <- returnER <- full.scores.SE <- FALSE

        if(plausible.draws > 0 && is.null(response.pattern)){
            if(mixture)
                return(mixture_plausible(object, pis=pis, draws=plausible.draws,
                                         item_weights=item_weights, type=plausible.type,
                                         rotate=rotate, Target=Target,
                                         technical=list(...)$technical))
            if(plausible.type == 'MH'){
                dots <- list(...)
                technical <- if(!is.null(dots$technical)) dots$technical else list()
                technical$plausible.draws <- plausible.draws
                if(is.latent_regression(object))
                    stop('MH plausible.type currently not supported for latent regression model',
                         call.=FALSE)
                if(is.null(object@Data$fulldata)){
                    # response.pattern input, which may not contain all of the response categories
                    dat <- expand_fulldata(object)
                    start <- matrix(0, nrow(dat), object@Model$nfact)
                    ret <- MH_draws(object@ParObjects$pars, start=start, fulldata=dat,
                                    object=object, draws=plausible.draws, technical=technical)
                    if(plausible.draws == 1L) return(ret[[1L]])
                    else return(ret)
                }
                sv <- mod2values(object)
                sv$est <- FALSE
                ret <- mirt(extract.mirt(object, 'data'),
                            extract.mirt(object, 'model'),
                            extract.mirt(object, 'itemtype'),
                            pars=sv,
                            method='MHRM',
                            technical=technical)
                completely_missing <- extract.mirt(object, 'completely_missing')
                ret <- lapply(ret, function(x) add_completely.missing_back(x, completely_missing))
                if(plausible.draws == 1L) return(ret[[1L]])
                else return(ret)
            } else if(plausible.type == 'normal'){
                fs <- fscores(object, rotate=rotate, Target=Target, full.scores = TRUE, method=method,
                              quadpts = quadpts, item_weights=item_weights,
                              theta_lim=theta_lim, verbose=FALSE, cov=gcov,
                              return.acov = FALSE, QMC=QMC, QMC.type=QMC.type,
                              custom_den=custom_den, leave_missing=TRUE, ...)
                if(any(is.na(fs)))
                    stop('Plausible values cannot be drawn for completely empty response patterns.
                         Please remove these from your analysis.', call.=FALSE)
                fs_acov <- fscores(object, rotate = rotate, Target=Target,
                                   full.scores = TRUE, method=method, item_weights=item_weights,
                                   quadpts = quadpts, theta_lim=theta_lim, verbose=FALSE,
                                   plausible.draws=0, full.scores.SE=FALSE, cov=gcov,
                                   return.acov = TRUE, QMC=QMC, QMC.type=QMC.type,
                                   custom_den=custom_den, expected.info=expected.info, ...)
                jit <- suppressWarnings(myLapply(seq_len(nrow(fs)), function(i, mu, sig)
                    mirt_rmvnorm(plausible.draws, mean = mu[i,], sigma = sig[[i]]),
                    mu=fs, sig=fs_acov))
                if(any(sapply(jit, is.nan)))
                    stop('Could not draw unique plausible values. Response pattern ACOVs may
                         not be positive definite', call.=FALSE)
                ret <- vector('list', plausible.draws)
                completely_missing <- extract.mirt(object, 'completely_missing')
                for(i in seq_len(plausible.draws)){
                    ret[[i]] <- matrix(NA, nrow(fs), ncol(fs))
                    for(j in seq_len(nrow(fs))) ret[[i]][j,] <- jit[[j]][i,]
                    ret[[i]] <- add_completely.missing_back(ret[[i]], completely_missing)
                }
                if(plausible.draws == 1L) return(ret[[1L]])
                else return(ret)
            } else stop('plausible.type not supported', call.=FALSE)
        }
        if(return.acov && MI != 0)
            stop('simultaneous impute and return.acov option not supported', call.=FALSE)
	    if(return.acov && returnER)
	        stop('simultaneous returnER and return.acov option not supported', call.=FALSE)
        if(!is.null(response.pattern)){
            if(is.data.frame(response.pattern))
                response.pattern <- as.matrix(response.pattern)
            if(!is.matrix(response.pattern))
                response.pattern <- matrix(response.pattern, 1L,
                                           dimnames=list(NULL, names(response.pattern)))
            response.pattern <- check_response.pattern(response.pattern, object)
            if(is.null(covdata) && .hasSlot(object@Model$lrPars, 'beta')){
                if(method %in% c('EAP', 'MAP'))
                    stop('covdata must be supplied with response.pattern for latent regression models',
                         call.=FALSE)
                # the covariates are not used by the ML and WLE estimators
                if(method %in% c('ML', 'WLE'))
                    object@Model$lrPars <- object@ParObjects$lrPars <- list()
            }
            completely_missing <- which(rowSums(is.na(response.pattern)) == ncol(response.pattern))
            if(any(completely_missing))
                response.pattern <- response.pattern[-completely_missing, , drop=FALSE]
            nfact <- object@Model$nfact
            mins <- extract.mirt(object, 'mins')
            if(!all(mins == 0L))
                response.pattern <- response.pattern - matrix(mins, nrow(response.pattern),
                                                          ncol(response.pattern), byrow=TRUE)
            colnames(response.pattern) <- colnames(object@Data$data)
            newmod <- object
            # rotations, mixture models, and plausible values require the complete set of item
            # parameters, so lone patterns are duplicated to avoid the item subsetting performed below
            single_dup <- nrow(response.pattern) == 1L &&
                (object@Options$exploratory || mixture || plausible.draws > 0)
            if(single_dup){
                response.pattern <- response.pattern[c(1L, 1L), , drop=FALSE]
                if(!is.null(covdata)) covdata <- covdata[c(1L, 1L), , drop=FALSE]
            }
            if(nrow(response.pattern) > 1L){
                obs_K <- apply(response.pattern, 2L,
                               function(x) length(na.omit(unique(x))))
                if(any(object@Data$K < obs_K))
                    stop(c("response.pattern input contains more response categories than defined by the model. ",
                           "The following column(s) in response.pattern have more observed values ",
                           "than expected by the model: ",
                           which(object@Data$K < obs_K)), call.=FALSE)
                large <- suppressWarnings(mirt(response.pattern, nfact, technical=list(customK=object@Data$K),
                              large='return'))
                newmod@Data <- list(data=response.pattern, tabdata=large$tabdata2,
                                   tabdatalong=large$tabdata, Freq=large$Freq, ngroups=1L, covdata=covdata,
                                   K=extract.mirt(object, 'K'), mins=rep(0L, ncol(response.pattern)),
                                   nitems=ncol(response.pattern))
                if(!is.null(covdata)){
                    newmod@Data$fulldata <- list(large$tabdata)
                    lrPars <- newmod@ParObjects$lrPars
                    newmod@ParObjects$lrPars <-
                        make.lrdesign(covdata, attr(object@Model$lrPars, 'formula')[[1L]],
                                  factorNames = colnames(covdata), TOL=NA)
                    newmod@ParObjects$lrPars@beta <- lrPars@beta
                    attr(newmod@ParObjects$lrPars, 'population') <- lr_population(object)
                }
                pis <- NULL
                if(mixture){
                    newmod@ParObjects$pars <- object@ParObjects$pars
                    class(object) <- "MixtureClass"
                    pis <- do.call(c, lapply(coef(object, simplify=TRUE), function(x) as.numeric(x$class_proportion)))
                }
                ret <- fscores(newmod, rotate=rotate, Target=Target, full.scores=TRUE, mixture=mixture,
                               method=method, quadpts=quadpts, verbose=verbose, full.scores.SE=TRUE,
                               response.pattern=NULL, return.acov=return.acov, theta_lim=theta_lim,
                               MI=MI, mean=gmean, cov=gcov, custom_den=custom_den, QMC=QMC, QMC.type=QMC.type,
                               custom_theta=custom_theta, plausible.draws=plausible.draws,
                               plausible.type=plausible.type, start=start, pis=pis,
                               use_dentype_estimate=use_dentype_estimate, expected.info=expected.info,
                               item_weights=item_weights, ...)
                if(single_dup){
                    response.pattern <- response.pattern[1L, , drop=FALSE]
                    if(return.acov){
                        ret <- ret[1L]
                    } else if(plausible.draws > 1L){
                        ret <- lapply(ret, function(x) x[1L, , drop=FALSE])
                    } else ret <- ret[1L, , drop=FALSE]
                }
                if(plausible.draws > 0) return(ret)
                if(return.acov) return(ret)
                if(append_response.pattern) ret <- cbind(response.pattern, ret)
            } else {
                pick <- which(!is.na(response.pattern))
                rp <- response.pattern[,pick,drop=FALSE]
                large <- suppressWarnings(mirt(rp, nfact, large='return',
                                            technical=list(customK=object@Data$K[pick])))
                newmod@Data <- list(data=rp, tabdata=large$tabdata2, K=object@Data$K[pick],
                                    tabdatalong=large$tabdata, Freq=large$Freq, ngroups=1L,
                                    covdata=covdata, mins=rep(0L, ncol(response.pattern))[pick])
                if(length(object@Internals$CUSTOM.IND))
                    newmod@Internals$CUSTOM.IND <- c(1:length(pick))[
                        pick %in% object@Internals$CUSTOM.IND]
                if(!is.null(covdata)){
                    newmod@Data$fulldata <- list(large$tabdata)
                    lrPars <- newmod@ParObjects$lrPars
                    newmod@ParObjects$lrPars <-
                        make.lrdesign(covdata, attr(object@Model$lrPars, 'formula')[[1L]],
                                      factorNames = colnames(covdata), TOL=NA)
                    newmod@ParObjects$lrPars@beta <- lrPars@beta
                    attr(newmod@ParObjects$lrPars, 'population') <- lr_population(object)
                }
                newmod@ParObjects$pars <- newmod@ParObjects$pars[c(pick, length(newmod@ParObjects$pars))]
                newmod@Model$itemloc <- c(1L, 1L + cumsum(object@Data$K[pick]))
                ret <- fscores(newmod, rotate=rotate, Target=Target, full.scores=TRUE,
                               method=method, quadpts=quadpts, verbose=FALSE, full.scores.SE=TRUE,
                               response.pattern=NULL, return.acov=return.acov, theta_lim=theta_lim,
                               MI=MI, mean=gmean, cov=gcov, custom_den=custom_den, QMC=QMC, QMC.type=QMC.type,
                               custom_theta=custom_theta, item_weights=item_weights[pick],
                               start=start, use_dentype_estimate=use_dentype_estimate,
                               expected.info=expected.info, ...)
                if(return.acov) return(ret)
                if(append_response.pattern) ret <- cbind(response.pattern, ret)
            }
            if(return.acov) return(ret)
            if(!all(mins == 0L) && append_response.pattern)
                ret[,seq_len(ncol(response.pattern))] <- ret[,seq_len(ncol(response.pattern))] +
                    matrix(mins, nrow(ret), ncol(response.pattern), byrow=TRUE)
            ret <- add_completely.missing_back(ret, completely_missing)
            return(ret)
        }
        dots <- list(...)
        discrete <- FALSE
        if(object@Model$nfact > 3L && !QMC && !(AQ && method == 'EAP') &&
           method %in% c('EAP', 'EAPsum') && is.null(project))
            warning(paste0('High-dimensional models factor scores should use quasi-Monte Carlo ',
                           'or adaptive integration. Pass QMC=TRUE or AQ=TRUE'),
                    call.=FALSE)
        if(method == 'Discrete' || method == 'DiscreteSum'){
            discrete <- TRUE
            method <- ifelse(method == 'Discrete', 'EAP', 'EAPsum')
        }
        if(mixture) discrete <- TRUE
        if(method == 'classify' && !mixture)
            stop('classify method only applicable for MixtureClass object', call.=FALSE)
        mirtCAT <- FALSE
        if(!is.null(dots$mirtCAT)) mirtCAT <- TRUE
        pars <- object@ParObjects$pars
		K <- object@Data$K
        J <- length(K)
        CUSTOM.IND <- object@Internals$CUSTOM.IND
        prodlist <- if(mixture) object@Model$prodlist else attr(pars, 'prodlist')
        # latent class models have one score for each class (row of Theta)
        nfact <- if(discrete && !mixture) nrow(object@Model$Theta) else object@Model$nfact
        itemloc <- object@Model$itemloc
        gp <- if(!discrete) ExtractGroupPars(object@ParObjects$pars[[length(itemloc)]]) else list()
        mix_rot <- NULL
        if(mixture){
            # class membership probabilities do not depend on the factor rotation
            if(object@Options$exploratory && method != 'classify')
                mix_rot <- mixture_rotations(object, rotate=rotate, Target=Target)
        } else if(object@Options$exploratory && rotate != 'none'){
            so <- summary(object, SE = FALSE, rotate=rotate, Target=Target, verbose = FALSE)
            a0 <- t(sapply(pars[seq_len(J)], ExtractLambdas))
            a <- rotateLambdas(so, pars)
            for(i in seq_len(J))
                pars[[i]]@par[seq_len(nfact)] <- a[i, ]
            gp$gmeans <- rotate_means(a, a0, gp$gmeans)
            gp$gcov <- so$fcor
            object <- rotate_lrPars(object, a, a0)
        }
        if(!is.null(gmean)) gp$gmeans <- gmean
        if(!is.null(gcov)) gp$gcov <- gcov
        if(method == 'EAPsum' || method == 'EAPsum_2.0'){
            if(returnER) full.scores <- full.scores.SE <- TRUE
            if(!mixture) object@ParObjects$pars <- pars # includes the rotated slopes
            ret <- EAPsum(object, full.scores=full.scores, full.scores.SE=full.scores.SE,
                          quadpts=quadpts, gp=gp, verbose=verbose,
                          EAPsum.scores=EAPsum.scores,
                          item_weights=item_weights, return.acov=return.acov,
                          CUSTOM.IND=CUSTOM.IND, theta_lim=theta_lim,
                          discrete=discrete, QMC=QMC, QMC.type=QMC.type, den_fun=den_fun,
                          min_expected=min_expected, pis=pis, mixture=mixture, mix_rot=mix_rot,
                          use_dentype_estimate=use_dentype_estimate,
                          leave_missing=leave_missing, nfact=nfact,
                          version2 = method == 'EAPsum_2.0', lr_prior=is.null(gmean), ...)
            if(returnER) ret <- empirical_rxx(ret, T_as_X=isTRUE(list(...)$T_as_X))
            return(ret)
        }
		theta <- as.matrix(if(discrete || mixture) seq(theta_lim[1L], theta_lim[2L], length.out=quadpts)
		                   else quad_nodes(theta_lim, quadpts, pars[[J+1L]]))
		LR <- .hasSlot(object@Model$lrPars, 'beta')
		USETABDATA <- TRUE
		if(LR){
            if(!(method %in% c('EAP', 'MAP')))
                warning('Latent regression information only used in MAP and EAP estimates',
                        call.=FALSE)
            full.scores <- TRUE
            USETABDATA <- FALSE
		    gp$gmeans <- fixef(object)
		    tabdata <- object@Data$fulldata[[1L]]
            keep <- rep(TRUE, nrow(tabdata))
		} else {
    		tabdata <- object@Data$tabdatalong
    		keep <- object@Data$Freq[[1L]] > 0L
    		tabdata <- tabdata[keep, , drop=FALSE]
		}
		SEscores <- scores <- matrix(0, nrow(tabdata), nfact)
		if(mixture && method == 'classify')
		    scores <- matrix(0, nrow(tabdata), length(pis))
		drop <- rowSums(tabdata) == 0L
		scores[drop, ] <- SEscores[drop, ] <- NA
        list_SEscores <- list_scores <- vector('list', MI)
        if(MI == 0) MI <- 1
        impute <- MI > 1
        opars <- pars
        estHess <- !full.scores | return.acov | full.scores.SE
        if(impute){
            if(length(object@vcov) == 1L)
                stop('Stop an information matrix must be computed for imputations', call.=FALSE)
            if(!object@OptimInfo$secondordertest){
                stop('Information matrix is not positive definite', call.=FALSE)
            } else {
                names <- colnames(object@vcov)
                imputenums <- as.numeric(sapply(names, function(x, split){
                    strsplit(x, split=split)[[1L]][2L]
                }, split='\\.'))
                covB <- object@vcov
            }
            pre.ev <- eigen(covB)
        }
        for(mi in seq_len(MI)){
            if(impute){
                while(TRUE){
                    pars <- try(imputePars(pars=opars, imputenums=imputenums,
                                       constrain=object@Model$constrain, pre.ev=pre.ev), silent=TRUE)
                    if(!is(pars, 'try-error')) break
                }
            }
            if(method == 'EAP_general'){
                blist <- extract.mirt(object, 'bfactor')
                if(is.null(blist$specific))
                    stop('EAP_general only applicable when model was estimated with bfactor()', call.=FALSE)
                nspec <- ncol(blist$sitems)
                ngen <- extract.mirt(object, 'nfact') - nspec
                theta <- theta.unique <- seq(theta_lim[1L],theta_lim[2L],length.out = quadpts)
                Theta <- thetaComb(theta, ngen + 1)
                theta <- thetaComb(theta, ngen)
                prior <- den_fun(theta, mean=gp$gmeans[1:ngen],
                                 sigma=gp$gcov[1:ngen, 1:ngen, drop=FALSE], ...) # for generals only
                prior <- prior/sum(prior)
                Theta <- ThetaShort <- cbind(Theta, matrix(Theta[,2], nrow=nrow(Theta), ncol=nspec-1))
                sprior <- den_fun(matrix(theta.unique), mean=gp$gmeans[ngen+1], sigma=gp$gcov[ngen+1, ngen+1], ...)
                sprior <- sprior/sum(sprior)
                nfact <- ngen
            }
            if(AQ){
                if(method != 'EAP' || discrete || LR || QMC || !is.null(custom_den) ||
                   !is.null(custom_theta) || use_dentype_estimate || !is.null(project) ||
                   !(pars[[J+1L]]@dentype %in% c('Gaussian', 'bfactor')))
                    stop(paste0('AQ = TRUE only supported for method = \'EAP\' with Gaussian ',
                                'latent traits (no latent regression, QMC, custom_den, ',
                                'custom_theta, or use_dentype_estimate)'), call.=FALSE)
                tmp <- EAP_AQ(pars=pars, tabdata=tabdata, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                              gp=gp, prodlist=prodlist, quadpts=quadpts,
                              item_weights_long=item_weights_long, return.acov=return.acov)
                tmp[drop, ] <- NA
            } else if(nfact < 3 || method %in% c('EAP', 'EAP_general', 'classify') && !mirtCAT){
                if(discrete){
                    ThetaShort <- Theta <- object@Model$Theta
                    if(mixture && length(prodlist) > 0L)
                        Theta <- prodterms(Theta, prodlist)
                    W <- if(mixture) do.call(c, object@Internals$Prior) else object@Internals$Prior[[1L]]
                } else {
                    if(method != 'EAP_general'){
                        if(is.null(custom_theta)){
                            ThetaShort <- Theta <- if(QMC){
                                tmp <- QMC_quad(npts=quadpts, nfact=nfact, random.type=QMC.type)
                                Theta_meanSigma_shift(tmp, gp$gmeans, gp$gcov)
                            } else thetaComb(theta,nfact)
                        } else {
                            if(ncol(custom_theta) != object@Model$nfact)
                                stop('ncol(custom_theta) does not match model', call.=FALSE)
                            ThetaShort <- Theta <- custom_theta
                        }
                        if(length(prodlist) > 0L)
                            Theta <- prodterms(Theta,prodlist)
                        W <- if(QMC) rep(1, nrow(Theta)) else
                            den_fun(ThetaShort, mean=gp$gmeans, sigma=gp$gcov, quad=LR, ...)
                        W <- W/sum(W)
                    }
                }
                if(use_dentype_estimate){
                    Theta <- ThetaShort <- object@Model$Theta
                    W <- object@Internals$Prior[[1L]]
                    if(method != 'MAP') den_fun <- pars[[J+1L]]@den
                }
                itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                              CUSTOM.IND=CUSTOM.IND, pis=pis)
                itemtrace <- t(t(itemtrace)^item_weights_long)
                if(!is.null(project)){
                    stopifnot(length(project) == 1)
                    ThetaS <- thetaComb(theta,nfact-1)
                    WS <- den_fun(ThetaS, mean=gp$gmeans[-project],
                                  sigma=gp$gcov[-project,-project, drop=FALSE], quad=LR, ...)
                    WS <- WS / sum(WS)
                    Theta <- matrix(theta)
                    W <- den_fun(Theta, mean=gp$gmeans[project],
                                 sigma=gp$gcov[project,project, drop=FALSE], quad=LR, ...)
                    W <- W / sum(W)
                    newitemtrace <- matrix(0, nrow(Theta), ncol(itemtrace))
                    for(i in 1:nrow(Theta)){
                        pick <- ThetaShort[,project] == Theta[i]
                        newitemtrace[i,] <- colSums(itemtrace[pick, ] * WS)
                    }
                    ThetaShort <- Theta
                    itemtrace <- newitemtrace
                    nfact <- 1
                }
                log_itemtrace <- log(itemtrace)
                if(mixture) ThetaShort <- thetaStack(ThetaShort, length(pis), mix_rot)
                if(method == 'classify')
                    tmp <- myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L, progress=verbose,
                                   FUN=EAP_classify, log_itemtrace=log_itemtrace,
                                   tabdata=tabdata, W=W, nclass=length(pis))
                else if(method == 'EAP' && return.acov){
                    tmp <- myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L, FUN=EAP, progress=verbose,
                                   log_itemtrace=log_itemtrace,
                                   tabdata=tabdata, ThetaShort=ThetaShort, W=W, return.acov=TRUE,
                                   scores=scores, classify=discrete & !mixture, hessian=TRUE)
                } else if(method == 'EAP_general' && return.acov){
                    tmp <- myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L,
                                   FUN=EAP_general, progress=verbose,
                                   log_itemtrace=log_itemtrace, theta=theta, Theta=Theta,
                                   sprior=sprior, prior=prior, blist=blist,
                                   tabdata=tabdata, ThetaShort=ThetaShort, return.acov=TRUE,
                                   scores=scores, hessian=TRUE)
                } else {
                    tmp <- if(method == 'EAP_general'){
                        myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L,
                                FUN=EAP_general, progress=verbose,
                                log_itemtrace=log_itemtrace, theta=theta, Theta=Theta,
                                sprior=sprior, prior=prior, blist=blist,
                                tabdata=tabdata, ThetaShort=ThetaShort, scores=scores)
                    } else {
                        myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L, FUN=EAP, progress=verbose,
                                log_itemtrace=log_itemtrace, classify=discrete & !mixture,
                                tabdata=tabdata, ThetaShort=ThetaShort, W=W, scores=scores,
                                hessian=estHess && method == 'EAP', return_zeros=method != 'EAP')
                    }
                }
                if(method == 'classify') scores <- tmp
                else if(!(return.acov && method %in% c('EAP', 'EAP_general'))){
                    scores <- tmp[ ,seq_len(nfact), drop = FALSE]
                    SEscores <- tmp[ , seq_len(nfact) + nfact, drop = FALSE]
                }
            }
            if(!is.null(start) && method != "EAP"){ #replace scores with start
                if(all(dim(scores) == dim(start)))
                    scores <- start
            }
    		if(method %in% c("EAP", 'EAP_general', 'classify')){
                #do nothing
    		} else if(method == "MAP"){
                tmp <- myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L, FUN=MAP, progress=verbose,
                               scores=scores, pars=pars, item_weights=item_weights_long,
                               tabdata=tabdata, itemloc=itemloc, gp=gp, prodlist=prodlist, den_fun=den_fun,
                               CUSTOM.IND=CUSTOM.IND, return.acov=return.acov, hessian=estHess,
                               ...)
    		} else if(method == "ML"){
                isna <- apply(object@Data$tabdata[,-ncol(object@Data$tabdata),drop=FALSE], 1L,
                              function(x) sum(is.na(x)))[keep]
                # a pattern has ML -Inf (+Inf) when every answered item is in the category that
                # dominates as theta -> -Inf (+Inf). For ordinal items with positive slopes this
                # is the lowest (highest) category, but not for nominal items or negative slopes
                lowcat <- rep(1L, J)
                highcat <- K
                if(nfact == 1L){
                    for(i in seq_len(J)){
                        if(pars[[i]]@nfixedeffects > 0L) next
                        P <- try(ProbTrace(pars[[i]], matrix(c(-30, 30))), silent=TRUE)
                        if(is(P, 'try-error') || any(!is.finite(P))) next
                        lowcat[i] <- which.max(P[1L, ])
                        highcat[i] <- which.max(P[2L, ])
                    }
                }
    			allzero <- (rowSums(tabdata[,itemloc[-length(itemloc)] + lowcat - 1L, drop=FALSE]) + isna) == J
    			allmcat <- (rowSums(tabdata[,itemloc[-length(itemloc)] + highcat - 1L, drop=FALSE]) + isna) == J
    			scores[allmcat,] <- Inf
                SEscores[allmcat,] <- NA
                scores[allzero,] <- -Inf
                SEscores[allzero,] <- NA
                tmp <- myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L, FUN=ML, progress=verbose,
                               scores=scores, pars=pars, item_weights=item_weights_long,
                               tabdata=tabdata, itemloc=itemloc, gp=gp, prodlist=prodlist, den_fun=NULL,
                               CUSTOM.IND=CUSTOM.IND, return.acov=return.acov, hessian=estHess,
                               ...)
    		} else if(method == 'WLE'){
    		    DERIV <- vector('list', extract.mirt(object, 'nitems'))
    		    cls <- sapply(object@ParObjects$pars, class)
    		    for(i in seq_len(length(cls)-1L))
    		        DERIV[[i]] <- selectMethod(DerivTheta, c(cls[i], 'matrix'))
                # raw responses in the rows of tabdata, which omits patterns that are not in the group
                dat <- if(USETABDATA) object@Data$tabdata[keep, , drop=FALSE] else object@Data$data
                # arguments for nlm() need the person-by-person estimation
                all_persons <- nfact == 1L && !length(prodlist) &&
                    !any(names(list(...)) %in% names(formals(nlm)))
                tmp <- if(all_persons)
                    WLE_all(scores=scores, pars=pars, item_weights=item_weights_long,
                            tabdata=tabdata, itemloc=itemloc, DERIV=DERIV, CUSTOM.IND=CUSTOM.IND,
                            hessian=estHess, data=dat, return.acov=return.acov, ...)
                else myApply(X=matrix(seq_len(nrow(scores))), MARGIN=1L, FUN=WLE, progress=verbose,
                               scores=scores, pars=pars, item_weights=item_weights_long,
                               tabdata=tabdata, itemloc=itemloc, gp=gp, prodlist=prodlist, DERIV=DERIV,
                               CUSTOM.IND=CUSTOM.IND, hessian=estHess, data=dat, ...)
            } else {
                stop('method not defined', call.=FALSE)
            }

    		if(return.acov){
    		    scores <- tmp
    		    converge_info_vec <- rep(1, nrow(scores))
                if(ncol(scores) != nfact^2) scores <- t(scores) # one row per pattern
    		} else {
    		    if(method != 'classify'){
    		        scores <- tmp[ ,seq_len(nfact), drop = FALSE]
    		        SEscores <- tmp[ , seq_len(nfact) + nfact, drop = FALSE]
    		        factorNames <- if(discrete && !mixture) paste0('Class_', seq_len(nfact))
    		            else extract.mirt(object, 'factorNames')
    		        if(!is.null(project))
    		            factorNames <- factorNames[project]
    		        colnames(scores) <- factorNames[!grepl('\\(',factorNames)][1:nfact]
    		        converge_info_vec <- tmp[,ncol(tmp)]
    		    } else converge_info_vec <- rep(1L, nrow(scores))
    		    if(impute){
    		        list_SEscores[[mi]] <- SEscores
    		        list_scores[[mi]] <- scores
    		    }
    		}
        }
        if(impute){
            tmp <- averageMI(list_scores, list_SEscores, as.data.frame=FALSE)
            scores <- tmp[[1L]]
            SEscores <- tmp[[2L]]
        }
        if(any(is.na(scores) & !is.nan(scores)))
            warning('NAs returned for response patterns with no data. Consider removing',
                    call.=FALSE)
        if(expected.info)
            SEscores[is.finite(scores)] <- 1/sqrt(testinfo(object, scores[is.finite(scores)]))
		if (full.scores){
            if(USETABDATA){
                tabdata2 <- object@Data$tabdata[keep, , drop=FALSE]
                stabdata2 <- apply(tabdata2, 1, paste, sep='', collapse = '/')
                sfulldata <- apply(object@Data$data, 1, paste, sep='', collapse = '/')
                scoremat <- scores[match(sfulldata, stabdata2), , drop = FALSE]
                if(discrete && (!mixture || method == 'classify'))
                    colnames(scoremat) <- paste0("Class_", 1:ncol(scoremat))
                if(return.acov){
                    ret <- vector('list', nrow(scoremat))
                    for(i in seq_len(nrow(scoremat)))
                        ret[[i]] <- matrix(scoremat[i,], nfact, nfact)
                    names(ret) <- seq_len(nrow(scoremat))
                    return(ret)
                }
                SEscoremat <- SEscores[match(sfulldata, stabdata2), , drop = FALSE]
                converge_info_mat <- converge_info_vec[match(sfulldata, stabdata2)]
    			colnames(scoremat) <- colnames(scores)
    			if(method != 'classify')
    			    colnames(SEscoremat) <- paste0('SE_',colnames(scores))
            } else {
                scoremat <- scores
                if(discrete && (!mixture || method == 'classify'))
                    colnames(scoremat) <- paste0("Class_", 1:ncol(scoremat))
                SEscoremat <- SEscores
                converge_info_mat <- converge_info_vec
                if(return.acov){
                    ret <- vector('list', nrow(scoremat))
                    for(i in seq_len(nrow(scoremat)))
                        ret[[i]] <- matrix(scoremat[i,], nfact, nfact)
                    names(ret) <- seq_len(nrow(scoremat))
                    return(ret)
                } else colnames(SEscoremat) <- paste0('SE_',colnames(scores))
            }
		    if(discrete && (!mixture || method == 'classify'))
		        colnames(scoremat) <- paste0("Class_", 1:ncol(scoremat))
            if(full.scores.SE)
                scoremat <- cbind(scoremat, SEscoremat)
            if(method == 'classify')
                colnames(scoremat) <- paste0("CLASS_", 1L:ncol(scoremat))
            if(full.scores && !leave_missing){
                completely_missing <- extract.mirt(object, 'completely_missing')
                scoremat <- add_completely.missing_back(scoremat, completely_missing)
            }
            if(any(na.omit(converge_info_mat) != 1)){
                completely_missing <- extract.mirt(object, 'completely_missing')
                converge_info_mat <- as.vector(add_completely.missing_back(matrix(converge_info_mat),
                                                                           completely_missing))
                attr(scoremat, 'converge_info_code') <- converge_info_mat
                whc <- which(converge_info_mat != 1)
                warning(paste0("The following factor score estimates failed to converge successfully:\n    ",
                               paste0(whc, collapse=',')), call.=FALSE)
                attr(scoremat, 'failed2converge') <- whc
            }
            scoremat <- as.mirt_matrix(scoremat)
            return(scoremat)
		} else {
            if(return.acov){
                ret <- vector('list', nrow(scores))
                for(i in seq_len(nrow(scores)))
                    ret[[i]] <- matrix(scores[i,], nfact, nfact)
                names(ret) <- paste0('pattern_', 1:nrow(scores))
                return(ret)
            }
		    if(!method == 'classify'){
                r <- object@Data$Freq[[1L]]
                T <- E <- matrix(NA, 1L, ncol(scores))
                for(i in seq_len(nrow(scores))){
                    if(any(scores[i, ] %in% c(Inf, -Inf))) next
                    T <- rbind(T, matrix(rep(scores[i, ], r[i]), ncol=ncol(scores), byrow = TRUE))
                    E <- rbind(E, matrix(rep(SEscores[i, ], r[i]), ncol=ncol(scores), byrow = TRUE))
                }
                T <- na.omit(T)
                E <- na.omit(E)
                if(dots$T_as_X)
                    reliability <- 1 - colMeans(E^2) / (diag(var(T)))
                else
                    reliability <- diag(var(T)) / (diag(var(T)) + colMeans(E^2))
                names(reliability) <- colnames(scores)
                if(returnER) return(reliability)
    			if(verbose && !discrete){
                    cat("\nMethod: ", method)
    			    if(object@Options$exploratory) cat("\nRotate: ", rotate)
                    cat("\n\nEmpirical Reliability:\n\n")
                    print(round(reliability, 4))
    			}
    			colnames(SEscores) <- paste('SE_', colnames(scores), sep='')
                ret <- cbind(object@Data$tabdata[keep, ,drop=FALSE],scores,SEscores)
                if(nrow(ret) > 1L) ret <- ret[do.call(order, as.data.frame(ret[,seq_len(J)])), ]
		    } else {
		        colnames(scores) <- paste0('Class_', 1L:ncol(scores))
		        ret <- cbind(object@Data$tabdata[keep, ,drop=FALSE],scores)
		    }
		    ret <- as.mirt_matrix(ret)
			return(ret)
		}
	}
)

#------------------------------------------------------------------------------
setMethod(
    f = "fscores.internal",
    signature = 'DiscreteClass',
    definition = function(object, rotate, full.scores = FALSE, method = "EAP",
                          quadpts = NULL, response.pattern = NULL, theta_lim, MI,
                          returnER = FALSE, verbose = TRUE, gmean, gcov,
                          full.scores.SE, return.acov = FALSE, ...)
    {
        class(object) <- 'MultipleGroupClass'
        if(!any(method %in% c('EAP', 'EAPsum')))
            stop('Only EAP and EAPsum methods are supported for DiscreteClass objects', call.=FALSE)
        method <- ifelse(method == 'EAP', 'Discrete', 'DiscreteSum')
        ret <- fscores(object, full.scores=full.scores, method=method, quadpts=quadpts,
                       response.pattern=response.pattern, returnER=FALSE, verbose=verbose,
                       mean=gmean, cov=gcov, theta_lim=theta_lim, MI=MI,
                       full.scores.SE=FALSE, return.acov = FALSE, rotate='none', ...)
        if(!full.scores){
            if(method == 'Discrete'){
                nclass <- nrow(object@Model$Theta)
                ret <- lapply(ret, function(x) x[,seq_len(ncol(x)-nclass)])
            }
        }
        if(length(ret) == 1L) ret <- ret[[1L]]
        return(ret)
    }
)

#------------------------------------------------------------------------------
setMethod(
    f = "fscores.internal",
    signature = 'MultipleGroupClass',
    definition = function(object, rotate, full.scores = FALSE, method = "EAP",
                          quadpts = NULL, response.pattern = NULL, theta_lim, MI,
                          returnER = FALSE, verbose = TRUE, gmean, gcov,
                          full.scores.SE, return.acov = FALSE, QMC, plausible.draws,
                          leave_missing = FALSE, ...)
    {
        pars <- object@ParObjects$pars
        ngroups <- length(pars)
        for(g in seq_len(ngroups))
            class(pars[[g]]) <- 'SingleGroupClass'
        ret <- vector('list', length(pars))
        for(g in seq_len(ngroups)){
            tmp_obj <- MGC2SC(object, g)
            ret[[g]] <- fscores(tmp_obj, rotate = rotate, full.scores=full.scores, method=method,
                           quadpts=quadpts, returnER=returnER, verbose=verbose, theta_lim=theta_lim,
                           mean=gmean[[g]], cov=gcov[[g]], MI=MI, plausible.draws=plausible.draws,
                           full.scores.SE=full.scores.SE, return.acov=return.acov, QMC=QMC,
                           leave_missing=TRUE, ...)
            if(plausible.draws == 1L) ret[[g]] <- list(ret[[g]])
        }
        names(ret) <- object@Data$groupNames
        if(plausible.draws > 0){
            pv <- plausible.draws
            out <- matrix(NA, nrow(object@Data$data), ncol(ret[[1L]][[1L]]))
            out2 <- vector('list', pv)
            colnames(out) <- colnames(ret[[1L]][[1L]])
            for(i in seq_len(pv)){
                for(g in seq_len(object@Data$ngroups)){
                    wch <- which(object@Data$group == object@Data$groupNames[g])
                    for(j in seq_len(ncol(ret[[1L]][[1L]])))
                        out[wch, j] <- ret[[g]][[i]][,j]
                }
                out2[[i]] <- out
            }
            if(plausible.draws == 1L) out2 <- out2[[1L]]
            return(out2)
        }
        if(full.scores){
            if(return.acov){
                group <- object@Data$group
                groupNames <- object@Data$groupNames
                count <- numeric(length(groupNames))
                out <- vector('list', length(group))
                for(i in seq_len(length(group))){
                    which <- which(groupNames %in% group[i])
                    count[which] <- count[which] + 1L
                    out[[i]] <- ret[[which]][[count[which]]]
                }
                names(out) <- seq_len(length(out))
                return(out)
            }
            out <- matrix(NA, nrow(object@Data$data), ncol(ret[[1L]]))
            colnames(out) <- colnames(ret[[1L]])
            for(g in seq_len(object@Data$ngroups)){
                wch <- which(object@Data$group == object@Data$groupNames[g])
                for(j in seq_len(ncol(ret[[1L]])))
                    out[wch, j] <- ret[[g]][,j]
            }
            ret <- out
            rownames(ret) <- rownames(object@Data$data)
            if(!leave_missing)
                ret <- add_completely.missing_back(ret,
                                    extract.mirt(object, 'completely_missing'))
        }
        if(is.data.frame(ret))
            ret <- as.mirt_matrix(ret)
        return(ret)
    }
)

#------------------------------------------------------------------------------
setMethod(
    f = "fscores.internal",
    signature = 'MixtureClass',
    definition = function(object, gmeans, gcov, method, ...)
    {
        class(object) <- 'SingleGroupClass'
        pis <- extract.mirt(object, 'pis')
        if(!method %in% c('EAP', 'EAPsum', 'classify'))
            stop('factor score method not currently supported for mixture models', call.=FALSE)
        fscores.internal(object, mixture = TRUE, method=method,
                gmean=NULL, gcov=NULL, pis=pis, ...)
    }
)

#------------------------------------------------------------------------------

# MAP scoring for mirt
MAP.mirt <- function(Theta, pars, patdata, itemloc, gp, prodlist, CUSTOM.IND, ID,
                     item_weights, ML=FALSE, den_fun, max_theta, ...)
{
    if(any(abs(Theta) > max_theta)) return(1e10)
    Theta <- matrix(Theta, nrow=1L)
    ThetaShort <- Theta
    if(length(prodlist) > 0L)
        Theta <- prodterms(Theta,prodlist)
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                  CUSTOM.IND=CUSTOM.IND)
    itemtrace <- itemtrace^item_weights
    L <- sum(log(itemtrace)[as.logical(patdata)])
    mu <- if(is.matrix(gp$gmeans)) gp$gmeans[ID, ] else gp$gmeans
    if(!ML){
        prior <- den_fun(ThetaShort, mean=mu, sigma=gp$gcov, ...)
        if(prior < 1e-200) prior <- 1e-200
    }
    L <- ifelse(ML, -L, (-1)*(L + log(prior)))
    L
}

WLE.mirt <- function(Theta, pars, patdata, itemloc, gp, prodlist, CUSTOM.IND, ID, data, DERIV,
                     item_weights, max_theta, T_as_X)
{
    if(any(abs(Theta) > max_theta)) return(1e10)
    Theta <- matrix(Theta, nrow=1L)
    ThetaShort <- Theta
    if(length(prodlist) > 0L)
        Theta <- prodterms(Theta,prodlist)
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                  CUSTOM.IND=CUSTOM.IND)
    L <- sum(log(itemtrace^item_weights)[as.logical(patdata)])
    # the information of each item is weighted in the same way as its log-likelihood
    w <- item_weights[itemloc[-length(itemloc)]]
    if(ncol(Theta) == 1L){
        infos <- numeric(length(data))
        for(i in seq_len(length(infos))){
            if(!is.na(data[i]))
                infos[i] <- w[i] * ItemInfo2(x=pars[[i]], Theta=Theta, total.info=TRUE, DERIV=DERIV[[i]],
                                      P=itemtrace[,itemloc[i]:(itemloc[i+1L]-1L),drop=FALSE])
        }
        infos <- sum(infos)
    } else {
        infos <- matrix(0, ncol(Theta), ncol(Theta))
        for(i in seq_len(length(data))){
            if(!is.na(data[i]))
                infos <- infos + w[i] * ItemInfo2(x=pars[[i]], Theta=Theta, total.info=TRUE,
                                           MD=TRUE, DERIV=DERIV[[i]],
                                           P=itemtrace[,itemloc[i]:(itemloc[i+1L]-1L),drop=FALSE])
        }
        # information about the latent traits when there are also product terms (chain rule)
        if(length(prodlist) > 0L){
            jac <- prodterms_jacobian(ThetaShort, prodlist)
            infos <- t(jac) %*% infos %*% jac
        }
        infos <- det(infos)
        if(closeEnough(infos, -1e-20, 1e-20))
            stop('Information matrix has a determinant of 0', call.=FALSE)
    }
    return(-(log(sqrt(infos)) + L))
}

gradnorm.WLE <- function(Theta, pars, patdata, itemloc, gp, prodlist,
                         CUSTOM.IND, item_weights){
    Theta <- matrix(Theta, nrow=1L)
    if(length(prodlist) > 0L)
        Theta <- prodterms(Theta,prodlist)
    nfact <- ncol(Theta)
    itemtrace <- matrix(0, ncol=length(patdata), nrow=nrow(Theta))
    dP <- d2P <- vector('list', nfact)
    for(i in seq_len(nfact))
        dP[[i]] <- d2P[[i]] <- itemtrace
    I <- numeric(1)
    dW <- dL <- numeric(nfact)
    itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                  CUSTOM.IND=CUSTOM.IND)
    itemtrace <- itemtrace^item_weights
    for (i in seq_len(length(itemloc)-1L)){
        deriv <- DerivTheta(x=pars[[i]], Theta=Theta)
        for(k in seq_len(nfact)){
            dPitem <- d2Pitem <- matrix(0, 1, length(deriv[[1L]]))
            for(j in seq_len(length(deriv[[1L]]))){
                dPitem[1, j] <- deriv$grad[[j]][ ,k]
                d2Pitem[1, j] <- deriv$hess[[j]][ ,k]
            }
            dP[[k]][ ,itemloc[i]:(itemloc[i+1L] - 1L)] <- dPitem
            d2P[[k]][ ,itemloc[i]:(itemloc[i+1L] - 1L)] <- d2Pitem
            dW[k] <- dW[k] + sum(dPitem * d2Pitem / itemtrace[ ,itemloc[i]:(itemloc[i+1L] - 1L)])
        }
        I <- I + iteminfo(x=pars[[i]], Theta=Theta)
    }
    dW <- 1/(2*I^2) * dW
    for(i in seq_len(nfact))
        dL[i] <- sum(patdata * dP[[i]] / itemtrace)
    grad <- dL + dW*I
    MIN <- sum(grad^2)
    MIN
}

EAPsum <- function(x, full.scores = FALSE, full.scores.SE = FALSE,
                   quadpts = NULL, S_X2 = FALSE, gp, verbose, CUSTOM.IND,
                   theta_lim, discrete, mixture, QMC, QMC.type = 'Halton', den_fun, min_expected,
                   which.items = 2:length(x@ParObjects$pars)-1,
                   use_dentype_estimate = FALSE, pis, leave_missing,
                   item_weights = rep(1, extract.mirt(x, 'nitems')),
                   EAPsum.scores, return.acov, nfact, version2 = FALSE, mix_rot = NULL,
                   lr_prior = TRUE, smax = NULL, ...){
    calcL1 <- function(itemtrace, K, itemloc){
        .Call('calcL1_cpp', itemtrace, as.integer(K), as.integer(itemloc))
    }
    collapseTotals <- function(table, min_expected){

        E <- table$expected
        O <- table$observed
        while(TRUE){
            small <- E < min_expected
            if(!any(small)) break
            for(i in seq_len(length(E)-1L)){
                if(small[i]){
                    E[i+1L] <- E[i+1L] + E[i]
                    O[i+1L] <- O[i+1L] + O[i]
                    O[i] <- E[i] <- NA
                }
            }
            if(small[i+1L]){
                E[i] <- E[i+1L] + E[i]
                O[i] <- O[i+1L] + O[i]
                O[i+1L] <- E[i+1L] <- NA
            }
            O <- na.omit(O)
            E <- na.omit(E)
        }
        df <- length(O) - 1L
        X2 <- sum((O - E)^2 / E)
        list(X2=X2, df=df)
    }

    K <- extract.mirt(x, 'K')
    prodlist <- if(mixture) x@Model$prodlist else attr(x@ParObjects$pars, 'prodlist')
    if(version2){
        blist <- extract.mirt(x, 'bfactor')
        if(is.null(blist$specific))
            stop('EAPsum_2.0 only applicable when model was estimated with bfactor()', call.=FALSE)
        L1_lst <- vector('list', ncol(blist$sitems))
        nspec <- length(L1_lst)
        stage2K <- integer(nspec)
        ngen <- extract.mirt(x, 'nfact') - nspec
        stopifnot("structure must resemble a bifactor model" = ngen == 1)
        theta <- theta.unique <- seq(theta_lim[1L],theta_lim[2L],length.out = quadpts)
        Theta <- thetaComb(theta, ngen + 1)
        Theta <- ThetaShort <- cbind(Theta, matrix(Theta[,2], nrow=nrow(Theta), ncol=nspec-1))
        prior <- den_fun(Theta, mean=gp$gmeans, sigma=gp$gcov, ...)
        prior <- prior/sum(prior)
        sprior <- den_fun(matrix(theta), mean=gp$gmeans[ngen+1], sigma=gp$gcov[ngen+1, ngen+1], ...)
        sprior <- sprior/sum(sprior)
    } else {
        if(discrete){
            Theta <- ThetaShort <- x@Model$Theta
            prior <- if(mixture) do.call(c, x@Internals$Prior) else lr_discrete_marginal(x)
        } else {
            nfact <- x@Model$nfact
            ThetaShort <- Theta <- if(QMC){
                tmp <- QMC_quad(npts=quadpts, nfact=nfact, random.type=QMC.type)
                Theta_meanSigma_shift(tmp, gp$gmeans, gp$gcov)
            } else {
                theta <- if(mixture) seq(theta_lim[1L],theta_lim[2L],length.out = quadpts)
                    else quad_nodes(theta_lim, quadpts, x@ParObjects$pars[[extract.mirt(x, 'nitems')+1L]])
                thetaComb(theta,nfact)
            }
            prior <- if(QMC) rep(1, nrow(Theta)) else
                den_fun(Theta, mean=gp$gmeans, sigma=gp$gcov, ...)
            prior <- prior/sum(prior)
            if(lr_prior && has_lr_population(x) && identical(den_fun, mirt_dmvnorm)){
                tmp <- lr_population_prior(x, Theta=Theta, sigma=gp$gcov, QMC=QMC)
                Theta <- ThetaShort <- tmp$Theta
                prior <- tmp$prior
            }
        }
    }
    if(length(prodlist) > 0L)
        Theta <- prodterms(Theta, prodlist)
    if(use_dentype_estimate){
        Theta <- ThetaShort <- x@Model$Theta
        prior <- x@Internals$Prior[[1L]]
    }

    pars <- x@ParObjects$pars
    J <- length(K)
    itemloc <- extract.mirt(x, 'itemloc')
    nfact <- if(discrete && !mixture) nrow(x@Model$Theta) else extract.mirt(x, 'nfact')
    if(version2){
        if(length(CUSTOM.IND))
            stop('Custom items not yet supported for EAPsum_2.0', call.=FALSE) ## TODO
        for(i in seq_len(nspec)){
            pick <- blist$specific == i
            if(i == 1) pick <- blist$specific == i | is.na(blist$specific)
            tmpitemloc <- c(1, cumsum(K[pick])+1)
            itemtrace <- computeItemtrace(pars=pars[c(which(pick), length(pars))],
                                          Theta=Theta, itemloc=tmpitemloc,
                                          CUSTOM.IND=CUSTOM.IND, pis=pis)
            item_weights_long <- rep(item_weights[pick], K[pick])
            itemtrace <- t(itemtrace)^item_weights_long
            tmp <- calcL1(itemtrace=itemtrace, K=K[pick], itemloc=tmpitemloc)
            L1 <- t(tmp$L1)
            stage2K[i] <- length(tmp$Sum.Scores)
            subL1 <- matrix(0, ncol(L1), length(theta))
            for(j in 1:length(theta))
                subL1[,j] <- colSums(L1[Theta[,1] == theta[j], ] * sprior)
            L1_lst[[i]] <- subL1
        }
        itemtrace <- do.call(rbind, L1_lst)
        K <- stage2K
        itemloc <- c(1, cumsum(K)+1)
        tmp <- calcL1(itemtrace=itemtrace, K=K, itemloc=itemloc)
        L1 <- tmp$L1
        Sum.Scores <- tmp$Sum.Scores
        Theta <- ThetaShort <- matrix(theta)
        prior <- den_fun(Theta, mean=gp$gmeans[1], sigma=gp$gcov[1,1], ...)
        prior <- prior/sum(prior)
        nfact <- 1
    } else {
        itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                      CUSTOM.IND=CUSTOM.IND, pis=pis)
        item_weights_long <- rep(item_weights, K)
        itemtrace <- t(itemtrace)^item_weights_long
        # tests with count items only require the total scores up to the largest one observed
        if(S_X2 && !is.null(smax))
            return(expected_count_tables(itemtrace, prior=as.vector(prior), itemloc=itemloc,
                                         which.items=which.items, smax=smax))
        tmp <- calcL1(itemtrace=itemtrace, K=K, itemloc=itemloc)
        L1 <- tmp$L1
        Sum.Scores <- tmp$Sum.Scores
    }
    if(S_X2){
        L1total <- L1 %*% prior
        Elist <- vector('list', J)
        for(i in which.items){
            KK <- K[-i]
            T <- itemtrace[c(itemloc[i]:(itemloc[i+1L]-1L)), , drop=FALSE]
            itemtrace2 <- itemtrace[-c(itemloc[i]:(itemloc[i+1L]-1L)), , drop=FALSE]
            if(i != J){
                itemloc2 <- itemloc[-i]
                itemloc2[i:J] <- itemloc2[i:J] - nrow(T)
            } else itemloc2 <- itemloc[-(J+1)]
            tmp <- calcL1(itemtrace=itemtrace2, K=KK, itemloc=itemloc2)
            E <- matrix(NA, nrow(L1total), nrow(T))
            for(j in 1L:(nrow(T)))
                E[1L:nrow(tmp$L1)+j-1L,j] <- tmp$L1 %*% (T[j,] * prior) /
                    L1total[1L:nrow(tmp$L1)+j-1L, ]
            Elist[[i]] <- E[-c(1L, nrow(E)), ]
        }
        return(Elist)
    }
    if(mixture) ThetaShort <- thetaStack(ThetaShort, length(pis), mix_rot)
    thetas <- SEthetas <- matrix(0, nrow(L1), nfact)
    if(return.acov){
        vcovs <- vector('list', nrow(thetas))
        names(vcovs) <- Sum.Scores
    }
    for(i in seq_len(nrow(thetas))){
        expLW <- L1[i,] * prior
        LW <- log(L1[i,]) + log(prior)
        maxLW <- max(LW)
        nc <- sum(exp(LW - maxLW)) * exp(maxLW)
        if(nc == 0){
            warning('Unable to compute normalization constant for EAPsum estimates. Returning NaNs',
                     call.=FALSE)
            thetas[i, ] <- SEthetas[i, ] <- NaN
        } else {
            if(!discrete || mixture){
                thetas[i, ] <- colSums(ThetaShort * expLW / nc)
                thetadif <- t((t(ThetaShort) - thetas[i,]))
                Thetaprod <- matrix(0, nrow(ThetaShort), nfact * (nfact + 1L)/2L)
                ind <- 1L
                for(k in seq_len(nfact)){
                    for(j in seq_len(nfact)){
                        if(k <= j){
                            Thetaprod[,ind] <- thetadif[,k] * thetadif[,j]
                            ind <- ind + 1L
                        }
                    }
                }
                vcov <- matrix(0, nfact, nfact)
                vcov[lower.tri(vcov, TRUE)] <- colSums(Thetaprod * expLW / nc)
                if(nfact > 1L) vcov <- vcov + t(vcov) - diag(diag(vcov))
                if(return.acov) vcovs[[i]] <- vcov
                SEthetas[i,] <- sqrt(diag(vcov))
            } else thetas[i, ] <- expLW / nc
        }
    }
    factorNames <- if(discrete && !mixture) paste0('Class_', seq_len(nfact))
        else extract.mirt(x, 'factorNames')
    if(version2) factorNames <- factorNames[1]
    colnames(thetas) <- factorNames[!grepl('\\(',factorNames)]
    colnames(SEthetas) <- paste0('SE_', colnames(thetas))
    ret <- data.frame(Sum.Scores=Sum.Scores + sum(x@Data$mins), thetas, SEthetas)
    rownames(ret) <- ret$Sum.Scores
    if(full.scores){
        dat <- x@Data$data
        adj <- extract.mirt(x, 'mins')
        dat <- t(t(dat) - adj)
        scores <- rowSums(dat)
        EAPscores <- ret[match(scores, Sum.Scores), -1L, drop=FALSE]
        if(return.acov)
            return(vcovs[match(scores, Sum.Scores)])
        pick <- if(full.scores.SE) seq_len(nfact*2) else 1L:nfact
        ret <- as.matrix(EAPscores[,pick, drop=FALSE])
        rownames(ret) <- NULL
        if(!leave_missing){
            completely_missing <- extract.mirt(x, 'completely_missing')
            ret <- add_completely.missing_back(ret, completely_missing)
        }
    } else {
        if(return.acov) return(vcovs)
        dat <- x@Data$data
        if(any(is.na(dat)))
            stop('EAPsum scores are not meaningful when data contains missing values. If possible, pass na.rm=TRUE',
                 call.=FALSE)
        sw <- fit_weights(x)
        if(is.null(sw)) sw <- rep(1, nrow(dat))
        E <- L1 %*% prior * sum(sw)
        adj <- mins <- extract.mirt(x, 'mins')
        dat <- t(t(dat) - adj)
        Otmp <- tapply(sw, rowSums(dat), sum)
        O <- matrix(0, nrow(E), 1)
        O[as.numeric(names(Otmp)) + 1L, 1] <- Otmp
        ret$observed <- as.numeric(O)
        ret$expected <- as.numeric(E)
        tmp <- collapseTotals(ret, min_expected)
        df <- tmp$df
        X2 <- tmp$X2
        pick <- seq_len(nfact)
        EX <- sum(Sum.Scores * rowSums(t(t(L1) * prior))) + sum(mins)
        VARX <- sum(( (Sum.Scores + sum(mins)) - EX)^2 *
                        rowSums(t(t(L1) * prior)))
        itemx <- matrix(0, nrow=length(K), ncol=2)
        colnames(itemx) <- c('E.x', 'VAR.x')
        rownames(itemx) <- if(version2) extract.mirt(x, 'factorNames')[-1]
          else extract.mirt(x, "itemnames")
        for(i in 1L:length(K)){
            si <- 0L:(K[i]-1L)
            px <- colSums(t(itemtrace[itemloc[i]:(itemloc[i+1L]-1L),]) * prior)
            ex <- sum(si * px)
            varx <- sum((si - ex)^2 * px)
            itemx[i,1L] <- ex + mins[i]
            itemx[i,2L] <- varx
        }
        got <- which(O > 0)
        w <- O[got]
        scores_var <- apply(thetas[got, pick, drop=FALSE], 2L, function(x)
            sum(w * (x - sum(w * x) / sum(w))^2) / (sum(w) - 1))
        error_var <- colSums(w * SEthetas[got, pick, drop=FALSE]^2) / sum(w)
        rxx <- scores_var / (scores_var + error_var)
        names(rxx) <- paste0('rxx_', colnames(thetas))
        fit <- data.frame(df=df, X2=X2, p.X2 = suppressWarnings(pchisq(X2, df, lower.tail=FALSE)))
        rxx.alpha <- (J / (J-1)) * (1 - sum(itemx[,2])/VARX)
        fit$SEM.alpha <- sqrt(VARX) * sqrt(1 - rxx.alpha)
        fit$rxx.alpha <- rxx.alpha
        fit <- cbind(fit, t(as.data.frame(rxx)))
        rownames(fit) <- 'stats'
        fit <- as.mirt_df(fit)
        if(EAPsum.scores){
            fit <- list(fit=fit,
                        Sum.Scores=as.mirt_df(data.frame(E.X=EX, VAR.X=VARX)),
                        Item.Scores=as.mirt_matrix(itemx))
        }
        attr(ret, 'fit') <- fit
        ret$std.res <- with(ret, sqrt( (observed - expected)^2 / expected))
        if(!all(item_weights == 1)){ # TODO can this be fixed?
            ret$expected <- NULL
            ret$std.res <- NULL
        }
        ret <- as.mirt_df(ret)
        if(verbose && !discrete && all(item_weights == 1)){
            print(attr(ret, 'fit'))
            cat('\n')
        }
    }
    ret
}

#local functions for apply
MAP <- function(ID, scores, pars, tabdata, itemloc, gp, prodlist, CUSTOM.IND, item_weights,
                hessian, mirtCAT = FALSE, return.acov = FALSE, den_fun, max_theta, ...){
    if(any(is.na(scores[ID, ])))
        return(c(scores[ID, ], rep(NA, ncol(scores))))
    if(mirtCAT){
        estimate <- try(nlm(MAP.mirt,scores[ID, ],pars=pars, patdata=tabdata[ID, ], den_fun=den_fun,
                            itemloc=itemloc, item_weights=item_weights,
                            gp=gp, prodlist=prodlist, max_theta=max_theta, hessian=hessian,
                            CUSTOM.IND=CUSTOM.IND, ID=ID, iterlim=1, stepmax=1e-20, ...))
    } else {
        estimate <- try(nlm(MAP.mirt,scores[ID, ],pars=pars, patdata=tabdata[ID, ], den_fun=den_fun,
                            itemloc=itemloc, item_weights=item_weights,
                            gp=gp, prodlist=prodlist, max_theta=max_theta, hessian=hessian,
                            CUSTOM.IND=CUSTOM.IND, ID=ID, ...))
    }
    if(is(estimate, 'try-error'))
        return(rep(NA, ncol(scores)*2 + 1L))
    if(hessian && any(diag(estimate$hessian) > 0)){
        vcov <- try(solve(estimate$hessian))
        if(return.acov) return(vcov)
        SEest <- try(sqrt(diag(vcov)))
    } else SEest <- rep(NA, ncol(scores))
    return(c(estimate$estimate, SEest, estimate$code))
}

ML <- function(ID, scores, pars, tabdata, itemloc, gp, prodlist, CUSTOM.IND,
               item_weights, hessian, return.acov = FALSE, den_fun, max_theta, ...){
    if(any(scores[ID, ] %in% c(-Inf, Inf, NA)))
        return(c(scores[ID, ], rep(NA, ncol(scores) + !return.acov)))
    estimate <- try(nlm(MAP.mirt,scores[ID, ],pars=pars,patdata=tabdata[ID, ], den_fun=NULL,
                        itemloc=itemloc, gp=gp, prodlist=prodlist, ML=TRUE, max_theta=max_theta,
                        hessian=hessian, item_weights=item_weights,
                        CUSTOM.IND=CUSTOM.IND, ID=ID, ...))
    if(is(estimate, 'try-error'))
        return(rep(NA, ncol(scores)*2 + 1L))
    est <- estimate$estimate
    if(hessian && any(diag(estimate$hessian) > 0)){
        pick <- diag(estimate$hessian) > 0
        if(!all(pick)){
            vcov_small <- try(solve(estimate$hessian[pick,pick,drop=FALSE]), TRUE)
            vcov <- matrix(0, length(pick), length(pick))
            vcov[pick,pick] <- vcov_small
        } else vcov <- try(solve(estimate$hessian), TRUE)
        SEest <- try(sqrt(diag(vcov)), TRUE)
        if(is(vcov, 'try-error') || is(SEest, 'try-error') || any(is.nan(SEest))){
            vcov <- matrix(NA, ncol(scores), ncol(scores))
            SEest <- rep(NA, ncol(scores))
        } else if(any(SEest > 30)){
            est[SEest > 30] <- Inf * sign(est[SEest > 30])
            SEest[SEest > 30] <- NA
        }
        if(return.acov) return(as.vector(vcov))
    } else SEest <- rep(NA, ncol(scores))
    # an estimate that ran into the max_theta bound diverged: the ML is infinite there
    diverged <- is.finite(est) & abs(est) > .95 * max_theta
    # nlm() can also stop earlier in a flat tail, where moving to the bound is not any worse
    for(i in which(is.finite(est) & abs(est) > 6 & !diverged)){
        bound <- ifelse(is.finite(est), est, sign(est) * max_theta)
        bound[i] <- sign(est[i]) * max_theta
        f.bound <- MAP.mirt(bound, pars=pars, patdata=tabdata[ID, ], den_fun=NULL, itemloc=itemloc,
                            gp=gp, prodlist=prodlist, ML=TRUE, max_theta=max_theta,
                            item_weights=item_weights, CUSTOM.IND=CUSTOM.IND, ID=ID)
        diverged[i] <- isTRUE(f.bound <= estimate$minimum + 1e-8)
    }
    if(any(diverged)){
        est[diverged] <- Inf * sign(est[diverged])
        SEest[diverged] <- NA
    }
    return(c(est, SEest, estimate$code))
}

WLE <- function(ID, scores, pars, tabdata, itemloc, gp, prodlist, CUSTOM.IND,
                hessian, item_weights, data, DERIV, return.acov=FALSE, max_theta, ...){
    if(any(is.na(scores[ID, ])))
        return(c(scores[ID, ], rep(NA, ncol(scores))))
    estimate <- try(nlm(WLE.mirt, scores[ID, ], pars=pars, patdata=tabdata[ID, ],
                        itemloc=itemloc, item_weights=item_weights,
                        gp=gp, prodlist=prodlist, data=data[ID, ], max_theta=max_theta,
                        hessian=hessian, CUSTOM.IND=CUSTOM.IND, ID=ID, DERIV=DERIV, ...))
    if(is(estimate, 'try-error'))
        return(rep(NA, ncol(scores)*2 + 1L))
    if(hessian){
        vcov <- try(solve(estimate$hessian))
        if(return.acov) return(vcov)
        SEest <- try(sqrt(diag(vcov)))
    } else SEest <- rep(NA, ncol(scores))
    return(c(estimate$estimate, SEest, estimate$code))
}

# WLE() for all persons at once in unidimensional models, where the objective function in
# WLE.mirt() is evaluated for every person in one call. Returns the same rows as WLE()
WLE_all <- function(scores, pars, tabdata, itemloc, CUSTOM.IND, hessian, item_weights, data,
                    DERIV, return.acov=FALSE, max_theta, ...){
    observed <- !is.na(data)
    fn <- function(theta, idx){
        Theta <- matrix(theta)
        itemtrace <- computeItemtrace(pars=pars, Theta=Theta, itemloc=itemloc,
                                      CUSTOM.IND=CUSTOM.IND)
        log_itemtrace <- log(t(t(itemtrace)^item_weights))
        log_itemtrace[tabdata[idx, , drop=FALSE] == 0] <- 0
        infos <- numeric(length(theta))
        for(i in seq_len(ncol(data))){
            pick <- observed[idx, i]
            if(!any(pick)) next
            # weighted in the same way as the log-likelihood
            infos[pick] <- infos[pick] + item_weights[itemloc[i]] *
                ItemInfo2(x=pars[[i]], Theta=Theta[pick, , drop=FALSE], DERIV=DERIV[[i]],
                          P=itemtrace[pick, itemloc[i]:(itemloc[i+1L]-1L), drop=FALSE])
        }
        rowSums(log_itemtrace) + suppressWarnings(log(infos)) / 2
    }
    opt <- crm_newton(fn, start=scores[ ,1L], max_theta=max_theta)
    vcov <- if(hessian) -1 / opt$hess else rep(NA_real_, nrow(scores))
    if(return.acov) return(matrix(vcov))
    cbind(opt$theta, suppressWarnings(sqrt(vcov)), opt$code)
}

# match the columns of response.pattern to the items by name, and set responses that are not one of
# the item's categories to NA
check_response.pattern <- function(response.pattern, object){
    itemnames <- colnames(object@Data$data)
    nms <- colnames(response.pattern)
    if(!is.null(nms) && !anyDuplicated(nms) && all(nms %in% itemnames) && !identical(nms, itemnames)){
        ret <- matrix(NA, nrow(response.pattern), length(itemnames),
                      dimnames=list(rownames(response.pattern), itemnames))
        ret[ ,nms] <- response.pattern
        response.pattern <- ret
    }
    if(ncol(response.pattern) != length(itemnames))
        stop('response.pattern must have one column for each item, or columns named after the items',
             call.=FALSE)
    mins <- extract.mirt(object, 'mins')
    K <- object@Data$K
    score <- t(t(response.pattern) - mins)
    invalid <- t(t(score) > K - 1) | score < 0 | score != round(score)
    invalid <- !is.na(invalid) & invalid
    if(any(invalid)){
        warning('response.pattern contains responses that are not categories of the fitted model, ',
                'which are treated as missing. See the following item(s): ',
                paste0(itemnames[colSums(invalid) > 0], collapse=', '), call.=FALSE)
        response.pattern[invalid] <- NA
    }
    response.pattern
}

# log(sum(exp(x))) without underflow
log_sum_exp <- function(x){
    m <- max(x)
    if(!is.finite(m)) return(m)
    m + log(sum(exp(x - m)))
}

# exp(LW) / sum(exp(LW)) without underflow; NULL if no finite weight exists
normalized_post_weights <- function(LW){
    maxLW <- max(LW)
    if(!is.finite(maxLW)) return(NULL)
    w <- exp(LW - maxLW)
    w / sum(w)
}

EAP <- function(ID, log_itemtrace, tabdata, ThetaShort, W, hessian, scores,
                return.acov = FALSE, return_zeros = FALSE, classify = FALSE){
    if(any(is.na(scores[ID, ])))
        return(c(scores[ID, ], rep(NA, ncol(scores))))
    nfact <- if(classify) nrow(ThetaShort) else ncol(ThetaShort)
    L <- rowSums(log_itemtrace[ ,as.logical(tabdata[ID,]), drop = FALSE])
    LW <- if(is.matrix(W)) L + log(W[ID, ]) else L + log(W)
    # normalised posterior weights on the log scale (avoids underflow for long tests)
    post <- normalized_post_weights(LW)
    if(is.null(post)){
        if(return_zeros){
            if(return.acov) return(matrix(NA, nfact, nfact))
            return(numeric(nfact*2L + 1L))
        }
        warning(paste0('Unable to compute normalization constant for EAP estimates; ',
                       'consider using MAP estimates instead. Returning NaNs'),
                call.=FALSE)
        return(c(rep(NaN, nfact*2), 0))
    }
    thetas <- if(!classify)
        colSums(ThetaShort * post)
    else post
    if(hessian && !classify){
        thetadif <- t((t(ThetaShort) - thetas))
        Thetaprod <- matrix(0, nrow(ThetaShort), nfact * (nfact + 1L)/2L)
        ind <- 1L
        for(i in seq_len(nfact)){
            for(j in seq_len(nfact)){
                if(i <= j){
                    Thetaprod[,ind] <- thetadif[,i] * thetadif[,j]
                    ind <- ind + 1L
                }
            }
        }
        vcov <- matrix(0, nfact, nfact)
        if(!classify){
            vcov[lower.tri(vcov, TRUE)] <- colSums(Thetaprod * post)
            if(nfact > 1L) vcov <- vcov + t(vcov) - diag(diag(vcov))
        }
        if(return.acov) return(vcov)
        SE <- sqrt(diag(vcov))
    } else SE <- rep(NA, nfact)
    return(c(thetas, SE, 1))
}

EAP_general <- function(ID, theta, Theta, sprior, prior, blist, log_itemtrace,
                        tabdata, ThetaShort, hessian = TRUE, scores,
                return.acov = FALSE, return_zeros = FALSE, classify = FALSE){

    if(any(is.na(scores[ID, ])))
        return(c(scores[ID, ], rep(NA, ncol(scores))))
    nfact <- ncol(ThetaShort)
    nspec <- ncol(blist$sitems)
    ngen <- nfact - nspec
    resp <- as.logical(tabdata[ID,])
    Plk <- matrix(0, nrow(theta), nspec)
    for(i in 1:nspec){
        pick <- blist$sitems[,i] == 1 & resp
        if(i == 1) pick & rowSums(blist$sitems == 0)
        log_itrace <- log_itemtrace[,pick]
        log_likelihood <- rowSums(log_itrace)
        for(j in 1:nrow(theta)){
            pick2 <- colSums(theta[j, ] == t(Theta[,1:ngen, drop=FALSE])) == ncol(theta)
            Plk[j, i] <- log_sum_exp(log_likelihood[pick2] + log(sprior))
        }
    }
    L <- rowSums(Plk)  # Plk holds log-likelihoods
    W <- prior
    LW <- if(is.matrix(W)) L + log(W[ID, ]) else L + log(W)
    # normalised posterior weights on the log scale (avoids underflow for long tests)
    post <- normalized_post_weights(LW)
    if(is.null(post)){
        if(return_zeros){
            if(return.acov) return(matrix(NA, ngen, ngen))
            return(numeric(ngen*2L + 1L))
        }
        warning(paste0('Unable to compute normalization constant for EAP estimates; ',
                       'consider using MAP estimates instead. Returning NaNs'),
                call.=FALSE)
        return(c(rep(NaN, ngen*2), 0))
    }
    thetas <- colSums(theta * post)
    if(hessian && !classify){
        thetadif <- t((t(theta) - thetas))
        Thetaprod <- matrix(0, nrow(theta), ngen * (ngen + 1L)/2L)
        ind <- 1L
        for(i in seq_len(ngen)){
            for(j in seq_len(ngen)){
                if(i <= j){
                    Thetaprod[,ind] <- thetadif[,i] * thetadif[,j]
                    ind <- ind + 1L
                }
            }
        }
        vcov <- matrix(0, ngen, ngen)
        if(!classify){
            vcov[lower.tri(vcov, TRUE)] <- colSums(Thetaprod * post)
            if(ngen > 1L) vcov <- vcov + t(vcov) - diag(diag(vcov))
        }
        if(return.acov) return(vcov)
        SE <- sqrt(diag(vcov))
    } else SE <- rep(NA, ngen)
    return(c(thetas, SE, 1))
}


EAP_classify <- function(ID, log_itemtrace, tabdata, W, nclass){
    L <- rowSums(log_itemtrace[ ,as.logical(tabdata[ID,]), drop = FALSE])
    LW <- if(is.matrix(W)) L + log(W[ID, ]) else L + log(W)
    # normalised posterior weights on the log scale (avoids underflow for long tests)
    post <- normalized_post_weights(LW)
    if(is.null(post)){
        warning('Unable to compute normalization constant for classification estimates',
                call.=FALSE)
        return(rep(NaN, nclass))
    }
    probs <- matrix(post, ncol=nclass)
    colSums(probs)
}

mixture_posterior <- function(object, pis, item_weights = NULL){
    nclass <- length(pis)
    pars <- object@ParObjects$pars
    itemloc <- object@Model$itemloc
    K <- object@Data$K
    Theta <- object@Model$Theta
    nfact <- ncol(Theta)
    nq <- nrow(Theta)
    W <- do.call(c, object@Internals$Prior)
    ThetaFull <- if(length(object@Model$prodlist)) prodterms(Theta, object@Model$prodlist) else Theta
    itemtrace <- computeItemtrace(pars=pars, Theta=ThetaFull, itemloc=itemloc,
                                  CUSTOM.IND=object@Internals$CUSTOM.IND, pis=pis)
    if(!is.null(item_weights))
        itemtrace <- t(t(itemtrace)^rep(item_weights, K))
    dat <- expand_fulldata(object)
    LL <- dat %*% t(log(itemtrace))
    LL <- LL - apply(LL, 1L, max)
    post <- t(t(exp(LL)) * W)
    post <- post / rowSums(post)
    N <- nrow(post)
    pclass <- mus <- vector('list', nclass)
    covs <- vector('list', nclass)
    for(g in seq_len(nclass)){
        pick <- (g - 1L) * nq + seq_len(nq)
        pg <- post[, pick, drop=FALSE]
        pclass[[g]] <- rowSums(pg)
        wg <- pg / pmax(pclass[[g]], .Machine$double.xmin)
        mu <- wg %*% Theta
        # class-conditional posterior covariance (one nfact x nfact matrix per row)
        cv <- array(0, c(N, nfact, nfact))
        for(j in seq_len(nfact))
            for(k in seq_len(j))
                cv[,j,k] <- cv[,k,j] <- wg %*% (Theta[,j] * Theta[,k]) - mu[,j] * mu[,k]
        mus[[g]] <- mu
        covs[[g]] <- cv
    }
    pclass <- do.call(cbind, pclass)
    list(pclass=pclass, mus=mus, covs=covs)
}

# Response indicators for each row in the data. Objects created for the response.pattern input in
# fscores() contain only the tabulated patterns, which are expanded to match the supplied rows
expand_fulldata <- function(object){
    if(!is.null(object@Data$fulldata)) return(object@Data$fulldata[[1L]])
    paste_rows <- function(x) apply(x, 1L, paste, sep='', collapse='/')
    pick <- match(paste_rows(object@Data$data), paste_rows(object@Data$tabdata))
    object@Data$tabdatalong[pick, , drop=FALSE]
}

# Rotations for exploratory mixture models. The orientation of the factors is arbitrary within
# each class, so each class is rotated separately (as in summary()), after which the factors in
# classes 2, 3, ... are reordered and reflected to best match the first class. Returns one matrix
# M per class, where the rotated traits are M %*% theta. The slopes are standardized using the
# latent metric of the estimated model rather than the within-class variances so that classes with
# equal slopes receive the same rotation, thereby preserving their latent mean/variance differences
mixture_rotations <- function(object, rotate, Target = NULL){
    if(rotate == 'none') return(NULL)
    clspars <- lapply(object@ParObjects$pars, function(x) x@ParObjects$pars)
    ret <- vector('list', length(clspars))
    for(g in seq_along(clspars)){
        pars <- clspars[[g]]
        FL <- unclass(Lambdas(pars, Names=extract.mirt(object, 'itemnames')))
        sds <- sqrt(diag(ExtractGroupPars(pars[[length(pars)]])$gcov))
        lambdas <- t(t(FL / sqrt(1 - rowSums(FL^2))) / sds)
        FL <- lambdas / sqrt(1 + rowSums(lambdas^2))
        L <- unclass(Rotate(FL, rotate, Target=Target)$loadings)
        M <- try(solve(qr.solve(FL, L)), silent=TRUE)
        if(is(M, 'try-error'))
            stop(paste0('Factor loadings could not be rotated in latent class ', g,
                        '. Use rotate = \'none\' to obtain the unrotated scores'), call.=FALSE)
        if(g == 1L) L1 <- L
        else {
            # Tucker congruence with the factors in the first class
            phi <- crossprod(L1, L) / sqrt(outer(colSums(L1^2), colSums(L^2)))
            ord <- match_columns(abs(phi))
            M <- sign(phi[cbind(seq_along(ord), ord)]) * M[ord, , drop=FALSE]
        }
        ret[[g]] <- unname(M)
    }
    ret
}

# column permutation of a square matrix with the largest trace
match_columns <- function(x){
    perms <- function(v){
        if(length(v) == 1L) return(list(v))
        do.call(c, lapply(seq_along(v), function(i)
            lapply(perms(v[-i]), function(p) c(v[i], p))))
    }
    all_perms <- perms(seq_len(ncol(x)))
    traces <- sapply(all_perms, function(p) sum(x[cbind(seq_along(p), p)]))
    all_perms[[which.max(traces)]]
}

# Metropolis-Hastings sampler for the latent traits given one set of item and group parameters
# (e.g., one class in a mixture model). Returns a list of draws
MH_draws <- function(pars, start, fulldata, object, draws, technical = list()){
    BURNIN <- if(is.null(technical$BURNIN)) 150L else technical$BURNIN
    MHDRAWS <- if(is.null(technical$MHDRAWS)) 5L else technical$MHDRAWS
    stopifnot('BURNIN and MHDRAWS must be at least 1' = BURNIN >= 1 && MHDRAWS >= 1)
    gp <- ExtractGroupPars(pars[[length(pars)]])
    tune <- is.null(technical$MHcand)
    cand.t.var <- if(tune) mean(diag(gp$gcov)) else technical$MHcand[1L]
    itemloc <- object@Model$itemloc
    OffTerm <- matrix(0, 1L, length(itemloc) - 1L)
    prodlist <- object@Model$prodlist
    step <- function(theta, dat = fulldata)
        draw.thetas(theta0=theta, pars=pars, fulldata=dat, itemloc=itemloc,
                    cand.t.var=cand.t.var, CUSTOM.IND=object@Internals$CUSTOM.IND,
                    prior.t.var=gp$gcov, OffTerm=OffTerm, prior.mu=gp$gmeans, prodlist=prodlist)
    # note that the first call to step() only evaluates the starting values
    if(tune){
        # replicate the rows in small datasets to obtain stable acceptance rates
        pick <- rep_len(seq_len(nrow(fulldata)), max(nrow(fulldata), 500L))
        tunedat <- fulldata[pick, , drop=FALSE]
        theta <- step(start[pick, , drop=FALSE], dat=tunedat)
        PAs <- CTVs <- rep(NA, 25L)
        for(i in seq_along(PAs)){
            theta <- step(theta, dat=tunedat)
            PAs[i] <- attr(theta, 'Proportion Accepted')
            CTVs[i] <- cand.t.var
            cand.t.var <- update_cand.var(PAs, CTVs)
        }
    }
    theta <- step(start)
    for(i in seq_len(BURNIN)) theta <- step(theta)
    ret <- vector('list', draws)
    for(d in seq_len(draws)){
        for(i in seq_len(MHDRAWS)) theta <- step(theta)
        ret[[d]] <- matrix(as.numeric(theta), nrow(theta), ncol(theta))
    }
    ret
}

# Plausible values for mixture models: sample the class from its posterior probabilities, and then
# the latent traits given this class (from a normal approximation or with an MH sampler)
mixture_plausible <- function(object, pis, draws, item_weights = NULL, type = 'normal',
                              rotate = 'none', Target = NULL, technical = NULL){
    if(!(type %in% c('normal', 'MH')))
        stop('plausible.type not supported', call.=FALSE)
    post <- mixture_posterior(object, pis=pis, item_weights=item_weights)
    pclass <- post$pclass; mus <- post$mus; covs <- post$covs
    nclass <- length(pis)
    N <- nrow(pclass)
    nfact <- object@Model$nfact
    mix_rot <- if(object@Options$exploratory)
        mixture_rotations(object, rotate=rotate, Target=Target)
    if(type == 'MH'){
        dat <- expand_fulldata(object)
        if(!is.null(item_weights))
            dat <- t(t(dat) * rep(item_weights, object@Data$K))
        MH <- lapply(seq_len(nclass), function(g)
            MH_draws(object@ParObjects$pars[[g]]@ParObjects$pars, start=mus[[g]],
                     fulldata=dat, object=object, draws=draws, technical=technical))
    }
    one_draw <- function(d){
        cls <- apply(pclass, 1L, function(p) sample.int(nclass, 1L, prob=p))
        ret <- matrix(NA_real_, N, nfact)
        for(g in seq_len(nclass)){
            rows <- which(cls == g)
            if(!length(rows)) next
            if(type == 'MH'){
                ret[rows, ] <- MH[[g]][[d]][rows, ]
            } else if(nfact == 1L){
                ret[rows, 1L] <- rnorm(length(rows), mean=mus[[g]][rows, 1L],
                                       sd=sqrt(pmax(covs[[g]][rows, 1L, 1L], 0)))
            } else {
                for(i in rows)
                    ret[i, ] <- mirt_rmvnorm(1L, mean=mus[[g]][i, ],
                                             sigma=matrix(covs[[g]][i,,], nfact, nfact))
            }
            if(!is.null(mix_rot))
                ret[rows, ] <- ret[rows, , drop=FALSE] %*% t(mix_rot[[g]])
        }
        colnames(ret) <- extract.mirt(object, 'factorNames')[seq_len(nfact)]
        add_completely.missing_back(ret, extract.mirt(object, 'completely_missing'))
    }
    ret <- lapply(seq_len(draws), one_draw)
    if(draws == 1L) ret <- ret[[1L]]
    ret
}
