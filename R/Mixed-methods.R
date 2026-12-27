# Methods
setMethod(
    f = "print",
    signature = signature(x = 'MixedClass'),
    definition = function(x)
    {
        class(x) <- 'SingleGroupClass'
        print(x)
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'MixedClass'),
    definition = function(object) {
        print(object)
    }
)

setMethod(
    f = "summary",
    signature = 'MixedClass',
    definition = function(object, verbose = TRUE, ...)
    {
        if(verbose)
            cat("\nCall:\n", paste(deparse(object@Call), sep = "\n", collapse = "\n"),
                "\n\n", sep = "")
        nbetas <- ncol(object@ParObjects$pars[[1L]]@fixed.design)
        out <- data.frame()
        if(nbetas > 0L){
            out <- data.frame(Estimate=object@ParObjects$pars[[1L]]@par[1L:nbetas],
                                    'Std.Error'=object@ParObjects$pars[[1L]]@SEpar[1L:nbetas],
                                    row.names=names(object@ParObjects$pars[[1L]]@est[1L:nbetas]))
            out$'z.value' <- out$Estimate / out$'Std.Error'
        }
        if(verbose){
            if(all(dim(out) != 0L)){
                cat('--------------\nFIXED EFFECTS:\n')
                print(round(out, 3))
            }
            cat('\n--------------\nRANDOM EFFECT COVARIANCE(S):\n')
            cat('Correlations on upper diagonal\n')
        }
        par <- object@ParObjects$pars[[length(object@ParObjects$pars)]]@par[-c(1L:object@Model$nfact)]
        sigma <- matrix(0, object@Model$nfact, object@Model$nfact)
        sigma[lower.tri(sigma, TRUE)] <- par
        if(object@Model$nfact > 1L){
            sigma <- makeSymMat(sigma)
            csigma <- cov2cor(sigma)
            sigma[upper.tri(sigma, diag=FALSE)] <- csigma[upper.tri(sigma, diag=FALSE)]
        }
        nfact <- extract.mirt(object, 'nfact')
        colnames(sigma) <- rownames(sigma) <- object@Model$factorNames[1L:nfact]
        rand <- list(sigma)
        listnames <- 'Theta'
        if(length(object@ParObjects$random) > 0L){
            for(i in 1L:length(object@ParObjects$random)){
                par <- object@ParObjects$random[[i]]@par
                sigma <- matrix(0, object@ParObjects$random[[i]]@ndim, object@ParObjects$random[[i]]@ndim)
                sigma[lower.tri(sigma, TRUE)] <- par
                if(ncol(sigma) > 1L){
                    sigma <- makeSymMat(sigma)
                    csigma <- cov2cor(sigma)
                    sigma[upper.tri(sigma, diag=FALSE)] <- csigma[upper.tri(sigma, diag=FALSE)]
                }
                colnames(sigma) <- rownames(sigma) <-
                    paste0('COV_', colnames(object@ParObjects$random[[i]]@gdesign))
                rand[[length(rand) + 1L]] <- sigma
                listnames <- c(listnames, colnames(object@ParObjects$random[[i]]@gdesign)[1L])
            }
        }
        names(rand) <- listnames
        if(verbose){
            cat('\n')
            print(rand, 3)
        }
        if(length(object@Model$lrPars) && any(object@Model$lrPars@est)){
            betas <- object@Model$lrPars@beta
            SE.betas <- matrix(object@Model$lrPars@SEpar, nrow(betas), ncol(betas),
                               dimnames = list(rownames(betas), paste0('Std.Error_', colnames(betas))))
            z <- betas/SE.betas
            colnames(z) <- paste0('z_', colnames(betas))
            keep <- colSums(betas != 0) > 0
            lr.out <- data.frame(betas, SE.betas, z)
            if(verbose){
                cat('--------------\nLATENT REGRESSION FIXED EFFECTS:\n\n')
                print(round(betas[, keep, drop=FALSE], 3))
                cat("\n")
                print(round(data.frame(SE.betas[, keep, drop=FALSE], z[, keep, drop=FALSE]), 3))
            }
        } else lr.out <- NULL
        if(length(object@ParObjects$lr.random) > 0L){
            lr.rand <- list()
            listnames <- NULL
            for(i in 1L:length(object@ParObjects$lr.random)){
                par <- object@ParObjects$lr.random[[i]]@par
                sigma <- matrix(0, object@ParObjects$lr.random[[i]]@ndim,
                                object@ParObjects$lr.random[[i]]@ndim)
                sigma[lower.tri(sigma, TRUE)] <- par
                if(ncol(sigma) > 1L){
                    sigma <- makeSymMat(sigma)
                    csigma <- cov2cor(sigma)
                    sigma[upper.tri(sigma, diag=FALSE)] <- csigma[upper.tri(sigma, diag=FALSE)]
                }
                colnames(sigma) <- rownames(sigma) <-
                    paste0('COV_', colnames(object@ParObjects$lr.random[[i]]@gdesign))
                lr.rand[[length(lr.rand) + 1L]] <- sigma
                listnames <- c(listnames, colnames(object@ParObjects$lr.random[[i]]@gdesign)[1L])
            }
            names(lr.rand) <- listnames
        } else lr.rand <- NULL
        if(verbose && !is.null(lr.rand)){
            cat('\n--------------\nRANDOM EFFECT COVARIANCE(S):\n')
            cat('Correlations on upper diagonal\n')
            cat('\n')
            print(lr.rand, 3)
        }
        return(invisible(list(random=rand, fixed=out, lr.out=lr.out, lr.rand=lr.rand)))
    }
)

# traditional parameters of an item. The fixed effects are listed first in the item and stay in the
# slope-intercept metric
mixed2traditional <- function(x, vcov, nfact){
    nfe <- x@nfixedeffects
    if(is(x, 'gpcmIRT')) return(x)
    fixed <- seq_len(nfe)
    item <- x
    if(nfe){
        item@nfixedeffects <- 0L
        for(s in c('par', 'est', 'parnum', 'parnames', 'SEpar'))
            if(length(slot(item, s))) slot(item, s) <- slot(item, s)[-fixed]
    }
    ret <- mirt2traditional(item, vcov=vcov, nfact=nfact)
    if(nfe){
        ret@nfixedeffects <- nfe
        for(s in c('par', 'est', 'parnames', 'SEpar'))
            if(length(slot(ret, s))) slot(ret, s) <- c(slot(x, s)[fixed], slot(ret, s))
    }
    ret
}

setMethod(
    f = "coef",
    signature = 'MixedClass',
    definition = function(object, CI = .95, printSE = FALSE, rawug = FALSE, IRTpars = FALSE,
                          simplify = FALSE, ...)
    {
        if(printSE) rawug <- TRUE
        if(CI >= 1 || CI <= 0)
            stop('CI must be between 0 and 1', call.=FALSE)
        z <- abs(qnorm((1 - CI)/2))
        SEnames <- paste0('CI_', c((1 - CI)/2*100, ((1 - CI)/2 + CI)*100))
        K <- object@Data$K
        J <- length(K)
        converted <- logical(J + 1L)
        if(IRTpars){
            vcov <- vcov(object)
            for(i in seq_len(J)){
                item <- object@ParObjects$pars[[i]]
                nms <- item@parnames
                object@ParObjects$pars[[i]] <- mixed2traditional(item, vcov=vcov,
                                                                 nfact=object@Model$nfact)
                converted[i] <- !identical(nms, object@ParObjects$pars[[i]]@parnames)
            }
        }
        allPars <- list()
        if(length(object@ParObjects$pars[[1]]@SEpar) > 0){
            if(printSE){
                for(i in 1L:(J+1L)){
                    allPars[[i]] <- matrix(c(object@ParObjects$pars[[i]]@par,
                                                   object@ParObjects$pars[[i]]@SEpar),
                                                 2, byrow = TRUE)
                    rownames(allPars[[i]]) <- c('par', 'SE')
                    colnames(allPars[[i]]) <- object@ParObjects$pars[[i]]@parnames
                }
            } else {
                for(i in 1L:(J+1L)){
                    allPars[[i]] <- matrix(c(object@ParObjects$pars[[i]]@par,
                                                   object@ParObjects$pars[[i]]@par - z*object@ParObjects$pars[[i]]@SEpar,
                                                   object@ParObjects$pars[[i]]@par + z*object@ParObjects$pars[[i]]@SEpar),
                                                 3, byrow = TRUE)
                    rownames(allPars[[i]]) <- c('par', SEnames)
                    colnames(allPars[[i]]) <- object@ParObjects$pars[[i]]@parnames
                }
            }
        } else {
            for(i in 1L:(J+1L)){
                allPars[[i]] <- matrix(object@ParObjects$pars[[i]]@par, 1L)
                colnames(allPars[[i]]) <- object@ParObjects$pars[[i]]@parnames
                rownames(allPars[[i]]) <- 'par'
            }
        }
        if(!rawug){
            allPars[!converted] <- lapply(allPars[!converted], function(x){
                x[ , colnames(x) %in% c('g', 'u')] <- antilogit(x[ , colnames(x) %in% c('g', 'u')])
                x})
        }
        listnames <- c(colnames(object@Data$data), 'GroupPars')
        if(length(object@ParObjects$random) > 0L){
            if(length(object@ParObjects$pars[[1]]@SEpar) > 0){
                if(printSE){
                    for(i in 1L:length(object@ParObjects$random)){
                        allPars[[length(allPars) + 1L]] <-
                            matrix(c(object@ParObjects$random[[i]]@par,
                                           object@ParObjects$random[[i]]@SEpar),
                                         2, byrow = TRUE)
                        rownames(allPars[[length(allPars)]]) <- c('par', 'SE')
                        colnames(allPars[[length(allPars)]]) <- object@ParObjects$random[[i]]@parnames
                        listnames <- c(listnames, colnames(object@ParObjects$random[[i]]@gdesign)[1L])
                    }
                } else {
                    for(i in 1L:length(object@ParObjects$random)){
                        allPars[[length(allPars) + 1L]] <-
                            matrix(c(object@ParObjects$random[[i]]@par,
                                           object@ParObjects$random[[i]]@par - z*object@ParObjects$random[[i]]@SEpar,
                                           object@ParObjects$random[[i]]@par + z*object@ParObjects$random[[i]]@SEpar),
                                         3, byrow = TRUE)
                        rownames(allPars[[length(allPars)]]) <- c('par', SEnames)
                        colnames(allPars[[length(allPars)]]) <- object@ParObjects$random[[i]]@parnames
                        listnames <- c(listnames, colnames(object@ParObjects$random[[i]]@gdesign)[1L])
                    }
                }
            } else {
                for(i in 1L:length(object@ParObjects$random)){
                    allPars[[length(allPars) + 1L]] <-
                        matrix(object@ParObjects$random[[i]]@par, 1, byrow = TRUE)
                    rownames(allPars[[length(allPars)]]) <- 'par'
                    colnames(allPars[[length(allPars)]]) <- object@ParObjects$random[[i]]@parnames
                    listnames <- c(listnames, colnames(object@ParObjects$random[[i]]@gdesign)[1L])
                }
            }
        }
        if(length(object@Model$lrPars) && any(object@Model$lrPars@est)){
            listnames <- c(listnames, 'lr.betas')
            if(length(object@ParObjects$pars[[1]]@SEpar) > 0){
                if(!printSE){
                    allPars[[length(allPars)+1L]] <- matrix(c(object@Model$lrPars@par,
                                                                    object@Model$lrPars@par - z*object@Model$lrPars@SEpar,
                                                                    object@Model$lrPars@par + z*object@Model$lrPars@SEpar),
                                                                  3, byrow = TRUE)
                    rownames(allPars[[length(allPars)]]) <- c('par', SEnames)
                } else {
                    allPars[[length(allPars)+1L]] <- matrix(c(object@Model$lrPars@par,
                                                                    object@Model$lrPars@SEpar),
                                                                  2, byrow = TRUE)
                    rownames(allPars[[length(allPars)]]) <- c('par', 'SE')
                }
            } else {
                allPars[[length(allPars)+1L]] <- matrix(object@Model$lrPars@par, nrow=1L)
                rownames(allPars[[length(allPars)]]) <- 'par'
            }
            colnames(allPars[[length(allPars)]]) <- object@Model$lrPars@parnames
        }
        if(length(object@ParObjects$lr.random) > 0L){
            if(length(object@ParObjects$pars[[1]]@SEpar) > 0){
                if(printSE){
                    for(i in 1L:length(object@ParObjects$lr.random)){
                        allPars[[length(allPars) + 1L]] <-
                            matrix(c(object@ParObjects$lr.random[[i]]@par,
                                           object@ParObjects$lr.random[[i]]@SEpar),
                                         2, byrow = TRUE)
                        rownames(allPars[[length(allPars)]]) <- c('par', 'SE')
                        colnames(allPars[[length(allPars)]]) <- object@ParObjects$lr.random[[i]]@parnames
                        listnames <- c(listnames, colnames(object@ParObjects$lr.random[[i]]@gdesign)[1L])
                    }
                } else {
                    for(i in 1L:length(object@ParObjects$lr.random)){
                        allPars[[length(allPars) + 1L]] <-
                            matrix(c(object@ParObjects$lr.random[[i]]@par,
                                           object@ParObjects$lr.random[[i]]@par - z*object@ParObjects$lr.random[[i]]@SEpar,
                                           object@ParObjects$lr.random[[i]]@par + z*object@ParObjects$lr.random[[i]]@SEpar),
                                         3, byrow = TRUE)
                        rownames(allPars[[length(allPars)]]) <- c('par', SEnames)
                        colnames(allPars[[length(allPars)]]) <- object@ParObjects$lr.random[[i]]@parnames
                        listnames <- c(listnames, colnames(object@ParObjects$lr.random[[i]]@gdesign)[1L])
                    }
                }
            } else {
                for(i in 1L:length(object@ParObjects$lr.random)){
                    allPars[[length(allPars) + 1L]] <-
                        matrix(object@ParObjects$lr.random[[i]]@par, nrow=1L)
                    rownames(allPars[[length(allPars)]]) <- 'par'
                    colnames(allPars[[length(allPars)]]) <- object@ParObjects$lr.random[[i]]@parnames
                    listnames <- c(listnames, colnames(object@ParObjects$lr.random[[i]]@gdesign)[1L])
                }
            }
        }
        names(allPars) <- listnames
        if(simplify){
            allPars <- lapply(allPars, function(x) x[1L, , drop=FALSE])
            first <- lapply(allPars[seq_len(J)], function(x) setNames(x[1L, ], colnames(x)))
            nms <- unique(unlist(lapply(first, names)))
            items <- t(vapply(first, function(x) x[nms], numeric(length(nms))))
            if(length(nms) == 1L) items <- t(items)
            dimnames(items) <- list(listnames[seq_len(J)], nms)
            nfact <- object@Model$nfact
            fnames <- object@Model$factorNames[seq_len(nfact)]
            covs <- matrix(NA, nfact, nfact, dimnames=list(fnames, fnames))
            covs[lower.tri(covs, TRUE)] <- allPars$GroupPars[-seq_len(nfact)]
            allPars <- c(list(items=items,
                              means=setNames(allPars$GroupPars[seq_len(nfact)], fnames),
                              cov=makeSymMat(covs)),
                         allPars[-seq_len(J + 1L)])
        }
        class(allPars) <- c('mirt_list', 'list')
        return(allPars)
    }
)

setMethod(
    f = "anova",
    signature = signature(object = 'MixedClass'),
    definition = function(object, object2)
    {
        class(object) <- 'SingleGroupClass'
        anova(object, object2, frame = 2)
    }
)

# Methods
setMethod(
    f = "vcov",
    signature = signature(object = 'MixedClass'),
    definition = function(object)
    {
        class(object) <- 'SingleGroupClass'
        vcov(object)
    }
)

setMethod(
    f = "logLik",
    signature = signature(object = 'MixedClass'),
    definition = function(object){
        extract.mirt(object, 'logLik')
    }
)

# Post-estimation methods that are not available for mixedmirt() objects

#' @rdname plot-method
setMethod(
    f = "plot",
    signature = signature(x = 'MixedClass', y = 'missing'),
    definition = function(x, y, ...){
        stop('plot() not supported for mixedmirt() models', call.=FALSE)
    }
)

#' @rdname residuals-method
setMethod(
    f = "residuals",
    signature = signature(object = 'MixedClass'),
    definition = function(object, ...){
        stop('residuals() not supported for mixedmirt() models', call.=FALSE)
    }
)
