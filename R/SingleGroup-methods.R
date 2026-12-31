#' Print a fitted model
#'
#' Prints a short summary of a fitted model to the console, including how it was
#' estimated, whether it converged, and its overall fit statistics.
#'
#' @param x an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixedClass}
#'
#' @name print-method
#' @aliases print,SingleGroupClass-method
#' @aliases  print,MultipleGroupClass-method print,MixedClass-method print,DiscreteClass-method
#' @aliases  print,MixtureClass-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @rdname print-method
#' @examples
#'
#' \donttest{
#' x <- mirt(Science, 1)
#' print(x)
#' }
setMethod(
    f = "print",
    signature = signature(x = 'SingleGroupClass'),
    definition = function(x){
        if(!length(x@time)){
            cat('An object of class \"SingleGroupClass\"\n')
            return(invisible(NULL))
        }
        cat("\nCall:\n", paste(deparse(x@Call), sep = "\n", collapse = "\n"),
            "\n\n", sep = "")
        cat("Full-information item factor analysis with ", x@Model$nfact, " factor(s).\n", sep="")
        EMquad <- ''
        if(x@Options$method == 'EM') EMquad <- c('\n     using ', x@Options$quadpts, ' quadrature')
        method <- x@Options$method
        if(method == 'MIXED') method <- 'MHRM'
        if(method != 'none'){
            if(x@OptimInfo$converged)
                cat("Converged within ", x@Options$TOL, ' tolerance after ', x@OptimInfo$iter, ' ',
                    method, " iterations.\n", sep = "")
            else
                cat("FAILED TO CONVERGE within ", x@Options$TOL, ' tolerance after ',
                    x@OptimInfo$iter, ' ', method, " iterations.\n", sep="")
        }
        cat('mirt version:', as.character(utils::packageVersion('mirt')), '\n')
        cat('M-step optimizer:', x@Options$Moptim, '\n')
        if(method %in% c('EM', 'QMCEM', 'BL', 'MCEM', 'AQEM')){
            if(method == 'EM' || method == 'QMCEM' || method == 'AQEM')
                cat('EM acceleration:', x@Options$accelerate, '\n')
            if(method == 'EM' || method == 'BL')
                cat('Number of rectangular quadrature:', x@Options$quadpts)
            else if(method == 'AQEM')
                cat('Number of adaptive Gauss-Hermite quadrature per dimension:', x@Options$quadpts)
            else if(method == 'QMCEM')
                cat('Number of quasi-Monte Carlo points:', x@Options$quadpts)
            else if(method == 'MCEM')
                cat('Number of Monte Carlo points:', x@Options$quadpts)
            cat('\n')
        }
        dentype <- switch(x@Options$dentype,
               "EH" = "Empirical histogram",
               "EHW" = 'Empirical histogram (scaled)',
               x@Options$dentype)
        cat('Latent density type:', dentype, '\n')
        if(method == 'MHRM')
            cat("Average MH acceptance ratio(s):", paste0(round(x@OptimInfo$aveAR,3), collapse=', '), "\n")
        if(!is.na(x@OptimInfo$secondordertest)){
            cat("\nInformation matrix estimated with method:", x@Options$SE.type)
            cat('\nSecond-order test: model ', if(!x@OptimInfo$secondordertest)
                'is not a maximum or the information matrix is too inaccurate' else
                    'is a possible local maximum', sep = "")
            if(x@OptimInfo$secondordertest)
                cat("\nCondition number of information matrix = ", x@OptimInfo$condnum)
            cat('\n')
        }
        if(length(x@Fit$logLik) > 0){
            if(x@Fit$logPrior != 0){
                cat("\nLog-posterior = ", x@Fit$logLik + x@Fit$logPrior, if(method == 'MHRM')
                    paste(', SE =', round(x@Fit$SElogLik,3)), "\n",sep='')
                cat('Estimated parameters:', extract.mirt(x, 'nestpars'), '\n')
                if(!is.null(x@Model$hyper))
                    cat('Hierarchical priors with ', sum(x@Model$hyper$pars$est),
                        ' estimated hyperparameter(s) (see coef(mod)$HYPER)\n', sep='')
            } else {
                cat("\nLog-likelihood = ", x@Fit$logLik, if(method == 'MHRM')
                    paste(', SE =', round(x@Fit$SElogLik,3)), "\n",sep='')
                cat('Estimated parameters:', extract.mirt(x, 'nestpars'), '\n')
            }
            print_information_criteria(x)
            if(!is.nan(x@Fit$p)){
                cat("G2 (", x@Fit$df,") = ", round(x@Fit$G2,2), ", p = ", round(x@Fit$p,4), sep='')
                cat("\nRMSEA = ", round(x@Fit$RMSEA,3), ", CFI = ", round(x@Fit$CFI,3),
                    ", TLI = ", round(x@Fit$TLI,3), sep='')
            }
        }
        cat("\n")
    }
)

#' Show a fitted model
#'
#' Prints a short summary of a fitted model to the console, including how it was
#' estimated, whether it converged, and its overall fit statistics.
#'
#' @param object an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixedClass}
#'
#' @name show-method
#' @aliases show,SingleGroupClass-method
#' @aliases  show,MultipleGroupClass-method show,MixedClass-method show,DiscreteClass-method
#' @aliases  show,MixtureClass-method
#' @rdname show-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @examples
#'
#' \donttest{
#' x <- mirt(Science, 1)
#' show(x)
#' }
setMethod(
    f = "show",
    signature = signature(object = 'SingleGroupClass'),
    definition = function(object){
        print(object)
    }
)

#' Standardized factor loadings
#'
#' Displays the results in the style of a factor analysis, by converting the slopes to standardized
#' factor loadings. The communalities (\code{h2}) and the correlations between the factors are also
#' included. For exploratory models a rotation is applied to make the
#' loadings easier to interpret. For \code{MixedClass} objects, the fixed and random coefficients are
#' printed instead.
#'
#' The values printed to the console are rounded, while those in the returned list are not. Use
#' \code{output <- summary(mod, verbose = FALSE)} to store the results without printing them (e.g.,
#' for simulations).
#'
#' If the model was fitted with \code{SE = TRUE} then standard errors for the loadings are included,
#' also after a rotation. Oblique rotations include standard errors for the factor correlations as well.
#' These use the delta method, and account for the rotation itself being estimated from the data
#' (Jennrich, 1973). They are not available when the rotation did not converge or is not unique.
#'
#' @param object an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixedClass}
#' @param SE logical; include the standard errors for the
#'   standardized loadings (and, for oblique rotations, the factor correlations)?
#'   Requires that the model was fitted with \code{SE = TRUE}
#' @param rotate a string indicating which rotation to use for exploratory models, primarily
#'   from the \code{GPArotation} package (see documentation therein). Oblique rotations, such as
#'   \code{'oblimin'}, allow the factors to correlate, while orthogonal rotations, such as
#'   \code{'varimax'}, do not.
#'
#'   Rotations currently supported are: \code{'promax'}, \code{'oblimin'}, \code{'varimax'},
#'   \code{'quartimin'}, \code{'targetT'}, \code{'targetQ'}, \code{'pstT'}, \code{'pstQ'},
#'   \code{'oblimax'}, \code{'entropy'}, \code{'quartimax'}, \code{'simplimax'},
#'   \code{'bentlerT'}, \code{'bentlerQ'}, \code{'tandemI'}, \code{'tandemII'},
#'   \code{'geominT'}, \code{'geominQ'}, \code{'cfT'}, \code{'cfQ'}, \code{'infomaxT'},
#'   \code{'infomaxQ'}, \code{'mccammon'}, \code{'bifactorT'}, \code{'bifactorQ'}.
#'
#'   For models that are not exploratory this input will automatically be set to \code{'none'}
#' @param Target a matrix indicating a target rotation pattern. This is required for
#'   rotations such as \code{'targetT'}, \code{'targetQ'}, \code{'pstT'}, and \code{'pstQ'}
#' @param suppress hide loadings that are smaller than this value (in absolute value), which makes the
#'   output easier to read. Typical values are around .3. Default is 0 for no suppression
#' @param suppress.cor same as \code{suppress}, but for the correlation matrix
#'   output
#' @param verbose logical; allow information to be printed to the console?
#' @param ... additional arguments to be passed
#'
#' @name summary-method
#' @aliases summary,SingleGroupClass-method
#' @aliases  summary,MultipleGroupClass-method summary,MixedClass-method summary,DiscreteClass-method
#' @aliases  summary,MixtureClass-method
#' @export
#' @rdname summary-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Jennrich, R. I. (1973). Standard errors for obliquely rotated factor loadings.
#' \emph{Psychometrika, 38}, 593-604. \doi{10.1007/BF02291497}
#' @seealso \code{\link{coef-method}}
#' @examples
#'
#' \donttest{
#' x <- mirt(Science, 2)
#' summary(x)
#' summary(x, rotate = 'varimax')
#'
#' #standard errors for the rotated loadings
#' x <- mirt(Science, 2, SE = TRUE)
#' so <- summary(x, rotate = 'oblimin')
#' so$SE.F
#' so$SE.fcor
#'
#' }
setMethod(
    f = "summary",
    signature = 'SingleGroupClass',
    definition = function(object, SE = TRUE,
                          rotate = 'oblimin', Target = NULL,
                          suppress = 0, suppress.cor = 0,
                          verbose = TRUE, ...){
        pars <- object@ParObjects$pars
        nms <- extract.mirt(object, 'itemnames')
        fnms <- extract.mirt(object, 'factorNames')
        F <- Lambdas(pars, Names=nms)
        colnames(F) <- fnms
        h2 <- matrix(rowSums(F^2), dimnames=list(nms, 'h2'))
        nfact <- ncol(F)
        acov <- vcov(object)
        SE.F <- NULL
        org.F <- F
        if (!object@Options$exploratory || rotate == 'none') {
            if(SE){
                SE.F <- SE.Lambdas(pars, acov, nfact)
                if(!is.null(SE.F)){
                    colnames(SE.F) <- paste0('SE.', colnames(F))
                    rownames(SE.F) <- rownames(F)
                }
            }
            ests <- do.call(rbind, lapply(pars[2:length(pars) - 1],
                                          \(x) x@est[1:nfact]))
            F[!ests] <- NA
            F[abs(F) < suppress] <- NA
            SS <- apply(F^2,2,sum, na.rm=TRUE)
            gp <- ExtractGroupPars(object@ParObjects$pars[[object@Data$nitems + 1L]])
            Phi <- cov2cor(gp$gcov)
            rownames(Phi) <- colnames(Phi) <- names(SS) <-
                colnames(F)[seq_len(object@Model$nfact)]
            loads <- as.mirt_matrix(cbind(F,h2))
            if(verbose){
                if(object@Options$exploratory)
                    cat("\nUnrotated factor loadings: \n\n")
                print(loads, 3, na.print = " ")
                if(!is.null(SE.F)){
                    cat('\n')
                    print(SE.F, 2, na.print = " ")
                }
                cat("\nSS loadings: ", round(SS, 3), "\n")
                cat("Proportion Var: ",round(SS/nrow(F), 3), "\n")
                cat("\nFactor correlations: \n\n")
                Phiprint <- Phi
                Phiprint[abs(Phi) < suppress.cor] <- NA
                Phiprint[upper.tri(Phiprint, diag = FALSE)] <- NA
                print(round(Phiprint, 3), na.print = " ")
            }
            ret <- list(rotF=org.F, SE.F=SE.F, h2=h2, fcor=Phi)
        } else {
            so <- rotated_solution(object, rotate=rotate, Target=Target, SE=SE, ...)
            SS <- apply(so$rotF^2,2,sum)
            L <- so$rotF
            L[abs(L) < suppress] <- NA
            loads <- as.mirt_matrix(cbind(L,h2))
            Phi <- so$fcor
            if(verbose){
                cat("\nRotation: ", rotate, "\n")
                cat("\nRotated factor loadings: \n\n")
                print(loads, 3, na.print = " ")
                if(!is.null(so$SE.F)){
                    cat('\n')
                    print(so$SE.F, 2, na.print = " ")
                } else if(SE && valid_vcov(acov)){
                    cat("\nStandard errors not available: the rotation did not converge,",
                        "or is not unique\n")
                }
                cat("\nRotated SS loadings: ",round(SS,3), "\n")
                cat("\nFactor correlations: \n\n")
                Phiprint <- Phi
                Phiprint[abs(Phi) < suppress.cor] <- NA
                Phiprint[upper.tri(Phiprint, diag = FALSE)] <- NA
                print(round(Phiprint, 3), na.print = " ")
                if(!is.null(so$SE.fcor)){
                    SEprint <- so$SE.fcor
                    SEprint[upper.tri(SEprint)] <- NA
                    cat("\nStandard errors of the factor correlations: \n\n")
                    print(round(SEprint, 3), na.print = " ")
                }
            }
            if(any(h2 > 1))
                warning("Model has Heywood cases. Interpret with caution.",
                        call.=FALSE)
            ret <- list(rotF=so$rotF, SE.F=so$SE.F, h2=h2, fcor=Phi, SE.fcor=so$SE.fcor)
        }
        invisible(ret)
    }
)

#' Extract the model parameters
#'
#' Returns the estimated item parameters, along with the means and covariances of the latent traits. If
#' the model was fitted with \code{SE = TRUE} then confidence intervals (or standard errors; see
#' \code{printSE}) are included as well.
#'
#' By default a list with one element per item is returned. Use \code{simplify = TRUE} for a
#' more compact table with one row per item, and \code{IRTpars = TRUE} to obtain the traditional
#' discrimination and difficulty parameters instead of mirt's slopes and intercepts.
#'
#' The values printed to the console are rounded, while those in the returned object are not (e.g.,
#' \code{cfs <- coef(mod); cfs[[1]]}).
#'
#' @param object an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixedClass}
#' @param CI the width of the confidence intervals; default is .95 for
#'   95 percent confidence intervals
#' @param IRTpars logical; convert slope intercept parameters into traditional IRT parameters?
#'   Only applicable to unidimensional models or models with simple structure (i.e., only one non-zero slope),
#'   and to the partially compensatory itemtypes. Items without a traditional parameterization, or that are already
#'   in this form (e.g., \code{'ggum'}, \code{'monopoly'}, \code{'spline'}), are returned unchanged.
#'   Confidence intervals (or standard errors) are included if the model was
#'   fitted with \code{SE = TRUE}, and are computed using the delta method where applicable
#' @param rotate see \code{summary} method for details, including how the standard errors of the rotated
#'   slopes are obtained. The latent means and latent regression coefficients are rotated as well.
#'   The default rotation is \code{'none'}
#' @param Target a matrix indicating a target rotation pattern
#' @param printSE logical; print the standard errors instead of the confidence intervals?
#' @param as.data.frame logical; convert list output to a data.frame instead?
#' @param simplify logical; collapse the item parameters into a single matrix? Returns a list
#'   containing a matrix of item parameters and the group-level estimates
#' @param unique logical; return the vector of uniquely estimated parameters?
#' @param verbose logical; allow information to be printed to the console?
#' @param rawug logical; return the untransformed internal g and u parameters?
#'   If \code{FALSE}, these are returned as probabilities, along with delta method standard errors
#' @param ... additional arguments to be passed
#'
#' @name coef-method
#' @aliases coef,SingleGroupClass-method
#' @aliases  coef,MultipleGroupClass-method coef,MixedClass-method coef,DiscreteClass-method
#' @aliases  coef,MixtureClass-method
#' @rdname coef-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @export
#' @seealso \code{\link{summary-method}}
#' @examples
#'
#' \donttest{
#' dat <- expand.table(LSAT7)
#' x <- mirt(dat, 1)
#' coef(x)
#' coef(x, IRTpars = TRUE)
#' coef(x, simplify = TRUE)
#'
#' #with computed information matrix
#' x <- mirt(dat, 1, SE = TRUE)
#' coef(x)
#' coef(x, printSE = TRUE)
#' coef(x, as.data.frame = TRUE)
#'
#' #two factors
#' x2 <- mirt(Science, 2)
#' coef(x2)
#' coef(x2, rotate = 'varimax')
#'
#' }
setMethod(
    f = "coef",
    signature = 'SingleGroupClass',
    definition = function(object, CI = .95, printSE = FALSE, rotate = 'none', Target = NULL,
                          IRTpars = FALSE, rawug = FALSE, as.data.frame = FALSE,
                          simplify = FALSE, unique = FALSE, verbose = TRUE, ...){
        dots <- list(...)
        discrete <- ifelse(is.null(dots$discrete), FALSE, TRUE)
        if(unique) return(extract.mirt(object, 'parvec'))
        if(printSE && length(object@ParObjects$pars[[1L]]@SEpar)) rawug <- TRUE
        if(CI >= 1 || CI <= 0)
            stop('CI must be between 0 and 1', call.=FALSE)
        z <- abs(qnorm((1 - CI)/2))
        SEnames <- paste0('CI_', c((1 - CI)/2*100, ((1 - CI)/2 + CI)*100))
        J <- object@Data$nitems
        nfe <- max(sapply(1:J, \(i) object@ParObjects$pars[[i]]@nfixedeffects))
        nfact <- object@Model$nfact + length(object@Model$prodlist) + nfe
        a <- matrix(0, J, nfact)
        for(i in 1:J)
            a[i, ] <- ExtractLambdas(object@ParObjects$pars[[i]])
        if (object@Options$exploratory && rotate != 'none'){
            if(verbose) cat("\nRotation: ", rotate, "\n\n")
            has_betas <- .hasSlot(object@Model$lrPars, 'beta')
            hasSE <- length(object@ParObjects$pars[[1L]]@SEpar) > 0L && (!simplify || has_betas)
            so <- rotated_solution(object, rotate=rotate, Target=Target, SE=hasSE, ...)
            a0 <- a
            a <- rotateLambdas(so, object@ParObjects$pars)
            for(i in 1:J){
                object@ParObjects$pars[[i]]@par[1:nfact] <- a[i, ]
                if(is.null(so$SE.a)) object@ParObjects$pars[[i]]@SEpar <- numeric(0L)
                else object@ParObjects$pars[[i]]@SEpar[1:nfact] <- so$SE.a[i, ]
            }
            covs <- nfact + seq_len(nfact*(nfact + 1)/2)
            object@ParObjects$pars[[J + 1]]@par[covs] <- so$fcor[lower.tri(so$fcor, TRUE)]
            object@ParObjects$pars[[J + 1]]@par[1:nfact] <-
                rotate_means(a, a0, object@ParObjects$pars[[J + 1]]@par[1:nfact])
            if(!is.null(so$SE.a)){
                object@ParObjects$pars[[J + 1]]@SEpar[covs] <-
                    if(is.null(so$SE.fcor)) NA else so$SE.fcor[lower.tri(so$fcor, TRUE)]
                object@ParObjects$pars[[J + 1]]@SEpar[1:nfact] <- so$SE.means
            }
            if(has_betas){
                object <- rotate_lrPars(object, a, a0)
                slot(object@Model$lrPars, 'SEpar', check=FALSE) <-
                    if(is.null(so$SE.betas)) NaN else as.vector(so$SE.betas)
            }
        }
        converted <- logical(J + 1L)
        if(IRTpars){
            nslopes <- object@Model$nfact + length(object@Model$prodlist)
            if(nslopes > 1L){
                apars <- lapply(object@ParObjects$pars[-(extract.mirt(object, 'nitems') + 1L)],
                                function(x) x@par[1L:nslopes])
                is_ss <- sapply(apars, function(x) sum(x != 0) == 1L) |
                    sapply(object@ParObjects$pars[seq_len(J)], is, 'partcomp') |
                    sapply(object@ParObjects$pars[seq_len(J)], is, 'PCgraded')
                if(!any(is_ss)){
                    warning(c('Traditional parameterization only available for unidimensional ',
                           'models or models with simple structure patterns (neither found)'), call.=FALSE)
                    IRTpars <- FALSE
                }
            }
            if(IRTpars){
                vcov <- vcov(object)
                for(i in 1L:J){
                    if(class(object@ParObjects$pars[[i]]) %in% c('gpcmIRT')) next
                    nms <- object@ParObjects$pars[[i]]@parnames
                    object@ParObjects$pars[[i]] <- mirt2traditional(object@ParObjects$pars[[i]],
                                                                    vcov=vcov, nfact=nslopes)
                    converted[i] <- !identical(nms, object@ParObjects$pars[[i]]@parnames)
                }
            }
        }
        allPars <- list()
        if(length(object@ParObjects$pars[[1L]]@SEpar) && !simplify){
            if(printSE){
                for(i in seq_len(J+1L)){
                    allPars[[i]] <- matrix(c(object@ParObjects$pars[[i]]@par,
                                                   object@ParObjects$pars[[i]]@SEpar),
                                                 2, byrow = TRUE)
                    rownames(allPars[[i]]) <- c('par', 'SE')
                    nms <- names(object@ParObjects$pars[[i]]@est)
                    if(i <= J && object@Model$itemtype[i] != 'custom' && !converted[i]){
                        nms[nms == 'g'] <- 'logit(g)'
                        nms[nms == 'u'] <- 'logit(u)'
                    }
                    colnames(allPars[[i]]) <- nms
                }
            } else {
                for(i in seq_len(J+1L)){
                    allPars[[i]] <- matrix(c(object@ParObjects$pars[[i]]@par,
                                                   object@ParObjects$pars[[i]]@par -
                                                 z*object@ParObjects$pars[[i]]@SEpar,
                                                   object@ParObjects$pars[[i]]@par +
                                                 z*object@ParObjects$pars[[i]]@SEpar),
                                                 3, byrow = TRUE)
                    rownames(allPars[[i]]) <- c('par', SEnames)
                    colnames(allPars[[i]]) <- object@ParObjects$pars[[i]]@parnames
                }
            }
        } else {
            for(i in seq_len(J+1L)){
                allPars[[i]] <- matrix(object@ParObjects$pars[[i]]@par, 1L)
                if(i < (J+1) && object@ParObjects$pars[[i]]@nfixedeffects > 0)
                    allPars[[i]] <- allPars[[i]] * c(object@ParObjects$pars[[i]]@fixed.design,
                                                     rep(1, length(allPars[[i]]) - nfe))
                colnames(allPars[[i]]) <- object@ParObjects$pars[[i]]@parnames
                rownames(allPars[[i]]) <- 'par'
            }
        }
        if(!rawug){
            allPars[!converted] <- lapply(allPars[!converted], function(x, digits){
                x[ , colnames(x) %in% c('g', 'u')] <-
                    antilogit(x[ , colnames(x) %in% c('g', 'u')])
                x
            })
        }
        names(allPars) <- c(colnames(object@Data$data), 'GroupPars')
        if(as.data.frame)
            allPars <- t(as.data.frame(allPars))
        if(simplify && !as.data.frame){
            allPars <- lapply(allPars, function(x) x[1L, , drop=FALSE])
            items.old <- allPars[seq_len(length(allPars)-1L)]
            nms <- lapply(items.old, colnames)
            unms <- unique(do.call(c, nms))
            items <- matrix(NA, length(items.old), length(unms))
            rownames(items) <- names(items.old)
            colnames(items) <- unms
            for(i in seq_len(nrow(items)))
                items[i, nms[[i]]] <- items.old[[i]]
            nfact <- object@Model$nfact
            if(discrete){
                allPars <- list(items=items, group.intercepts=allPars$GroupPars)
            } else if(object@ParObjects$pars[[J+1L]]@dentype != "custom"){
                means <- allPars$GroupPars[seq_len(nfact)]
                if(object@ParObjects$pars[[J+1L]]@dentype == "Davidian"){
                    covs <- matrix(NA, nfact, nfact)
                    covs[lower.tri(covs, TRUE)] <- allPars$GroupPars[2L]
                    covs[upper.tri(covs, FALSE)] <- covs[lower.tri(covs, FALSE)]
                    colnames(covs) <- rownames(covs) <- names(means) <-
                        object@Model$factorNames[seq_len(nfact)]
                    allPars <- list(items=items, means=means, cov=covs,
                                    Davidian_phis=allPars$GroupPars[-c(1:2)])
                } else {
                    covs <- matrix(NA, nfact, nfact)
                    if(object@ParObjects$pars[[J+1L]]@dentype == "mixture")
                        covs[lower.tri(covs, TRUE)] <-
                            allPars$GroupPars[-c(seq_len(nfact), length(allPars$GroupPars))]
                    else covs[lower.tri(covs, TRUE)] <- allPars$GroupPars[-seq_len(nfact)]
                    covs <- makeSymMat(covs)
                    colnames(covs) <- rownames(covs) <- names(means) <-
                        object@Model$factorNames[seq_len(nfact)]
                    allPars <- list(items=items, means=means, cov=covs)
                }
            } else allPars <- list(items=items, GroupPars=allPars$GroupPars)
        }
        if(.hasSlot(object@Model$lrPars, 'beta')){
            allPars$lr.betas <- object@Model$lrPars@beta
            if(!all(is.nan(object@Model$lrPars@SEpar))){
                tmp <- allPars$lr.betas
                if(printSE){
                    tmp[] <- object@Model$lrPars@SEpar
                    allPars$lr.betas <- list(betas=allPars$lr.betas, SE=tmp)
                } else {
                    low <- tmp - z*object@Model$lrPars@SEpar
                    high <- tmp + z*object@Model$lrPars@SEpar
                    allPars$lr.betas <- list(betas=allPars$lr.betas, low, high)
                    names(allPars$lr.betas) <- c('betas', SEnames)
                }
            }
        }
        if(!is.null(object@Model$hyper) && !as.data.frame)
            allPars$HYPER <- hyper_values(object@Model$hyper)
        if(!as.data.frame)
            class(allPars) <- c('mirt_list', 'list')
        return(allPars)
    }
)

#' Compare the fit of models
#'
#' Compares two or more fitted models. For nested models, a likelihood ratio test (X2)
#' indicates whether the more complex model fits significantly better. Information criteria (AIC,
#' SABIC, HQ, and BIC) are also reported, where lower values indicate a better balance between
#' fit and complexity. The models should be fitted to the same data, and be given in order
#' from the most constrained to the least constrained. If a single model is supplied then only its
#' fit information is returned.
#'
#' Not available for projective IRT models from \code{\link{pirt}}, as these are fitted to
#' projected expected counts rather than by maximizing the likelihood of the observed data, and
#' therefore likelihood-based statistics are not meaningful. Use \code{\link{wald}} instead.
#'
#' @section Sampling weights:
#'
#' With \code{survey.weights.type = 'sampling'} (see \code{\link{mirt}}) the difference between the
#' weighted log-likelihoods does not follow a chi-squared distribution, and is usually too large. The
#' reported X2 is therefore divided by the scaling factor
#' \deqn{c = \frac{tr(A_1^{-1} B_1) - tr(A_0^{-1} B_0)}{df}}
#' where \eqn{A} is the weighted information matrix, \eqn{B = \sum_i w_i^2 s_i s_i'} is based on the
#' case-wise scores, and the subscripts are for the less (1) and more (0) constrained models. This gives
#' X2 the same mean as the chi-squared distribution when the more constrained model is correct
#' (Rao & Scott, 1984; Satorra & Bentler, 2001).
#'
#' When the weights affect some parameters more than others the scaled X2 is also more variable than
#' a chi-squared variable. The p-value is therefore based on
#' \eqn{X2 \cdot \nu / df} with \eqn{\nu} degrees of freedom, which matches the variance as well
#' (the second-order correction of Rao & Scott, 1984), where
#' \eqn{\nu \le df} is computed from the case-wise scores of both models. This is not done when
#' \code{bounded = TRUE}. The values of \eqn{c} and \eqn{\nu} are stored in the attributes
#' \code{'X2_scale'} and \code{'p_df'} of the result, and multiplying X2 by \eqn{c} gives the
#' uncorrected value.
#'
#' The matrices are available when the models were fitted with \code{SE = TRUE}, and are otherwise
#' computed by \code{anova()}, which takes longer. If this is not possible, or
#' \eqn{c} is not positive, then the design effect \eqn{\sum w^2 / \sum w} is used in its place and a
#' message is printed.
#'
#' In the information criteria the number of parameters is replaced by the effective number of
#' parameters \eqn{p = tr(A^{-1} B)}, which is about equal to the number of parameters when there are no
#' weights and the model is correct. This gives the design-based AIC of Lumley and Scott (2015),
#' \eqn{-2 \log L + 2 p}. The BIC, SABIC, and HQ use the same
#' \eqn{p}, and replace the sample size by \eqn{N} divided by the design effect
#' \eqn{\sum w^2 / \sum w} (e.g., \eqn{BIC = -2 \log L + p \log(N^*)}). Note that this is
#' simpler than the BIC of Lumley and Scott (2015), which requires a maximal model that contains all
#' of the others. If strata or clusters were supplied to \code{\link{mirt}} then these are included in
#' \eqn{B}.
#'
#' @param object an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixedClass}, reflecting the most constrained model fitted
#' @param object2 a second model estimated from any of the mirt package estimation methods
#' @param ... additional less constrained model objects to be compared
#'   sequentially to the previous model
#' @param bounded logical; does the simpler model fix a parameter at its lowest or highest possible
#'   value (e.g., comparing a single 2PL and 3PL model with 1 df)? If \code{TRUE} then a mixture of
#'   chi-squared distributions is used to obtain a more accurate p-value
#' @param mix proportion used in the chi-squared mixture when \code{bounded = TRUE}. Default is 0.5
#' @param frame (internal parameter not for standard use)
#' @param verbose (deprecated argument)
#'
#' @return a \code{data.frame}/\code{mirt_df} object
#'
#' @name anova-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Lumley, T., & Scott, A. (2015). AIC and BIC for modeling with complex survey data.
#' \emph{Journal of Survey Statistics and Methodology, 3}, 1-18.
#'
#' Rao, J. N. K., & Scott, A. J. (1984). On chi-squared tests for multiway contingency tables with
#' cell proportions estimated from survey data. \emph{The Annals of Statistics, 12}, 46-60.
#'
#' Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square test statistic for moment
#' structure analysis. \emph{Psychometrika, 66}, 507-514.
#'
#' @aliases anova,SingleGroupClass-method
#' @aliases  anova,MultipleGroupClass-method anova,MixedClass-method anova,DiscreteClass-method
#' @aliases  anova,MixtureClass-method
#' @export
#' @rdname anova-method
#' @examples
#'
#' \donttest{
#' x <- mirt(Science, 1)
#' x2 <- mirt(Science, 2)
#' anova(x, x2)
#'
#' # compare three models sequentially (X2 not always meaningful)
#' x3 <- mirt(Science, 1, 'gpcm')
#' x4 <- mirt(Science, 1, 'nominal')
#' anova(x, x2, x3, x4)
#'
#' # in isolation
#' anova(x)
#'
#' # with priors on first model
#' model <- "Theta = 1-4
#'           PRIOR = (1-4, a1, lnorm, 0, 10)"
#' xp <- mirt(Science, model)
#' anova(xp, x2)
#' anova(xp)
#'
#' # bounded parameter
#' dat <- expand.table(LSAT7)
#' mod <- mirt(dat, 1)
#' mod2 <- mirt(dat, 1, itemtype = c(rep('2PL', 4), '3PL'))
#' anova(mod, mod2) #unbounded test
#' anova(mod, mod2, bounded = TRUE) #bounded
#'
#' # priors
#' model <- 'F = 1-5
#'           PRIOR = (5, g, norm, -1, 1)'
#' mod1b <- mirt(dat, model, itemtype = c(rep('2PL', 4), '3PL'))
#' anova(mod1b)
#'
#' model2 <- 'F = 1-5
#'           PRIOR = (1-5, g, norm, -1, 1)'
#' mod2b <- mirt(dat, model2, itemtype = '3PL')
#' anova(mod1b, mod2b)
#'
#' # sampling weights, where X2 is corrected
#' w <- rep(c(.5, 1.5), length.out = nrow(dat))
#' rasch <- mirt(dat, 1, itemtype = 'Rasch', survey.weights = w,
#'               survey.weights.type = 'sampling', SE = TRUE)
#' twopl <- mirt(dat, 1, survey.weights = w,
#'               survey.weights.type = 'sampling', SE = TRUE)
#' (res <- anova(rasch, twopl))
#' attr(res, 'X2_scale') # X2 was divided by this value
#' attr(res, 'p_df')     # degrees of freedom used for the p-value
#'
#' }
setMethod(
    f = "anova",
    signature = signature(object = 'SingleGroupClass'),
    definition = function(object, object2, ...,
                          bounded = FALSE, mix = 0.5, frame = 1, verbose = FALSE){
        if(frame > 1){
            nms1 <- anova_names(substitute(object, env = parent.frame(frame+1)))
            nms2 <- anova_names(substitute(object2, env = parent.frame(frame)))
        } else {
            nms1 <- anova_names(substitute(object, env = parent.frame()))
            nms2 <- anova_names(substitute(object2, env = environment()))
        }
        dots <- list(...)
        stop_if_pirt('Likelihood-based comparisons are',
                     c(object, if(!missing(object2)) object2, dots))
        if(length(dots)){
            nms3 <- if(frame > 1)
                substitute(list(...), env = parent.frame(frame))
            else substitute(list(...), env = environment())
            nms3 <- vapply(as.list(nms3)[-1L], anova_names, character(1L))
            dots <- c(object, object2, dots)
            ret <- vector('list', length(dots)-1L)
            for(i in 1L:length(ret)){
                ret[[i]] <- anova(dots[[i]], dots[[i+1L]], bounded=bounded,
                                  mix=mix)
                if(i > 1L)
                    ret[[i]] <- ret[[i]][2L, ]
            }
            X2_scale <- unlist(lapply(ret, attr, which='X2_scale'))
            p_df <- unlist(lapply(ret, attr, which='p_df'))
            ret <- do.call(rbind, ret)
            rownames(ret) <- make.unique(c(nms1, nms2, nms3))
            attr(ret, 'X2_scale') <- X2_scale
            attr(ret, 'p_df') <- p_df
            return(ret)
        }
        if(missing(object2)){
            hasPriors <- object@Fit$logPrior != 0
            IC <- information_criteria(object)
            ret <- data.frame(AIC = IC$AIC,
                              SABIC = IC$SABIC,
                              HQ = IC$HQ,
                              BIC = IC$BIC,
                              logLik = object@Fit$logLik)
            if(hasPriors)
                ret$logPost = object@Fit$logPrior + object@Fit$logLik
            ret <- as.mirt_df(ret)
            rownames(ret) <- nms1
            return(ret)
        }
        df <- abs(object@Fit$df - object2@Fit$df)
        # df not defined when continuous items are present; use the number of parameters
        if(is.nan(df))
            df <- abs(extract.mirt(object, 'nestpars') - extract.mirt(object2, 'nestpars'))
        # for sampling weights; otherwise NULL
        info <- sampling_info(object)
        info2 <- sampling_info(object2)
        # otherwise sampling_LR() prints a message
        hasPriors <- any(object2@Fit$logPrior != 0 || object@Fit$logPrior != 0)
        IC <- information_criteria(object, info=info, message=hasPriors)
        IC2 <- information_criteria(object2, info=info2, message=hasPriors && !is.null(info))
        ret <- data.frame(AIC = c(IC$AIC, IC2$AIC),
                          SABIC = c(IC$SABIC, IC2$SABIC),
                          HQ = c(IC$HQ, IC2$HQ),
                          BIC = c(IC$BIC, IC2$BIC),
                          logLik = c(object@Fit$logLik, object2@Fit$logLik))
        if(hasPriors){
            ret$logPost = c(object@Fit$logLik + object@Fit$logPrior,
                            object2@Fit$logLik + object2@Fit$logPrior)
            ret$df <- c(NA, abs(df))
        } else {
            X2 <- 2*object2@Fit$logLik - 2*object@Fit$logLik
            LR <- sampling_LR(object, object2, info, info2)
            if(!is.null(LR)) X2 <- X2 / LR[['scale']]
            ret$X2 <- c(NA, X2)
            ret$df <- c(NA, df)
            ret$p <- c(NA, 1 - pchisq(X2,abs(df)))
            if(bounded)
                ret$p[2L] <- 1 - mixX2(X2, df=abs(df), mix=mix)
            else if(!is.null(LR))
                ret$p[2L] <- pchisq(X2 * LR[['df']] / abs(df), LR[['df']], lower.tail=FALSE)
            ret$p[ret$X2 < 0] <- NaN
            ret$p[ret$df <= 0] <- NaN
        }
        rownames(ret) <- make.unique(c(nms1, nms2))
        ret <- as.mirt_df(ret)
        if(any(names(ret) == 'X2') && !is.null(LR)){
            attr(ret, 'X2_scale') <- LR[['scale']]
            attr(ret, 'p_df') <- LR[['df']]
        }
        ret
    }
)

#' Compute model residuals
#'
#' Locates where a fitted model does not describe the data well. By default, this examines whether any
#' pairs of items are more strongly related to each other than the model predicts (local dependence),
#' which may indicate, for example, that items have similar content or that another
#' factor is needed. Residuals for each response pattern are also available.
#'
#' If the shape of the latent trait distribution was estimated (e.g., using Davidian curves or
#' empirical histograms), pass \code{use_dentype_estimate = TRUE} to use this estimate in the
#' computations (where applicable).
#'
#' @param object an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{DiscreteClass}. Bifactor models are automatically
#'   detected and utilized for better accuracy. Latent regression models and
#'   \code{MixtureClass} objects are not currently supported, and
#'   \code{type = 'Q3'} is not available for \code{DiscreteClass} objects
#' @param type type of residuals to be displayed. The following describe the dependence between each
#'   pair of items: \code{'LD'} (default) or \code{'LDG2'} for a local dependence matrix based on the
#'   X2 or G2 statistics (Chen & Thissen, 1997), \code{'Q3'} for the correlation between the residuals
#'   (Yen, 1984), and \code{'JSI'} for the jack-knife slope index (Edwards et al., 2018).
#'   For the 'LD' and 'LDG2' types, the upper diagonal elements represent the standardized
#'   residuals in the form of signed Cramers V coefficients.
#'
#'   The remaining types compare the observed and expected frequencies of the response patterns:
#'   \code{'exp'} for every observed response pattern,
#'   and \code{'expfull'} for every response pattern that is theoretically possible
#' @param tables logical; for LD type, return the observed, expected, and standardized residual
#'   tables for each item combination?
#' @param df.p logical; print the degrees of freedom and p-values?
#' @param approx.z logical; transform \eqn{\chi^2(df)} information from LD tests into approximate
#'   z-ratios instead using the transformation \eqn{z=\sqrt{2 * \chi^2} - \sqrt{2 * df - 1}}?
#' @param full.scores logical; compute relevant statistics
#'  for each subject in the original data?
#' @param printvalue a numeric value to be specified when using the \code{type = 'exp'}
#'   option. Only prints patterns that have standardized residuals greater than
#'   \code{abs(printvalue)}. The default (NULL) prints all response patterns
#' @param verbose logical; allow information to be printed to the console?
#' @param Theta a matrix of factor scores used for statistics that require trait estimates (i.e., Q3).
#'   If supplied, arguments typically passed to \code{fscores()} will be ignored and these values will
#'   be used instead
#' @param theta_lim range for the integration grid
#' @param p.adjust method to use for adjusting all p-values (see \code{\link{p.adjust}}
#'   for available options). Default is \code{'none'}
#' @param fold logical; apply the 'folding' described by Edwards et al. (2018) for the JSI statistic,
#'   so that a single value is given for each pair of items?
#' @param quadpts number of quadrature nodes to use. The default is extracted from model (if available)
#'   or generated automatically if not available
#' @param QMC logical; use quasi-Monte Carlo integration? If \code{quadpts} is omitted the
#'   default number of nodes is 5000
#' @param QMC.type see \code{\link{mirt}} for details
#' @param suppress a numeric value used to highlight the pairs of items with the largest residuals.
#'   Values that are smaller than this (in absolute value) will be set to missing. The standardized
#'   values are used for LD, LDG2, and Q3, and the z-ratios for JSI
#' @param upper logical; which portion of the matrix (upper versus lower triangle)
#'   should the \code{suppress} argument be applied to?
#' @param technical list of technical arguments when models are re-estimated (see \code{\link{mirt}}
#'   for details)
#' @param ... additional arguments to be passed to \code{fscores()}
#'
#' @name residuals-method
#' @aliases residuals,SingleGroupClass-method residuals,MixtureClass-method
#' @aliases  residuals,MultipleGroupClass-method residuals,DiscreteClass-method
#' @aliases  residuals,MixedClass-method
#' @rdname residuals-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Chen, W. H. & Thissen, D. (1997). Local dependence indices for item pairs using item
#' response theory. \emph{Journal of Educational and Behavioral Statistics, 22}, 265-289.
#'
#' Edwards, M. C., Houts, C. R. & Cai, L. (2018). A Diagnostic Procedure to Detect Departures
#' From Local Independence in Item Response Theory Models.
#' \emph{Psychological Methods, 23}, 138-149.
#'
#' Yen, W. (1984). Effects of local item dependence on the fit and equating performance of the three
#' parameter logistic model. \emph{Applied Psychological Measurement, 8}, 125-145.
#' @examples
#'
#' \donttest{
#'
#' x <- mirt(Science, 1)
#' residuals(x)
#' residuals(x, tables = TRUE)
#' residuals(x, type = 'exp')
#' residuals(x, suppress = .15)
#' residuals(x, df.p = TRUE)
#' residuals(x, df.p = TRUE, p.adjust = 'fdr') # apply FWE control
#'
#' # Pearson's X2 estimate for goodness-of-fit
#' full_table <- residuals(x, type = 'expfull')
#' head(full_table)
#' X2 <- with(full_table, sum((freq - exp)^2 / exp))
#' df <- nrow(full_table) - extract.mirt(x, 'nestpars') - 1
#' p <- pchisq(X2, df = df, lower.tail=FALSE)
#' data.frame(X2, df, p, row.names='Pearson-X2')
#'
#' # above FOG test as a function
#' PearsonX2 <- function(x){
#'    full_table <- residuals(x, type = 'expfull')
#'    X2 <- with(full_table, sum((freq - exp)^2 / exp))
#'    df <- nrow(full_table) - extract.mirt(x, 'nestpars') - 1
#'    p <- pchisq(X2, df = df, lower.tail=FALSE)
#'    data.frame(X2, df, p, row.names='Pearson-X2')
#' }
#' PearsonX2(x)
#'
#'
#' # extract results manually
#' out <- residuals(x, df.p = TRUE, verbose=FALSE)
#' str(out)
#' out$df.p[1,2]
#'
#' # with and without supplied factor scores
#' Theta <- fscores(x)
#' residuals(x, type = 'Q3', Theta=Theta)
#' residuals(x, type = 'Q3', method = 'ML')
#'
#' # Edwards et al. (2018) JSI statistic
#' N <- 250
#' a <- rnorm(10, 1.7, 0.3)
#' d <- rnorm(10)
#' dat <- simdata(a, d, N=250, itemtype = '2PL')
#'
#' mod <- mirt(dat, 1)
#' residuals(mod, type = 'JSI')
#' residuals(mod, type = 'JSI', fold=FALSE) # unfolded
#'
#' # LD between items 1-2
#' aLD <- numeric(10)
#' aLD[1:2] <- rnorm(2, 2.55, 0.15)
#' a2 <- cbind(a, aLD)
#' dat <- simdata(a2, d, N=250, itemtype = '2PL')
#'
#' mod <- mirt(dat, 1)
#'
#' # JSI executed in parallel over multiple cores
#' if(interactive()) mirtCluster()
#' residuals(mod, type = 'JSI')
#'
#' }
setMethod(
    f = "residuals",
    signature = signature(object = 'SingleGroupClass'),
    definition = function(object, type = 'LD', p.adjust = 'none',
                          df.p = FALSE, approx.z = FALSE,
                          full.scores = FALSE, QMC = FALSE, QMC.type = 'Halton',
                          printvalue = NULL, tables = FALSE, verbose = TRUE, Theta = NULL,
                          suppress = NA, theta_lim = c(-6, 6), quadpts = NULL, fold = TRUE,
                          upper = TRUE, technical = list(), ...)
    {
        crm_unsupported(object, 'residuals')
        dots <- list(...)
        w <- fit_weights(object)
        if(type %in% c('LD', 'LDG2') && is.null(attr(object, 'fit_message')))
            message_fit_weights(object, 'residuals')
        if(.hasSlot(object@Model$lrPars, 'beta'))
            stop('Latent regression models not yet supported', call.=FALSE)
        discrete <- use_dentype_estimate <- FALSE
        if(!is.null(dots$use_dentype_estimate))
            use_dentype_estimate <- dots$use_dentype_estimate
        if(!is.null(dots$discrete) || use_dentype_estimate) discrete <- TRUE
        K <- object@Data$K
        data <- object@Data$data
        N <- nrow(data)
        J <- ncol(data)
        nfact <- extract.mirt(object, 'nfact')
        res <- matrix(0,J,J)
        diag(res) <- NA
        colnames(res) <- rownames(res) <- colnames(data)
        if(!is.null(Theta)){
            if(!is.matrix(Theta)) Theta <- matrix(Theta)
            if(nrow(Theta) > nrow(data))
                Theta <- Theta[-extract.mirt(object, 'completely_missing'), , drop=FALSE]
            stopifnot("Theta does not have the correct number of rows" =
                          nrow(Theta) == nrow(object@Data$data))
        }
        if(!discrete){
            if(is.null(quadpts)){
                if(QMC) quadpts <- 5000L
                else if(object@Options$method != 'AQEM') quadpts <- object@Options$quadpts
                else quadpts <- NaN
            }
            if(is.nan(quadpts))
                quadpts <- select_quadpts(nfact)
            gp <- object@ParObjects$pars[[object@Data$nitems + 1L]]
            if(gp@dentype == 'custom' && !is.null(object@Internals$theta_lim))
                theta_lim <- object@Internals$theta_lim
            theta <- as.matrix(quad_nodes(theta_lim, quadpts, gp))
            if(type != 'Q3'){
                Theta <- if(QMC){
                    QMC_quad(npts=quadpts, nfact=nfact, random.type=QMC.type)
                } else {
                    if(nfact > 3L)
                        warning('High-dimensional models should use QMC integration instead',
                                call.=FALSE)
                    thetaComb(theta, nfact)
                }
            } else if(is.null(Theta)){
                Theta <- fscores(object, verbose=FALSE, full.scores=TRUE, leave_missing=TRUE, ...)
            }
        } else {
            Theta <- object@Model$Theta
        }
        itemnames <- colnames(data)
        listtabs <- list()
        calcG2 <- ifelse(type == 'LDG2', TRUE, FALSE)
        if(type %in% c('LD', 'LDG2')){
            if(!discrete){
                groupPars <- ExtractGroupPars(object@ParObjects$pars[[object@Data$nitems + 1L]])
                if(QMC){
                    Theta <- Theta_meanSigma_shift(Theta, groupPars$gmeans, groupPars$gcov)
                    prior <- rep(1/nrow(Theta), nrow(Theta))
                } else {
                    prior <- if(gp@dentype == 'custom') as.vector(gp@den(gp, Theta))
                        else mirt_dmvnorm(Theta,groupPars$gmeans, groupPars$gcov)
                    prior <- prior/sum(prior)
                }
            } else {
                prior <- lr_discrete_marginal(object)
            }
            mins <- extract.mirt(object, 'mins')
            df <- (object@Data$K - 1) %o% (object@Data$K - 1)
            diag(df) <- NA
            Theta <- simdata_prodterms(Theta, object)
            colnames(df) <- rownames(df) <- colnames(res)
            for(i in seq_len(J)){
                for(j in seq_len(J)){
                    if(i < j){
                        Theta1 <- Theta2 <- Theta
                        if(object@ParObjects$pars[[i]]@nfixedeffects > 0)
                            Theta1 <- cbind(object@ParObjects$pars[[i]]@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
                        if(object@ParObjects$pars[[j]]@nfixedeffects > 0)
                            Theta2 <- cbind(object@ParObjects$pars[[j]]@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
                        P1 <- ProbTrace(x=object@ParObjects$pars[[i]], Theta=Theta1)
                        P2 <- ProbTrace(x=object@ParObjects$pars[[j]], Theta=Theta2)
                        # categories may not be observed (e.g., within a group)
                        tab <- weighted_table(factor(data[,i], levels=seq_len(K[i]) - 1L + mins[i]),
                                              factor(data[,j], levels=seq_len(K[j]) - 1L + mins[j]), w)
                        Etab <- matrix(0,K[i],K[j])
                        NN <- sum(tab)
                        for(k in seq_len(K[i]))
                            for(m in seq_len(K[j]))
                                Etab[k,m] <- NN * sum(P1[,k] * P2[,m] * prior)
                        s <- try(gamma_cor(tab) - gamma_cor(Etab), TRUE)
                        if(is.nan(s) || is(s, 'try-error')){
                            res[i,j] <- res[j,i] <- NaN
                            next
                        }
                        if(s == 0) s <- 1
                        if(calcG2){
                            tmp <- tab
                            tmp[tab == 0] <- NA
                            res[j,i] <- 2 * sum(tmp * log(tmp/Etab), na.rm=TRUE)
                        } else {
                            res[j,i] <- sum(((tab - Etab)^2)/Etab)
                        }
                        res[i,j] <- sign(s) * sqrt( abs(res[j,i]) / (NN * min(c(K[i],K[j]) - 1L)))
                        df[i,j] <- pchisq(abs(res[j,i]), df=df[j,i], lower.tail=FALSE)
                        if(tables){
                            tmp <- paste0(itemnames[i], '_', itemnames[j])
                            listtabs[[tmp]] <- list(Obs=tab, Exp=Etab, std_res=(tab-Etab)/sqrt(Etab))
                        }
                        if(approx.z)
                            res[j,i] <- sign(res[i,j]) * (sqrt(2 * res[j,i]) - sqrt(2 * df[j,i] - 1))
                    }
                }
            }
            if(df.p)
                df[upper.tri(df)] <- p.adjust(df[upper.tri(df)], method=p.adjust)
            if(tables) return(listtabs)
            if(df.p){
                class(df) <- c('mirt_matrix', 'matrix')
                if(verbose){
                    cat("Degrees of freedom (lower triangle) and p-values:\n\n")
                    print(df, ..., na.print = " ")
                    cat("\n")
                }
            }
            if(verbose){
                cat("LD matrix (lower triangle) and standardized residual correlations (upper triangle)\n")
                cat("\nUpper triangle summary:\n")
                print(round(summary(res[upper.tri(res)]), 3))
                cat("\n")
            }
            res <- suppressMat(res, suppress=suppress, upper=upper)
            class(res) <- c('mirt_matrix', 'matrix')
            if(verbose) print(res, ..., na.print = " ")
            if(df.p){
                ret <- list(df, res)
                names(ret) <- c('df.p', type)
                return(invisible(ret))
            }
            return(invisible(res))
        } else if(type == 'exp'){
            r <- object@Data$Freq[[1L]]
            if(!is.null(w)){
                N <- sum(w)
                r <- r * N / sum(r) # effective frequencies for sampling weights
            }
            res <- (r - object@Internals$Pl * N) / sqrt(object@Internals$Pl * N)
            expected <- N * object@Internals$Pl
            tabdata <- object@Data$tabdata
            ISNA <- is.na(rowSums(tabdata))
            expected[ISNA] <- res[ISNA] <- NA
            tabdata <- data.frame(tabdata,r,expected,res)
            colnames(tabdata) <- c(colnames(object@Data$tabdata),"freq","exp","std.res")
            if(full.scores){
                tabdata[, 'exp'] <- object@Internals$Pl / r * N
                tabdata2 <- object@Data$tabdata
                stabdata2 <- apply(tabdata2, 1, paste, sep='', collapse = '/')
                sfulldata <- apply(object@Data$data, 1, paste, sep='', collapse = '/')
                scoremat <- tabdata[match(sfulldata, stabdata2), 'exp', drop = FALSE]
                res <- (1-scoremat) / sqrt(scoremat)
                colnames(res) <- 'std.res'
                ret <- cbind(object@Data$data, scoremat, res)
                ret[is.na(rowSums(ret)), c('exp', 'std.res')] <- NA
                rownames(ret) <- NULL
                ret <- as.mirt_df(ret)
                return(ret)
            } else {
                tabdata <- tabdata[do.call(order, as.data.frame(tabdata[,1:J])),]
                if(!is.null(printvalue)){
                    if(!is.numeric(printvalue)) stop('printvalue is not a number.', call.=FALSE)
                    tabdata <- tabdata[abs(tabdata[ ,ncol(tabdata)]) > printvalue, ]
                }
                tabdata <- as.mirt_df(tabdata)
                rownames(tabdata) <- NULL
                return(tabdata)
            }
        } else if(type == 'expfull'){
            K <- extract.mirt(object, 'K')
            nitems <- length(K)
            resp <- vector('list', nitems)
            for(i in seq_len(nitems))
                resp[[i]] <- 0L:(K[i]-1L)
            tabdata <- expand.grid(resp)
            rownames(tabdata) <- NULL
            tabdata <- t(t(tabdata) + extract.mirt(object, 'mins'))
            colnames(tabdata) <- colnames(extract.mirt(object, 'data'))
            sv <- mod2values(object)
            nfact <- extract.mirt(object, 'nfact')
            tmpdat <- matrix(0, nrow=2, ncol=nitems)
            colnames(tmpdat) <- colnames(tabdata)
            settings <- refit_dots(refit_settings(object),
                                   drop=c('survey.weights', 'survey.weights.type'))
            model <- if(is.null(settings$BFACTOR)) prodterms_model(object) else
                extract.mirt(object, 'model')
            technical <- list()
            technical$customPriorFun <- refit_prior(object)
            technical <- refit_technical(object, technical)
            args <- c(list(model=model, pars=sv, TOL=NaN, technical=technical), settings)
            large <- do.call(mirt::mirt, c(list(data=tmpdat, large='return'), args))
            large$tabdata <- poly2dich(tabdata)
            large$Freq$all <- rep(1L, nrow(tabdata))
            large$tabdata2 <- tabdata
            full_object <- do.call(mirt::mirt, c(list(data=tabdata, large=large), args))
            Pl <- full_object@Internals$Pl
            r <- integer(length(Pl))
            ro <- object@Data$Freq[[1L]]
            N <- sum(ro)
            for(i in seq_len(length(ro))){
                pick <- colSums(t(tabdata) == object@Data$tabdata[i,]) == ncol(tabdata)
                r[pick] <- ro[i]
            }
            res <- (r - Pl * N) / sqrt(Pl * N)
            expected <- N * Pl
            tabdata <- data.frame(tabdata,r,expected,res)
            colnames(tabdata) <- c(colnames(object@Data$data),"freq","exp","res")
            tabdata <- tabdata[do.call(order, as.data.frame(tabdata[,1:J])),]
            rownames(tabdata) <- 1:length(r)
            if(!is.null(printvalue)){
                if(!is.numeric(printvalue)) stop('printvalue is not a number.', call.=FALSE)
                tabdata <- tabdata[abs(tabdata[ ,ncol(tabdata)]) > printvalue, ]
            }
            tabdata <- as.mirt_df(tabdata)
            return(tabdata)
        } else if(type == 'Q3'){
            if(discrete && !use_dentype_estimate)
                stop('residual type not supported for discrete density forms', call.=FALSE)
            Theta <- simdata_prodterms(Theta, object)
            dat <- matrix(NA, N, 2L)
            diag(res) <- 1
            for(i in seq_len(J)){
                ei <- extract.item(object, item=i)
                Thetastar <- Theta
                if(ei@nfixedeffects > 0)
                    Thetastar <- cbind(ei@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
                EI <- expected.item(ei, Theta=Thetastar)
                dat[ ,1L] <- object@Data$data[ ,i] - EI
                for(j in seq_len(J)){
                    if(i < j){
                        ej <- extract.item(object, item=j)
                        if(ej@nfixedeffects > 0)
                            Thetastar <- cbind(ej@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
                        EJ <- expected.item(ej, Theta=Thetastar)
                        dat[,2L] <- object@Data$data[ ,j] - EJ
                        res[i,j] <- res[j,i] <- if(is.null(w)) cor(na.omit(dat))[1L,2L] else {
                            obs <- !is.na(rowSums(dat))
                            stats::cov.wt(dat[obs, ], wt=w[obs] / sum(w[obs]), cor=TRUE)$cor[1L,2L]
                        }
                    }
                }
            }
            if(verbose){
                cat("Q3 summary statistics:\n")
                print(round(summary(res[upper.tri(res)]), 3))
                cat("\n")
            }
            res <- suppressMat(res, suppress=suppress, upper=upper)
            class(res) <- c('mirt_matrix', 'matrix')
            if(verbose) print(res, ..., na.print = " ")
            return(invisible(res))
        } else if(type == 'JSI'){
            nfact <- extract.mirt(object, 'nfact')
            stopifnot(nfact == 1L)
            nitems <- extract.mirt(object, 'nitems')
            # itemtypes without a single slope (e.g., gsequential) are reported as NA
            has_slope <- sapply(coef(object)[1:nitems], function(x) 'a1' %in% colnames(x))
            if(!any(has_slope))
                stop('type = \'JSI\' requires itemtypes with a single slope (a1)', call.=FALSE)
            technical$omp <- FALSE
            technical <- refit_technical(object, technical)
            as_drop <- myLapply(seq_len(nitems), function(item, mod, technical, ...){
                tmpdat <- extract.mirt(mod, 'data')[,-item]
                settings <- refit_drop_item(refit_settings(mod), item=item,
                                            itemnames=extract.mirt(mod, 'itemnames'))
                args <- c(list(data=tmpdat, model=prodterms_model(mod, ncol(tmpdat)),
                               technical=technical),
                          refit_dots(settings, list(...)))
                # keep the priors, constraints, and fixed parameters of the remaining items
                sv <- refit_values(mod, do.call(mirt::mirt, c(args, list(pars='values'))))
                tmpmod <- do.call(mirt::mirt, c(args, list(pars=sv, SE=TRUE, verbose=FALSE)))
                # SEs are missing when the information matrix could not be inverted
                sapply(coef(tmpmod, printSE=TRUE)[1:ncol(tmpdat)], function(x){
                    if(!('a1' %in% colnames(x))) return(c(NA, NA))
                    c(x[1L, 'a1'], if(nrow(x) > 1L) x[2L, 'a1'] else NA)
                })
            }, mod=object, technical=technical, ...)
            as <- sapply(coef(object)[1:nitems], function(x)
                if('a1' %in% colnames(x)) x[1L, 'a1'] else NA)
            retmat <- matrix(NA, nitems, nitems)
            colnames(retmat) <- rownames(retmat) <- extract.mirt(object, 'itemnames')
            for(i in seq_len(nitems)){
                tmp <- as_drop[[i]]
                pick <- colnames(tmp)
                zs <- (as[pick] - tmp[1L, ]) / tmp[2L, ]
                retmat[i, pick] <- zs
            }
            if(fold) retmat <- retmat + t(retmat)
            retmat <- suppressMat(retmat, suppress=suppress, upper=upper)
            class(retmat) <- c('mirt_matrix', 'matrix')
            if(verbose){
                cat("JSI summary statistics:\n")
                print(round(summary(na.omit(as.vector(retmat))), 3))
                cat("\n")
                print(retmat, ..., na.print = " ")
            }
            return(invisible(retmat))
        } else {
            stop('specified type does not exist', call.=FALSE)
        }
    }
)

#' Plot test-level functions of a fitted model
#'
#' Draws plots that show how the whole test behaves across the latent trait, such as the expected total
#' score, the test information, standard errors, and reliability, as well as the
#' response curves of all items at once. To examine a single item in more detail see
#' \code{\link{itemplot}}.
#'
#' @param x an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, \code{MixtureClass}, or \code{DiscreteClass}.
#'   Note that not every \code{type} is available for every class
#'   (see the \code{type} argument and the Details section)
#' @param y an arbitrary missing argument required for \code{R CMD check}
#' @param type type of plot to view. Not all types are supported for every object class
#'   or number of latent dimensions; see the Details section for which
#'   types are available for each class. Can be
#'   \describe{
#'     \item{\code{'score'}}{expected total score}
#'     \item{\code{'info'}}{test information function}
#'     \item{\code{'SE'}}{test standard error function}
#'     \item{\code{'infoSE'}}{a combined test information and standard error plot}
#'     \item{\code{'rxx'}}{reliability function}
#'     \item{\code{'trace'}}{probability of each response category, for each item}
#'     \item{\code{'itemscore'}}{expected score for each item}
#'     \item{\code{'infotrace'}}{information function for each item}
#'     \item{\code{'infocontour'}}{test information contour plot}
#'     \item{\code{'scorecontour'}}{expected total score contour plot}
#'     \item{\code{'SEcontour'}}{test standard error contour plot}
#'     \item{\code{'posteriorTheta'}}{posterior for the latent trait distribution}
#'     \item{\code{'gen.difficulty'}}{plots items by generalized difficulty estimates
#'       (see \code{\link{gen.difficulty}})}
#'     \item{\code{'EAPsum'}}{compares the observed total scores to their expected values, based
#'       on the EAP for sum-scores method (see \code{\link{fscores}})}
#'     \item{\code{'RE'}}{relative efficiency of each group's test information
#'       function compared to the first group (\code{MultipleGroupClass} objects only)}
#'   }
#'
#'   Note that if \code{dentype = 'empiricalhist'} was used in estimation then
#'   the type \code{'empiricalhist'}
#'   also will be available to generate the empirical histogram plot, and if
#'   \code{dentype = 'Davidian-#'} was used then the type \code{'Davidian'}
#'   will also be available to generate the curve estimates at the quadrature
#'   nodes used during estimation.
#'
#'   For \code{DiscreteClass} objects (from \code{\link{mdirt}}) this argument
#'   is instead passed to \code{\link[lattice]{xyplot}} as the lattice plotting
#'   type (default is \code{'b'}, for both points and lines)
#' @param collapse logical; for \code{MixtureClass} objects only. If \code{FALSE}
#'   (default) the latent classes are plotted as separate groups using the
#'   \code{MultipleGroupClass} method, and therefore only the \code{type}s supported
#'   for multiple-group objects are available. If \code{TRUE}, the
#'   functions are combined into a single curve weighted by the
#'   estimated mixing proportions
#' @param drop2 logical; for dichotomous items, only plot the curve for the second (e.g., correct)
#'   response category? The curve for the first category is redundant as the two sum to 1
#' @param degrees numeric value ranging from 0 to 90 indicating the direction, relative to the first
#'   dimension, in which the information is computed for multidimensional models.
#'   If a vector is used then a bubble plot is created with the summed information
#'   across the angles specified (e.g., \code{degrees = seq(0, 90, by=10)})
#' @param theta_lim lower and upper limits of the latent trait (theta) to be evaluated, and is
#'   used in conjunction with \code{npts}
#' @param npts number of points used to draw the plot.
#'   Larger values make plots look smoother
#' @param MI number of plausible parameter sets to draw when adding confidence intervals to the plot.
#'   If greater than 0 the interval is drawn as a shaded region. Requires that the model
#'   was fitted with \code{SE = TRUE}
#' @param CI a number from 0 to 1 indicating the confidence interval to select when MI input is
#'   used. Default uses the 95\% confidence (CI = .95)
#' @param rot allows rotation of the 3D graphics
#' @param which.items numeric vector indicating which items to be used when plotting. Default is
#'   to use all available items
#' @param facet_items logical; apply grid of plots across items? If \code{FALSE}, items will be
#'   placed in one plot for each group
#' @param profile logical; provide a profile plot of response probabilities (objects returned from
#'   \code{\link{mdirt}} only)
#' @param auto.key plotting argument passed to \code{\link[lattice]{lattice}}
#' @param par.strip.text plotting argument passed to \code{\link[lattice]{lattice}}
#' @param par.settings plotting argument passed to \code{\link[lattice]{lattice}}
#' @param ehist.cut a probability value indicating a threshold for excluding cases in empirical
#'   histogram plots. Values larger than the default will include more points in the tails of the
#'   plot, potentially squishing the 'meat' of the plot to take up less area than visually desired
#' @param main argument passed to lattice. Default generated automatically
#' @param drape logical argument passed to lattice. Default generated automatically
#' @param gen.diff_type argument passed to \code{type} in \code{\link{gen.difficulty}}
#' @param colorkey logical argument passed to lattice. Default generated automatically
#' @param add.ylab2 logical argument passed to lattice. Default generated automatically
#' @param ... additional arguments to be passed to lattice
#'
#' @details
#' The plot \code{type}s that are available depend on the class of the
#' object supplied and on the number of latent dimensions in the model.
#' Supplying a \code{type} that is not supported for a given object will
#' result in an error.
#'
#' \describe{
#'   \item{\code{SingleGroupClass}}{Models with up to three latent dimensions can be plotted.
#'     For unidimensional models all types listed above are supported, except
#'     \code{'infocontour'}, \code{'SEcontour'}, \code{'scorecontour'}, and \code{'RE'}.
#'     For two-dimensional models the supported types are \code{'info'},
#'     \code{'infocontour'}, \code{'SE'}, \code{'SEcontour'}, \code{'score'},
#'     \code{'scorecontour'}, \code{'trace'}, \code{'itemscore'}, \code{'infotrace'},
#'     and \code{'EAPsum'}.
#'     For three-dimensional models the supported types are \code{'info'},
#'     \code{'infocontour'}, \code{'SE'}, \code{'SEcontour'}, \code{'score'},
#'     \code{'scorecontour'}, and \code{'EAPsum'}. The \code{MI} confidence interval option is only
#'     available for unidimensional models}
#'   \item{\code{MultipleGroupClass}}{Models with up to two latent dimensions can be plotted,
#'     where each group's function is drawn as a separate curve (or panel).
#'     For unidimensional models the supported types are \code{'info'},
#'     \code{'SE'}, \code{'infoSE'}, \code{'RE'}, \code{'score'}, \code{'trace'},
#'     \code{'itemscore'}, \code{'infotrace'}, \code{'gen.difficulty'},
#'     \code{'EAPsum'}, \code{'empiricalhist'}, and \code{'Davidian'}.
#'     For \code{'infoSE'} the information functions are drawn with solid
#'     lines and the standard error functions with dashed lines.
#'     For two-dimensional models the supported types are \code{'info'},
#'     \code{'infocontour'}, \code{'SE'}, \code{'RE'}, \code{'score'}, and \code{'EAPsum'}.
#'     The types \code{'rxx'}, \code{'SEcontour'}, \code{'scorecontour'}, and
#'     \code{'posteriorTheta'} are not currently supported, nor is the
#'     \code{MI} argument. To obtain these plots for a specific group, extract
#'     the group first with \code{\link{extract.group}} and use the
#'     \code{SingleGroupClass} method (e.g.,
#'     \code{plot(extract.group(x, 1), type = 'rxx')})}
#'   \item{\code{MixtureClass}}{When \code{collapse = FALSE} the latent classes are
#'     treated as groups and the \code{MultipleGroupClass} types apply. When
#'     \code{collapse = TRUE} the supported types are \code{'info'}, \code{'SE'},
#'     \code{'infoSE'}, \code{'trace'}, \code{'score'}, \code{'itemscore'},
#'     \code{'infocontour'}, \code{'SEcontour'}, \code{'infotrace'}, and
#'     \code{'scorecontour'}}
#'   \item{\code{DiscreteClass}}{Only plots of the class-conditional response
#'     probabilities are available (optionally as profile plots via \code{profile = TRUE}),
#'     and \code{type} is passed to lattice instead. Multiple-group latent class
#'     models are not currently supported}
#' }
#'
#' @name plot-method
#' @export
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @aliases plot,SingleGroupClass-method
#' @aliases  plot,MultipleGroupClass-method plot,SingleGroupClass,missing-method
#' @aliases  plot,DiscreteClass,missing-method plot,MixtureClass,missing-method
#' @aliases  plot,MixedClass,missing-method
#' @rdname plot-method
#' @examples
#'
#' \donttest{
#' x <- mirt(Science, SE=TRUE)
#' plot(x)
#' plot(x, type = 'info')
#' plot(x, type = 'infotrace')
#' plot(x, type = 'infotrace', facet_items = FALSE)
#' plot(x, type = 'infoSE')
#' plot(x, type = 'rxx')
#' plot(x, type = 'posteriorTheta')
#' plot(x, type = 'gen.difficulty')
#'
#' # confidence interval plots when information matrix computed
#' plot(x)
#' plot(x, MI=100)
#' plot(x, type='info', MI=100)
#' plot(x, type='SE', MI=100)
#' plot(x, type='rxx', MI=100)
#'
#' # use the directlabels package to put labels on tracelines
#' library(directlabels)
#' plt <- plot(x, type = 'trace')
#' direct.label(plt, 'top.points')
#'
#' # additional modifications can be made via update().
#' # See ?update.trellis for further documentation
#' plt
#' update(plt, ylab = expression(Prob(theta)),
#'             main = "Item Traceline Functions") # ylab/main changed
#'
#' set.seed(1234)
#' group <- sample(c('g1','g2'), nrow(Science), TRUE)
#' x2 <- multipleGroup(Science, 1, group)
#' plot(x2)
#' plot(x2, type = 'trace')
#' plot(x2, type = 'trace', which.items = 1:2)
#' plot(x2, type = 'itemscore', which.items = 1:2)
#' plot(x2, type = 'trace', which.items = 1, facet_items = FALSE) #facet by group
#' plot(x2, type = 'info')
#' plot(x2, type = 'infoSE')
#' plot(x2, type = 'gen.difficulty')
#'
#' x3 <- mirt(Science, 2)
#' plot(x3, type = 'info')
#' plot(x3, type = 'SE', theta_lim = c(-3,3))
#'
#' }
setMethod(
    f = "plot",
    signature = signature(x = 'SingleGroupClass', y = 'missing'),
    definition = function(x, y, type = 'score', npts = 200, drop2 = TRUE, degrees = 45,
                          theta_lim = c(-6,6), which.items = 1:extract.mirt(x, 'nitems'),
                          gen.diff_type = 'IRF', MI = 0, CI = .95, rot = list(xaxis = -70, yaxis = 30, zaxis = 10),
                          facet_items = TRUE, main = NULL,
                          drape = TRUE, colorkey = TRUE, ehist.cut = 1e-10, add.ylab2 = TRUE,
                          par.strip.text = list(cex = 0.7),
                          par.settings = list(strip.background = list(col = '#9ECAE1'),
                                              strip.border = list(col = "black")),
                          auto.key = list(space = 'right', points=FALSE, lines=TRUE),
                          profile = FALSE, ...)
    {
        dots <- list(...)
        cont.items <- which(x@Model$itemtype %in% continuous_itemtypes())
        if(!(type %in% c('info', 'SE', 'infoSE', 'rxx', 'trace', 'score', 'itemscore',
                       'infocontour', 'infotrace', 'scorecontour', 'empiricalhist', 'Davidian',
                       'EAPsum', 'posteriorTheta', 'gen.difficulty', 'SEcontour')))
            stop('type supplied is not supported', call.=FALSE)
        if (any(degrees > 90 | degrees < 0))
            stop('Improper angle specified. Must be between 0 and 90.', call.=FALSE)
        rot <- list(x = rot[[1]], y = rot[[2]], z = rot[[3]])
        nfact <- x@Model$nfact
        if(nfact > 3) stop("Can't plot high dimensional models.", call.=FALSE)
        J <- x@Data$nitems
        if(x@ParObjects$pars[[J + 1L]]@dentype == 'custom')
            theta_lim <- plot_theta_lim(x@Internals$theta_lim, x@ParObjects$pars[[J + 1L]])
        theta <- seq(theta_lim[1L],theta_lim[2L],length.out=npts/(nfact^2))
        ThetaFull <- Theta <- thetaComb(theta, nfact)
        prodlist <- attr(x@ParObjects$pars, 'prodlist')
        if(all(x@Data$K[which.items] == 2L) && facet_items) auto.key <- FALSE
        if(length(prodlist))
            ThetaFull <- prodterms(Theta,prodlist)
        if(length(degrees) > ncol(ThetaFull)) type <- 'infoangle'
        if(length(degrees) == 1L) degrees <- rep(degrees, ncol(ThetaFull))
        info <- numeric(nrow(ThetaFull))
        if(type %in% c('info', 'infocontour', 'rxx', 'SE', 'infoSE', 'SEcontour'))
            info <- testinfo(x, ThetaFull, degrees = degrees, which.items=which.items)
        if(type == 'infoangle'){
            for(i in seq_len(length(degrees)))
                info <- info + testinfo(x, ThetaFull, degrees = rep(degrees[i], ncol(ThetaFull)),
                                        which.items=which.items)
        }
        mins <- x@Data$mins
        maxs <- extract.mirt(x, 'K') + mins - 1
        rotate <- if(is.null(dots$rotate)) 'none' else dots$rotate
        if (x@Options$exploratory){
            if(!is.null(dots$rotate)){
                so <- summary(x, verbose=FALSE, digits=5, ...)
                a <- rotateLambdas(so, x@ParObjects$pars)
                for(i in 1:J)
                    x@ParObjects$pars[[i]]@par[1:nfact] <- a[i, ]
            }
        }
        itemtrace <- computeItemtrace(x@ParObjects$pars, ThetaFull, x@Model$itemloc,
                                      CUSTOM.IND=x@Internals$CUSTOM.IND)
        score <- c()
        for(i in 1:J)
            score <- c(score, (0:(x@Data$K[i]-1) + mins[i]) * (i %in% which.items))
        score <- matrix(score, nrow(itemtrace), ncol(itemtrace), byrow = TRUE)
        plt <- data.frame(cbind(info,score=rowSums(score*itemtrace),Theta=Theta))
        if(length(cont.items)){
            # continuous items contribute their expected responses (raw response scale)
            plt$score <- rowSums(expected.test(x, ThetaFull, individual=TRUE)[, which.items,
                                                                               drop=FALSE])
            for(i in cont.items){
                mins[i] <- x@ParObjects$pars[[i]]@bounds[1L]
                maxs[i] <- x@ParObjects$pars[[i]]@bounds[2L]
            }
        }
        bundle <- length(which.items) != J
        gp <- ExtractGroupPars(x@ParObjects$pars[[J+1]])
        if(MI > 0L && nfact == 1L){
            tmpx <- x
            if(!x@Options$SE)
                stop('Must compute an information matrix', call.=FALSE)
            covB <- x@vcov
            pre.ev <- eigen(covB)
            names <- colnames(covB)
            tmp <- lapply(names, function(x, split){
                as.numeric(strsplit(x, split=split)[[1L]][-1L])
            }, split='\\.')
            imputenums <- do.call(c, tmp)
            CIscore <- CIinfo <- CIrxx <- matrix(0, MI, length(plt$score))
            for(i in seq_len(MI)){
                while(TRUE){
                    tmp <- try(imputePars(pars=x@ParObjects$pars, pre.ev=pre.ev,
                                          imputenums=imputenums, constrain=x@Model$constrain),
                               silent=TRUE)
                    if(!is(tmp, 'try-error')) break
                }
                tmpx@ParObjects$pars <- tmp
                gp2 <- ExtractGroupPars(tmp[[J+1]])
                itemtrace <- computeItemtrace(tmpx@ParObjects$pars, ThetaFull, x@Model$itemloc,
                                              CUSTOM.IND=x@Internals$CUSTOM.IND)
                tmpscore <- if(length(cont.items))
                    rowSums(expected.test(tmpx, ThetaFull, individual=TRUE)[, which.items,
                                                                            drop=FALSE])
                    else rowSums(score * itemtrace)
                CIscore[i, ] <- tmpscore
                CIinfo[i, ] <- testinfo(tmpx, ThetaFull)
                CIrxx[i, ] <- CIinfo[i, ] / (CIinfo[i, ] + 1/gp2$gcov[1L,1L])
            }
        }
        mins <- mins[which.items]
        maxs <- maxs[which.items]
        ybump <- (max(maxs) - min(mins))/15
        ybump_full <- (sum(maxs) - sum(mins))/15
        if(type == 'EAPsum'){
            if(is.null(main))
                main <- "Expected vs Observed Sum-Scores"
            fs <- fscores(x, method = 'EAPsum', full.scores=FALSE, verbose=FALSE, ...)
            plt <- with(fs, data.frame(Scores=Sum.Scores, y=c(observed, expected),
                                       group = rep(c('observed', 'expected'), each=nrow(fs))))
            return(xyplot(y~Scores, plt, type='l', main = main, group=plt$group,
                   auto.key=auto.key, xlab = expression(Sum-Score), ylab=expression(n),
                   par.strip.text=par.strip.text, par.settings=par.settings, ...))
        }
        if(nfact == 3){
            colnames(plt) <- c("info", "score", "Theta1", "Theta2", "Theta3")
            plt$SE <- 1 / sqrt(plt$info)
            if(type == 'infocontour'){
                if(is.null(main)){
                    main <- paste("Test Information Contour")
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(contourplot(info ~ Theta1 * Theta2 | Theta3, data = plt,
                                   main = main, xlab = expression(theta[1]),
                                   ylab = expression(theta[2]),
                                   par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'scorecontour'){
                if(is.null(main)){
                    main <- paste("Expected Score Contour")
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(contourplot(score ~ Theta1 * Theta2 | Theta3, data = plt,
                                   main = main, xlab = expression(theta[1]),
                                   ylab = expression(theta[2]),
                                   par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'info'){
                if(is.null(main)){
                    main <- "Test Information"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(wireframe(info ~ Theta1 + Theta2 | Theta3, data = plt, main = main,
                                 zlab=expression(I(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'SEcontour'){
                if(is.null(main)){
                    main <- "Test Standard Errors"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(contourplot(SE ~ Theta1 * Theta2 | Theta3, data = plt,
                                          main = main, xlab = expression(theta[1]),
                                          ylab = expression(theta[2]),
                                   par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'score'){
                if(is.null(main)){
                    main <- if(bundle) "Expected Bundle Score" else "Expected Total Score"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(wireframe(score ~ Theta1 + Theta2 | Theta3, data = plt, main = main,
                                 zlim=c(sum(mins)-ybump_full, sum(maxs)+ybump_full),
                                 zlab=expression(Total(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'SE'){
                if(is.null(main)){
                    main <- "Test Standard Errors"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(wireframe(SE ~ Theta1 + Theta2 | Theta3, data = plt, main = main,
                                 zlab=expression(SE(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else {
                stop('plot type not supported for three dimensional model', call.=FALSE)
            }
        } else if(nfact == 2){
            colnames(plt) <- c("info", "score", "Theta1", "Theta2")
            plt$SE <- 1 / sqrt(plt$info)
            if(type == 'infocontour'){
                if(is.null(main)){
                    main <- paste("Test Information Contour")
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(contourplot(info ~ Theta1 * Theta2, data = plt,
                                   main = main, xlab = expression(theta[1]),
                                   ylab = expression(theta[2]),
                                   par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'scorecontour'){
                if(is.null(main)){
                    main <- paste("Expected Score Contour")
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(contourplot(score ~ Theta1 * Theta2, data = plt,
                                   main = main, xlab = expression(theta[1]),
                                   ylab = expression(theta[2]),
                                   par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'info'){
                if(is.null(main)){
                    main <- "Test Information"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(wireframe(info ~ Theta1 + Theta2, data = plt, main = main,
                                 zlab=expression(I(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'trace'){
                if(is.null(main))
                    main <- 'Item Probability Functions'
                P <- vector('list', length(which.items))
                names(P) <- colnames(x@Data$data)[which.items]
                ind <- 1L
                for(i in which.items){
                    tmp <- probtrace(extract.item(x, i), ThetaFull)
                    if(ncol(tmp) == 2L && drop2) tmp <- tmp[,2, drop=FALSE]
                    tmp2 <- data.frame(P=as.numeric(tmp), cat=gl(ncol(tmp), k=nrow(ThetaFull),
                                                                 labels=paste0('P', seq_len(ncol(tmp)))))
                    P[[ind]] <- tmp2
                    ind <- ind + 1L
                }
                nrs <- sapply(P, nrow)
                Pstack <- do.call(rbind, P)
                names <- c()
                for(i in seq_len(length(nrs)))
                    names <- c(names, rep(names(P)[i], nrs[i]))
                plotobj <- data.frame(Pstack, item=names, Theta=ThetaFull)
                plotobj$item <- factor(plotobj$item, levels = colnames(x@Data$data)[which.items])
                return(wireframe(P ~ Theta.1 * Theta.2 | item, plotobj, zlim = c(-0.1,1.1), group=plotobj$cat,
                                 zlab=expression(P(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'infotrace'){
                if(is.null(main))
                    main <- 'Item Information'
                I <- matrix(NA, nrow(Theta), J)
                for(i in which.items){
                    ei <- extract.item(x, i)
                    ThetaFullstar <- ThetaFull
                    if(ei@nfixedeffects > 0)
                        ThetaFullstar <- cbind(ei@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], ThetaFull)
                    I[,i] <- iteminfo(ei, ThetaFullstar, degrees=degrees)
                }
                I <- t(na.omit(t(I)))
                items <- rep(colnames(x@Data$data)[which.items], each=nrow(Theta))
                plotobj <- data.frame(I = as.numeric(I), Theta=ThetaFull, item=items)
                plotobj$item <- factor(plotobj$item, levels = colnames(x@Data$data)[which.items])
                return(wireframe(I ~ Theta.1 * Theta.2 | item, plotobj, group=plotobj$cat,
                                 zlab=expression(P(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'itemscore'){
                if(is.null(main))
                    main <- 'Expected Item Score'
                S <- vector('list', length(which.items))
                names(S) <- colnames(x@Data$data)[which.items]
                ind <- 1L
                for(i in which.items){
                    ei <- extract.item(x, i)
                    ThetaFullstar <- ThetaFull
                    if(ei@nfixedeffects > 0)
                        ThetaFullstar <- cbind(ei@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], ThetaFull)
                    S[[ind]] <- expected.item(ei, ThetaFullstar, mins[i])
                    ind <- ind + 1L
                }
                Sstack <- do.call(c, S)
                names <- rep(names(S), each = nrow(ThetaFull))
                plotobj <- data.frame(S=Sstack, item=names, Theta=ThetaFull)
                plotobj$item <- factor(plotobj$item, levels = colnames(x@Data$data)[which.items])
                return(wireframe(S ~ Theta.1 * Theta.2 | item, plotobj, group=plotobj$cat,
                                 zlab=expression(P(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'SEcontour'){
                if(is.null(main)){
                    main <- "Test Standard Errors"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(contourplot(SE ~ Theta1 * Theta2, data = plt,
                                          main = main, xlab = expression(theta[1]),
                                          ylab = expression(theta[2]),
                                   par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'score'){
                if(is.null(main)){
                    main <- if(bundle) "Expected Bundle Score" else "Expected Total Score"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(wireframe(score ~ Theta1 + Theta2, data = plt, main = main,
                                 zlim=c(sum(mins)-ybump_full, sum(maxs)+ybump_full),
                                 zlab=expression(Total(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'infoangle'){
                if(is.null(main)){
                    main <- 'Information across different angles'
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                graphics::symbols(plt$Theta1, plt$Theta2, circles = sqrt(plt$info/pi), inches = .35, fg='white', bg='blue',
                        xlab = expression(theta[1]), ylab = expression(theta[2]),
                        main = main)
            } else if(type == 'SE'){
                if(is.null(main)){
                    main <- "Test Standard Errors"
                    if(x@Options$exploratory) main <- paste0(main, ' (rotate = \'', rotate, '\')')
                }
                return(wireframe(SE ~ Theta1 + Theta2, data = plt, main = main,
                                 zlab=expression(SE(theta)), xlab=expression(theta[1]), ylab=expression(theta[2]),
                                 scales = list(arrows = FALSE), screen = rot, colorkey = colorkey, drape = drape,
                                 par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else {
                stop('plot type not supported for two dimensional model', call.=FALSE)
            }
        } else { # one factor
            colnames(plt) <- c("info", "score", "Theta")
            plt$SE <- 1 / sqrt(plt$info)
            plt$rxx <- plt$info / (plt$info + 1/gp$gcov[1L,1L])
            if(MI > 0){
                bs_range <- function(x, CI){
                    ss <- sort(x)
                    N <- length(ss)
                    ret <- c(upper = ss[min(N, ceiling(N * (1 - (1-CI)/2)))],
                             middle = median(x),
                             lower = ss[max(1L, floor(N * (1-CI)/2))])
                    ret
                }
                tmp <- apply(CIscore, 2, bs_range, CI=CI)
                plt$CIscoreupper <- tmp['upper', ]
                plt$CIscorelower <- tmp['lower', ]
                tmp <- apply(CIinfo, 2, bs_range, CI=CI)
                plt$CIinfoupper <- tmp['upper', ]
                plt$CIinfolower <- tmp['lower', ]
                plt$CISElower <- 1/sqrt(tmp['upper', ])
                plt$CISEupper <- 1/sqrt(tmp['lower', ])
                tmp <- apply(CIrxx, 2, bs_range, CI=CI)
                plt$CIrxxupper <- tmp['upper', ]
                plt$CIrxxlower <- tmp['lower', ]
            }
            if(type == 'info'){
                if(is.null(main))
                    main <- 'Test Information'
                if(MI > 0){
                    return(xyplot(info ~ Theta, data=plt,
                                  upper=plt$CIinfoupper, lower=plt$CIinfolower,
                                  panel = function(x, y, lower, upper, ...){
                                      panel.polygon(c(x, rev(x)), c(upper, rev(lower)),
                                                    col="#E6E6E6", border = FALSE, ...)
                                      panel.xyplot(x, y, type='l', lty=1,...)
                                  },
                                  main = main, ylim=c(min(plt$CIinfolower), max(plt$CIinfoupper)),
                                  ylab = expression(I(theta)), xlab = expression(theta),
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                } else {
                    return(xyplot(info~Theta, plt, type='l', main = main,
                                  xlab = expression(theta), ylab=expression(I(theta)),
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                }
            } else if(type == 'rxx'){
                if(is.null(main))
                    main <- 'Reliability'
                if(MI > 0){
                    return(xyplot(rxx ~ Theta, data=plt,
                                  upper=plt$CIrxxupper, lower=plt$CIrxxlower,
                                  panel = function(x, y, lower, upper, ...){
                                      panel.polygon(c(x, rev(x)), c(upper, rev(lower)),
                                                    col="#E6E6E6", border = FALSE, ...)
                                      panel.xyplot(x, y, type='l', lty=1,...)
                                  },
                                  main = main, ylim=c(-0.1, 1.1),
                                  ylab = expression(r[xx](theta)), xlab = expression(theta),
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                } else {
                    return(xyplot(rxx~Theta, plt, type='l', main = main, ylim=c(-0.1, 1.1),
                                  xlab = expression(theta), ylab=expression(r[xx](theta)),
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                }
            } else if(type == 'SE'){
                if(is.null(main))
                    main <- 'Test Standard Errors'
                if(MI > 0){
                    return(xyplot(SE ~ Theta, data=plt,
                                  upper=plt$CISEupper, lower=plt$CISElower,
                                  panel = function(x, y, lower, upper, ...){
                                      panel.polygon(c(x, rev(x)), c(upper, rev(lower)),
                                                    col="#E6E6E6", border = FALSE, ...)
                                      panel.xyplot(x, y, type='l', lty=1,...)
                                  },
                                  main = main, ylim=c(min(plt$CISElower), max(plt$CISEupper)),
                                  ylab = expression(I(theta)), xlab = expression(theta),
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                } else {
                    return(xyplot(SE~Theta, plt, type='l', main = main,
                           xlab = expression(theta), ylab=expression(SE(theta)),
                           par.strip.text=par.strip.text, par.settings=par.settings, ...))
                }
            } else if(type == 'infoSE'){
                if(is.null(main))
                    main <- 'Test Information and Standard Errors'
                par.settings <- c(par.settings,
                                  lattice::simpleTheme(col = c("#0080ff",'red'), lty = 1:2))
                obj1 <- xyplot(info~Theta, plt, type='l', main = main,
                               xlab = expression(theta), ylab=expression(I(theta)),
                               par.strip.text=par.strip.text, par.settings=par.settings)
                obj2 <- xyplot(SE~Theta, plt, type='l', ylab=expression(SE(theta)),
                               par.strip.text=par.strip.text, par.settings=par.settings)
                if(requireNamespace("latticeExtra", quietly = TRUE)){
                    return(doubleYScale_mirt(obj1, obj2, add.ylab2 = add.ylab2, ...))
                } else {
                    stop('latticeExtra package is not available. Please install.', call.=FALSE)
                }
            } else if(type == 'trace'){
                if(is.null(main))
                    main <- 'Item Probability Functions'
                if(any(which.items %in% cont.items)){
                    if(all(which.items %in% cont.items))
                        stop(paste0('Trace lines are not defined for crm items; ',
                                    'use type = \'itemscore\' for their expected responses'),
                             call.=FALSE)
                    message('crm items have no trace lines and are not plotted; ',
                            'use type = \'itemscore\' for their expected responses')
                    which.items <- setdiff(which.items, cont.items)
                }
                P <- vector('list', length(which.items))
                names(P) <- colnames(x@Data$data)[which.items]
                ind <- 1L
                alltwocats <- all(extract.mirt(x, 'K')[which.items] == 2L)
                for(i in which.items){
                    ei <- extract.item(x, i)
                    ThetaFullstar <- ThetaFull
                    if(ei@nfixedeffects > 0)
                        ThetaFullstar <- cbind(ei@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], ThetaFull)
                    tmp <- probtrace(ei, ThetaFullstar)
                    if(ncol(tmp) == 2L && (facet_items || (!facet_items && alltwocats)) && drop2)
                        tmp <- tmp[,2, drop=FALSE]
                    tmp2 <- data.frame(P=as.numeric(tmp), cat=gl(ncol(tmp), k=nrow(Theta),
                                                           labels=paste0('P', seq_len(ncol(tmp)))))
                    P[[ind]] <- tmp2
                    ind <- ind + 1L
                }
                nrs <- sapply(P, nrow)
                Pstack <- do.call(rbind, P)
                names <- c()
                for(i in seq_len(length(nrs)))
                    names <- c(names, rep(names(P)[i], nrs[i]))
                plotobj <- data.frame(Pstack, item=names, Theta=Theta)
                plotobj$item <- factor(plotobj$item, levels = colnames(x@Data$data)[which.items])
                if(facet_items){
                    return(xyplot(P ~ Theta|item, plotobj, ylim = c(-0.1,1.1), groups = cat,
                                  xlab = expression(theta), ylab = expression(P(theta)),
                                  auto.key = auto.key, type = 'l', main = main,
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                } else {
                    return(xyplot(P ~ Theta|cat, plotobj, groups=plotobj$item, ylim = c(-0.1,1.1),
                                  xlab = expression(theta), ylab = expression(P(theta)),
                                  auto.key = auto.key, type = 'l', main = main,
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                }
            } else if(type == 'itemscore'){
                if(is.null(main))
                    main <- 'Expected Item Score'
                S <- vector('list', length(which.items))
                names(S) <- colnames(x@Data$data)[which.items]
                ind <- 1L
                for(i in which.items){
                    ei <- extract.item(x, i)
                    ThetaFullstar <- ThetaFull
                    if(ei@nfixedeffects > 0)
                        ThetaFullstar <- cbind(ei@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], ThetaFull)
                    S[[ind]] <- expected.item(ei, ThetaFullstar, mins[i])
                    ind <- ind + 1L
                }
                Sstack <- do.call(c, S)
                names <- rep(names(S), each = nrow(ThetaFull))
                plotobj <- data.frame(S=Sstack, item=names, Theta=Theta)
                plotobj$item <- factor(plotobj$item, levels = colnames(x@Data$data)[which.items])
                if(facet_items){
                    return(xyplot(S ~ Theta|item, plotobj, ylim=c(min(mins)-ybump, max(maxs)+ybump),
                                  xlab = expression(theta), ylab = expression(S(theta)),
                                  auto.key = auto.key, type = 'l', main = main,
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                } else {
                    return(xyplot(S ~ Theta, plotobj, groups=plotobj$item, ylim=c(min(mins)-.1, max(maxs)+.1),
                                  xlab = expression(theta), ylab = expression(S(theta)),
                                  auto.key = auto.key, type = 'l', main = main,
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                }
            } else if(type == 'infotrace'){
                if(is.null(main))
                    main <- 'Item Information'
                I <- matrix(NA, nrow(Theta), J)
                for(i in which.items){
                    ei <- extract.item(x, i)
                    ThetaFullstar <- ThetaFull
                    if(ei@nfixedeffects > 0)
                        ThetaFullstar <- cbind(ei@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], ThetaFull)
                    I[,i] <- iteminfo(ei, ThetaFullstar)
                }
                I <- t(na.omit(t(I)))
                items <- rep(colnames(x@Data$data)[which.items], each=nrow(Theta))
                plotobj <- data.frame(I = as.numeric(I), Theta=Theta, item=items)
                plotobj$item <- factor(plotobj$item, levels = colnames(x@Data$data)[which.items])
                if(facet_items){
                    return(xyplot(I ~ Theta|item, plotobj,
                                  xlab = expression(theta), ylab = expression(I(theta)),
                                  auto.key = auto.key, type = 'l', main = main,
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                } else {
                    return(xyplot(I ~ Theta, plotobj, groups = plotobj$item,
                                  xlab = expression(theta), ylab = expression(I(theta)),
                                  auto.key = auto.key, type = 'l', main = main,
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                }
            } else if(type == 'score'){
                if(is.null(main))
                    main <- if(bundle) "Expected Bundle Score" else "Expected Total Score"
                if(MI > 0){
                    return(xyplot(score ~ Theta, data=plt,
                                  ylim=c(sum(mins)-ybump_full, sum(maxs)+ybump_full),
                                  upper=plt$CIscoreupper, lower=plt$CIscorelower,
                                  panel = function(x, y, lower, upper, ...){
                                      panel.polygon(c(x, rev(x)), c(upper, rev(lower)),
                                                    col="#E6E6E6", border = FALSE, ...)
                                      panel.xyplot(x, y, type='l', lty=1,...)
                                  },
                                  main = main,
                                  ylab = expression(T(theta)), xlab = expression(theta),
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                } else {
                    return(xyplot(score ~ Theta, plt, ylim=c(sum(mins)-ybump_full, sum(maxs)+ybump_full),
                                  xlab = expression(theta), ylab = expression(T(theta)),
                                  type = 'l', main = main,
                                  par.strip.text=par.strip.text, par.settings=par.settings, ...))
                }
            } else if(type == 'empiricalhist'){
                if(!(x@Options$dentype %in% c('EH', 'EHW')))
                    stop('Empirical histogram was not estimated for this object', call.=FALSE)
                if(is.null(main))
                    main <- 'Empirical Histogram'
                Prior <- x@Internals$Prior[[1L]]
                Theta <- x@Model$Theta
                # Prior <- Prior * nrow(x@Data$data)
                cuts <- cut(Theta, floor(npts/2))
                Prior <- do.call(c, lapply(split(Prior, cuts), mean))
                Theta <- do.call(c, lapply(split(Theta, cuts), mean))
                keep1 <- min(which(Prior > ehist.cut))
                keep2 <- max(which(Prior > ehist.cut))
                plt <- data.frame(Theta = Theta, Prior = Prior)
                plt <- plt[keep1:keep2, , drop=FALSE]
                plt <- na.omit(plt)
                return(xyplot(Prior ~ Theta, plt,
                              xlab = expression(theta), ylab = 'Density',
                              type = 'b', main = main,
                              par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'Davidian'){
                if(x@Options$dentype != 'Davidian')
                   stop('Davidian curve was not estimated for this object', call.=FALSE)
                if(is.null(main))
                    main <- 'Davidian Curve'
                Prior <- x@Internals$Prior[[1L]]
                Theta <- x@Model$Theta
                # Prior <- Prior * nrow(x@Data$data)
                plt <- data.frame(Theta = Theta, Prior = Prior)
                return(xyplot(Prior ~ Theta, plt,
                              xlab = expression(theta), ylab = 'Density',
                              type = 'b', main = main,
                              par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'posteriorTheta'){
                if(is.null(main))
                    main <- 'Posterior Distribution of Latent Trait'
                plt <- extract.mirt(x, 'thetaPosterior')[[1]]
                return(xyplot(posterior ~ Theta, plt,
                              xlab = expression(theta), ylab = 'Density',
                              type = 'b', main = main,
                              par.strip.text=par.strip.text, par.settings=par.settings, ...))
            } else if(type == 'gen.difficulty'){
                diffs <- gen.difficulty(x, type=gen.diff_type)
                plt <- data.frame(items=factor(names(diffs), levels=names(diffs)), diffs)
                return(xyplot(diffs ~ items, plt,
                              xlab = 'Items', ylab = 'Generalized difficulty',
                              type = 'b', main = 'Item by Generalized Difficulty',
                              par.strip.text=par.strip.text, par.settings=par.settings,
                              scales=list(x=list(rot=90)), ...))
            } else {
                stop('plot not supported for unidimensional models', call.=FALSE)
            }
        }
    }
)

# Function that converts the complete parameter vector of an item to the traditional IRT
# parameterization, for the item types that are not handled within mirt2traditional()
traditional_transform <- function(x, nfact){
    cls <- class(x)
    ncat <- x@ncat
    sfx <- if(nfact == 1L) '' else seq_len(nfact)
    # difficulties of the partially compensatory models are only defined for non-zero slopes
    diffs <- function(d, a) ifelse(a == 0, 0, -d / a)
    switch(cls,
           # b is the location where the boundary curves equal .5
           ull = function(par)
               setNames(c(par[1L], exp(-par[-1L] / par[1L])), c('a', paste0('b', seq_len(ncat - 1L)))),
           ideal = if(nfact == 1L) function(par) c(a=par[[1L]], b=-par[[2L]] / par[[1L]]),
           # same form as the graded response model
           grsmIRT = function(par)
               setNames(c(par[1L], -(par[2L:ncat] + par[ncat + 1L])), c('a', paste0('b', seq_len(ncat - 1L)))),
           partcomp = function(par){
               a <- par[seq_len(nfact)]
               setNames(c(a, diffs(par[nfact + seq_len(nfact)], a), plogis(par[2L * nfact + 1L:2L])),
                        c(paste0('a', sfx), paste0('b', sfx), 'g', 'u'))
           },
           PCgraded = function(par){
               a <- par[seq_len(nfact)]
               d <- matrix(par[-seq_len(nfact)], ncat - 1L, nfact)
               d <- apply(d, 2L, function(x) x[1L] - c(0, cumsum(exp(x[-1L]))))
               b <- diffs(d, matrix(a, ncat - 1L, nfact, byrow=TRUE))
               setNames(c(a, b), c(paste0('a', sfx),
                                   as.vector(outer(paste0('b', seq_len(ncat - 1L)),
                                                   if(nfact == 1L) '' else paste0('_', sfx), paste0))))
           })
}

# row names for anova(); models can be given as calls, which are shortened
anova_names <- function(expr, width = 60L){
    ret <- paste(trimws(deparse(expr)), collapse=' ')
    if(nchar(ret) > width) ret <- paste0(substr(ret, 1L, width - 3L), '...')
    ret
}

mirt2traditional <- function(x, vcov, nfact){
    xorg <- x
    cls <- class(x)
    if(cls == 'crm'){
        # already in Wang and Zeng's (1998) IRT parameterization
        nms <- c(x@parnames[seq_len(x@nfixedeffects)], 'a', 'b', 'alpha')
        names(x@par) <- names(x@est) <- x@parnames <- nms
        if(!valid_vcov(vcov)) x@SEpar <- numeric()
        return(x)
    }
    transform <- traditional_transform(x, nfact=nfact)
    if(!is.null(transform)){
        if(x@nfixedeffects > 0L) return(x)
        opar <- x@par
        par <- transform(opar)
        x@SEpar <- if(valid_vcov(vcov) && all(is.finite(par))){
            jac <- t(sapply(seq_along(par), function(k)
                numerical_deriv(opar, function(p) transform(p)[[k]])))
            V <- subset_vcov(xorg, vcov)
            se <- sqrt(diag(jac %*% V %*% t(jac)))
            ifelse(se > 0, se, NA)
        } else numeric()
        x@par <- par
        x@est <- setNames(rep(TRUE, length(par)), names(par))
        x@parnames <- names(par)
        return(x)
    }
    opar <- par <- x@par
    which.a <- which(x@par[1L:nfact] != 0)
    if(length(which.a) != 1L) return(x)
    a.nms <- if(nfact == 1L) 'a' else paste0('a', 1L:nfact)
    if(cls != 'GroupPars')
        ncat <- x@ncat
    if(cls == 'dich'){
        fns <- vector('list', nfact + 3L)
        fns[[nfact+1L]] <- function(par, index, opar) -par[2]/par[1]
        fns[[nfact+2L]] <- function(par, index, opar) plogis(par)
        fns[[nfact+3L]] <- function(par, index, opar) plogis(par)
        delta_index <- c(as.list(rep(NA, nfact)),
                         list(c(which.a, nfact + 1L),
                              nfact + 2L, nfact+3L))
        par[nfact + 1L] <- -par[nfact + 1L]/par[which.a]
        par[nfact + 2L] <- plogis(par[nfact + 2L])
        par[nfact + 3L] <- plogis(par[nfact + 3L])
        names(par) <- c(a.nms, 'b', 'g', 'u')
        index <- delta_index
    } else if(cls %in% c('btm', 'ibm')){
        fns <- vector('list', nfact + 1L)
        fns[[nfact+1L]] <- function(par, index, opar) -par[2]/par[1]
        delta_index <- c(as.list(rep(NA, nfact)), list(c(which.a, nfact + 1L)))
        par[nfact + 1L] <- -par[nfact + 1L]/par[which.a]
        names(par) <- c(a.nms, 'b')
        index <- delta_index
    } else if(cls %in% c('poisson', 'negbin', 'cmp')){
        fns <- vector('list', length(par))
        fns[[nfact+1L]] <- function(par, index, opar) -par[2]/par[1]
        delta_index <- c(as.list(rep(NA, nfact)), list(c(which.a, nfact + 1L)))
        par[nfact + 1L] <- -par[nfact + 1L]/par[which.a]
        if(cls == 'cmp'){
            fns[[nfact+2L]] <- function(par, index, opar) exp(par)
            delta_index <- c(delta_index, list(nfact + 2L))
            par[nfact + 2L] <- exp(par[nfact + 2L])
        }
        names(par) <- c(a.nms, 'b', if(cls == 'negbin') 'alpha' else if(cls == 'cmp') 'nu')
        index <- delta_index
    } else if(cls == 'fivePL'){
        fns <- vector('list', nfact + 4L)
        fns[[nfact+1L]] <- function(par, index, opar) -opar[2]/par[1]
        fns[[nfact+2L]] <- function(par, index, opar) plogis(par)
        fns[[nfact+3L]] <- function(par, index, opar) plogis(par)
        fns[[nfact+4L]] <- function(par, index, opar) exp(par)
        delta_index <- c(as.list(rep(NA, nfact)),
                         list(c(which.a, nfact + 1L),
                              nfact + 2L, nfact+3L, nfact+4L))
        par[nfact + 1L] <- -par[nfact + 1L]/par[which.a]
        par[nfact + 2L] <- plogis(par[nfact + 2L])
        par[nfact + 3L] <- plogis(par[nfact + 3L])
        par[nfact + 4L] <- exp(par[nfact + 4L])
        names(par) <- c(a.nms, 'b', 'g', 'u', 'S')
        index <- delta_index
    } else if(cls == 'graded'){
        fns <- vector('list', ncat + nfact-1L)
        for(i in 2L:ncat - 1L)
            fns[[i + nfact]] <- function(par, index, opar) -par[2]/par[1]
        delta_index <- vector('list', ncat + nfact - 1L)
        for(i in 1:nfact)
            delta_index[[i]] <- NA
        for(i in 2:ncat-1L){
            par[i+nfact] <- -par[i+nfact]/par[which.a]
            delta_index[[i+nfact]] <- c(which.a, i+nfact)
        }
        names(par) <- c(a.nms, paste0('b', 2:ncat-1L))
        index <- delta_index
    } else if(cls %in% c('sequential', 'gsequential')){
        # b_k = -d_k / a_k, where a_k is the slope of step k (common for 'sequential')
        nb <- ncat - 1L
        nslope <- length(par) - nb
        fns <- vector('list', length(par))
        delta_index <- as.list(rep(NA, length(par)))
        for(k in seq_len(nb)){
            apos <- if(cls == 'gsequential') (k - 1L) * nfact + which.a else which.a
            fns[[nslope + k]] <- function(par, index, opar) -par[2]/par[1]
            delta_index[[nslope + k]] <- c(apos, nslope + k)
            par[nslope + k] <- -opar[nslope + k]/opar[apos]
        }
        names(par) <- c(if(cls == 'gsequential') x@parnames[seq_len(nslope)] else a.nms,
                        paste0('b', seq_len(nb)))
        index <- delta_index
    } else if(cls == 'gpcm'){
        fns <- vector('list', ncat+nfact)
        for(i in 2L:ncat-1L){
            fns[[i+nfact]] <- function(par, index, opar){
                opar[index] <- par
                par <- opar
                ds <- par[(nfact+1):length(par)]/par[which.a]
                ds <- ds[-seq_len(ncat)]
                newd <- numeric(length(ds)-1L)
                for(i in 2:length(ds))
                    newd[i-1L] <- -(ds[i] - ds[i-1L])
                ret <- c(par[1:nfact], 1:ncat-1, newd)
                ret <- ret[index[2]]
                ret
            }
        }
        delta_index <- vector('list', ncat+nfact-1L)
        for(i in 1:nfact)
            delta_index[[i]] <- NA
        ds <- par[(nfact+1):length(par)]/par[which.a]
        ds <- ds[-seq_len(ncat)]
        newd <- numeric(length(ds)-1L)
        for(i in 2:length(ds))
            newd[i-1L] <- -(ds[i] - ds[i-1L])
        tmp <- rbind(1:(ncat-1), 2:ncat)
        for(i in 2:length(ds)){
            newd[i-1L] <- -(ds[i] - ds[i-1L])
            delta_index[[i+nfact-1L]] <- c(which.a, tmp[,i-1L] + ncat + nfact)
        }
        par <- c(x@par[1:nfact], newd)
        names(par) <- c(a.nms, paste0('b', 1:length(newd)))
        x@est <- x@est[c(1:nfact, (ncat+nfact+2L):length(x@est))]
        index <- delta_index
    } else if(cls == 'nominal'){
        fns <- vector('list', ncat*2)
        for(i in 1:ncat){
            fns[[i]] <- function(par, index, opar){
                as <- par[-1] * par[1]
                as <- as - mean(as)
                as[index]
            }
            fns[[i+ncat]] <- function(par, index, opar){
                ds <- par - mean(par)
                ds[index]
            }
        }
        delta_index <- vector('list', ncat*2)
        for(i in 1L:(ncat)) delta_index[[i]] <- 1L:(ncat+1L)
        for(i in (ncat+1L):(ncat*2)) delta_index[[i]] <- (ncat+2L):length(par)
        as <- par[2:(ncat+1)] * par[1]
        as <- as - mean(as)
        ds <- par[(ncat+2):length(par)]
        ds <- ds - mean(ds)
        par <- c(as, ds)
        names(par) <- c(paste0('a', 1:ncat), paste0('c', 1:ncat))
        x@est <- rep(TRUE, ncat*2)
        x@SEpar <- rep(as.numeric(NA), ncat*2)
        index <- as.list(c(1:ncat, 1:ncat)) ## this differs as everything changes
    } else if(cls == 'mcm'){
        # Thissen and Steinberg (1984) parameterization: contrasts a_h and c_h (h = 0 is DK)
        # that sum to zero, and DK guessing proportions d_k
        K <- ncat
        fns <- vector('list', 3L*K + 2L)
        for(i in 1L:(K+1L)){
            fns[[i]] <- function(par, index, opar){
                as <- par[-1L] * par[1L]
                as <- as - mean(as)
                as[index]
            }
            fns[[i+K+1L]] <- function(par, index, opar){
                cs <- par - mean(par)
                cs[index]
            }
        }
        for(i in 1L:K){
            fns[[i + 2L*K + 2L]] <- function(par, index, opar){
                ep <- exp(par - max(par))
                ds <- ep / sum(ep)
                ds[index]
            }
        }
        delta_index <- vector('list', 3L*K + 2L)
        for(i in 1L:(K+1L)){
            delta_index[[i]] <- c(which.a, nfact + 1L:(K+1L))
            delta_index[[i+K+1L]] <- nfact + K + 1L + 1L:(K+1L)
        }
        for(i in 1L:K) delta_index[[i + 2L*K + 2L]] <- nfact + 2L*K + 2L + 1L:K
        as <- par[nfact + 1L:(K+1L)] * par[which.a]
        as <- as - mean(as)
        cs <- par[nfact + K + 1L + 1L:(K+1L)]
        cs <- cs - mean(cs)
        ts <- par[nfact + 2L*K + 2L + 1L:K]
        ds <- exp(ts - max(ts))
        ds <- ds / sum(ds)
        par <- c(as, cs, ds)
        names(par) <- c(paste0('a', 0L:K), paste0('c', 0L:K), paste0('d', 1L:K))
        x@est <- rep(TRUE, length(par))
        x@SEpar <- rep(as.numeric(NA), length(par))
        index <- as.list(c(1L:(K+1L), 1L:(K+1L), 1L:K))
    } else if(cls == 'nestlogit'){
        if(nfact > 1L) return(x)
        fns <- vector('list', (ncat-1)*2 + 4)
        fns[[2]] <- function(par, index, opar) -opar[2L]/opar[1L]
        fns[[3]] <- function(par, index, opar) plogis(par)
        fns[[4]] <- function(par, index, opar) plogis(par)
        for(i in 1:(ncat-1) + 4){
            fns[[i]] <- function(par, index, opar){
                as <- par - mean(par)
                as[index]
            }
            fns[[i+ncat-1]] <- function(par, index, opar){
                ds <- par - mean(par)
                ds[index]
            }
        }

        delta_index <- vector('list', (ncat-1)*2)
        for(i in 1L:(ncat-1)) delta_index[[i]] <- 1L:(ncat-1) + 4
        for(i in ncat:((ncat-1)*2)) delta_index[[i]] <- 1L:(ncat-1) + 4 + ncat - 1L
        delta_index <- c(list(NA, 1L:2L, 3L, 4L), delta_index)
        par1 <- par[1:4]
        par1[2] <- -par1[2]/par1[1]
        par1[3] <- plogis(par1[3])
        par1[4] <- plogis(par1[4])
        names(par1) <- c(a.nms, 'b', 'g', 'u')
        par2 <- par[5:length(par)]
        as <- par2[1:(ncat-1)]
        as <- as - mean(as)
        ds <- par2[-c(1:(ncat-1))]
        ds <- ds - mean(ds)
        names(as) <- paste0('a', 1:(ncat-1))
        names(ds) <- paste0('c', 1:(ncat-1))
        par <- c(par1, as, ds)
        x@est <- c(x@est[1:4], rep(TRUE, (ncat-1)*2))
        x@SEpar <- c(x@SEpar[1], as.numeric(rep(NA, (ncat-1)*2 + 3)))
        index <- delta_index
        index[1:(ncat-1) + 4] <- 1:(ncat-1)
        index[1:(ncat-1) + 4 + (ncat-1)] <- 1:(ncat-1)
    } else if(cls == 'Luo2001'){
        fns <- vector('list', nfact + ncat)
        fns[[nfact+1L]] <- function(par, index, opar) -par[2]/par[1]
        for(i in 1:(ncat-1))
            fns[[nfact + 1L + i]] <- function(par, index, opar) exp(par)
        delta_index <- c(as.list(rep(NA, nfact)),
                         list(c(which.a, nfact + 1L)),
                         as.list((nfact + 2L):length(par)))
        par[nfact + 1L] <- -par[nfact + 1L]/par[which.a]
        par[(nfact + 2L):length(par)] <- exp(par[(nfact + 2L):length(par)])
        names(par) <- c(a.nms, 'b', paste0('rho', 1:(ncat-1)))
        index <- delta_index
    } else return(x) # no other parameterization (e.g., 'CLL', 'ggum', 'monopoly', 'spline')
    x@par <- par
    names(x@est) <- names(par)
    x@parnames <- names(x@par)
    if(!valid_vcov(vcov) || !(cls %in% c('dich', 'graded', 'gpcm', 'nominal', 'nestlogit', 'Luo2001', 'mcm',
                                      'btm', 'ibm', 'sequential', 'gsequential',
                                      'poisson', 'negbin', 'cmp'))){
        x@SEpar <- numeric()
    } else {
        vpick <- subset_vcov(xorg, vcov)
        for(i in 1L:length(delta_index)){
            if(!x@est[i]) next
            if(is.na(delta_index[[i]][1L])) next
            svpick <- vpick[delta_index[[i]], delta_index[[i]], drop=FALSE]
            spar <- opar[delta_index[[i]]]
            x@SEpar[i] <- DeltaMethod(fns[[i]], spar, svpick,
                                      index=index[[i]], opar=opar)$se
        }
        if(cls == 'gpcm') x@SEpar <- x@SEpar[1L:length(x@par)]
    }
    x
}

#' Convert traditional IRT parameters to slope-intercept form
#'
#' Converts discrimination and difficulty parameters, such as those reported in
#' textbooks or by other software, to the slopes and intercepts used in \code{mirt}. The model must be
#' unidimensional and in the logistic metric (i.e., with the scaling coefficient D=1). If
#' the conversion is not supported for the type of item then the original parameters are returned.
#'
#' The item types supported in the \code{cls} input, and the order in which their parameters must be
#' given, are:
#'
#' \describe{
#'   \item{Rasch, 2PL, 3PL, 3PLu, 4PL}{
#'     Form must be: (discrimination, difficulty, lower-bound, upper-bound)
#'     }
#'   \item{graded}{
#'     Form must be: (discrimination, difficulty 1, difficulty 2, ..., difficulty k-1)
#'     }
#'   \item{gpcm}{
#'     Form must be: (discrimination, difficulty 1, difficulty 2, ..., difficulty k-1)
#'     }
#'   \item{nominal}{
#'     Form must be: (discrimination 1, discrimination 2, ..., discrimination k,
#'       difficulty 1, difficulty 2, ..., difficulty k)
#'     }
#' }
#'
#' @param x a vector of parameters to transform
#' @param cls the class or itemtype of the supplied model
#' @param ncat the number of categories implied by the IRT model
#'
#' @return a named vector of slope-intercept parameters (if supported)
#' @export
#'
#' @examples
#'
#' # classical 3PL model
#' vec <- c(a=1.5, b=-1, g=.1, u=1)
#' slopeint <- traditional2mirt(vec, '3PL', ncat=2)
#' slopeint
#'
#' # classical graded model (four category)
#' vec <- c(a=1.5, b1=-1, b2=0, b3=1.5)
#' slopeint <- traditional2mirt(vec, 'graded', ncat=4)
#' slopeint
#'
#' # classical generalize partial credit model (four category)
#' vec <- c(a=1.5, b1=-1, b2=0, b3=1.5)
#' slopeint <- traditional2mirt(vec, 'gpcm', ncat=4)
#' slopeint
#'
#' # classical nominal model (4 category)
#' vec <- c(a1=.5, a2 = -1, a3=1, a4=-.5, d1=1, d2=-1, d3=-.5, d4=.5)
#' slopeint <- traditional2mirt(vec, 'nominal', ncat=4)
#' slopeint
#'
#'
traditional2mirt <- function(x, cls, ncat){
    cls <- toInternalItemtype(cls)
    if(cls == 'dich'){
        par <- x
        par[2L] <- -par[2L]*par[1L]
        names(par) <- c('a1', 'd', 'g', 'u')
    } else if(cls == 'graded'){
        par <- x
        for(i in 2L:ncat)
            par[i] <- -par[i]*par[1L]
        names(par) <- c('a1', paste0('d', 1:(length(par)-1)))
    } else if(cls %in% c('gpcm', 'gpcmIRT')){
        if(cls == 'gpcmIRT'){
            x[-c(1, length(x))] <- x[-c(1, length(x))] - x[length(x)]
            x <- x[-length(x)]
        }
        par <- c(x[1L], 0L:(ncat-1L), 0, x[-1L])
        ds <- -par[-c(1:(ncat+1))]*par[1]
        newd <- numeric(length(ds))
        for(i in length(ds):2L)
            newd[i] <- (ds[i] + ds[i-1L])
        for(i in length(newd):3L){
            pick <- if(i %% 2 == 0) seq(2, i, by = 2) else seq(1, i, by = 2)
            newd[i] <- sum(newd[pick])
        }
        par <- c(par[1:(ncat+1)], newd)
        names(par) <- c('a1', paste0('ak', 0:(ncat-1)), paste0('d', 0:(ncat-1)))
    } else if(cls == 'nominal'){
        as <- x[seq_len(length(x)/2)]
        ds <- x[-seq_len(length(x)/2)]
        a1 <- (as[ncat] - as[1L]) / (ncat-1L)
        ak <- 1:ncat - 1
        for(i in 2:(ncat-1))
            ak[i] <- -(as[1L] - as[i]) / a1
        dk <- ak
        for(i in 2:ncat)
            dk[i] <- ds[i] - ds[1L]
        par <- c(a1, ak, dk)
        names(par) <- c('a1', paste0('ak', 0:(ncat-1)), paste0('d', 0:(ncat-1)))
    } else {
        stop('traditional2mirt item class not supported', call.=FALSE)
    }
    par
}

#' Covariance matrix of the parameter estimates
#'
#' Returns the estimated covariance matrix of the freely estimated parameters. The square roots of the
#' diagonal elements are the standard errors. Requires that the model was
#' fitted with \code{SE = TRUE}.
#'
#' @param object an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixedClass}
#'
#' @name vcov-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @export
#' @aliases vcov,SingleGroupClass-method vcov,MixtureClass-method
#' @aliases  vcov,MultipleGroupClass-method vcov,MixedClass-method vcov,DiscreteClass-method
#' @rdname vcov-method
#' @examples
#'
#' \donttest{
#' x <- mirt(Science, 1, SE=TRUE)
#' vcov(x)
#'
#' }
setMethod(
    f = "vcov",
    signature = signature(object = 'SingleGroupClass'),
    definition = function(object){
        extract.mirt(object, 'vcov')
    }
)

#' Extract the log-likelihood
#'
#' Returns the log-likelihood of a fitted model, evaluated at the parameter estimates.
#'
#' @param object an object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixedClass}
#'
#' @name logLik-method
#' @aliases logLik,SingleGroupClass-method logLik,MixtureClass-method
#' @aliases  logLik,MultipleGroupClass-method logLik,MixedClass-method logLik,DiscreteClass-method
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @rdname logLik-method
#' @examples
#'
#' \donttest{
#' x <- mirt(Science, 1)
#' logLik(x)
#'
#' }
setMethod(
    f = "logLik",
    signature = signature(object = 'SingleGroupClass'),
    definition = function(object){
        extract.mirt(object, 'logLik')
    }
)
