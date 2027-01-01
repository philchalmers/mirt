#' Profile-likelihood confidence intervals
#'
#' Computes confidence intervals for the model parameters by finding how far each parameter can move
#' away from its estimate before the model fits significantly worse. Unlike the usual
#' intervals based on standard errors, these do not need to be symmetric around the estimate, and are
#' often more accurate, particularly in smaller samples. However, they take longer to compute.
#'
#' The model is refitted with the settings used to estimate \code{mod} (e.g., \code{quadpts},
#' \code{dentype}, and \code{survey.weights}), which can be replaced using \code{...}.
#'
#' For models with prior distributions on the parameters the intervals are based on the profiled
#' log-posterior instead of the log-likelihood. They then contain the values for which the
#' log-posterior is within \code{qchisq(1-alpha, 1)/2} of its maximum.
#'
#' The output contains the confidence intervals, and indicates whether each limit could be found.
#' Models with equality constraints and multiple-group models are supported. Parameters that are
#' constrained to be equal (e.g., across groups) are listed once. Not available for projective IRT
#' models from \code{\link{pirt}}, as these are not fitted by maximizing the likelihood of the
#' observed data; use the Wald-based intervals from \code{\link{coef-method}} instead.
#' Also not available for models with \code{dentype = 'EH'}, because the mean and variance of the
#' empirical histogram are not fixed, which leaves the limits undefined; use \code{dentype = 'EHW'}
#' instead.
#'
#' @aliases PLCI.mirt
#' @param mod a converged mirt model
#' @param alpha two-tailed alpha critical level (e.g., .05 gives 95 percent confidence intervals)
#' @param parnum a numeric vector indicating which parameters to compute intervals for.
#'   Use \code{\link{mod2values}} to determine parameter numbers. If \code{NULL}, all possible
#'   parameters are used
#' @param inf2val a finite number that replaces any infinite parameter bounds during the search.
#'   Decreasing this too much may not allow a suitable limit to be located. Default is 30
#' @param search_bound logical; first search a grid of values around the estimate to locate where
#'   each limit is? This generally works much better than searching between fixed upper and
#'   lower bounds
#' @param step size of the steps used when \code{search_bound} is \code{TRUE}.
#'   Smaller values search in finer detail. The value is adjusted when the
#'   parameter has upper/lower bounds (see \code{\link{mod2values}})
#' @param lower logical; search for the lower CI?
#' @param upper logical; search for the upper CI?
#' @param NealeMiller logical; use the Neale and Miller (1997) approximation? Default is \code{FALSE}
#' @param verbose logical; include additional information in the console?
#' @param ... additional arguments to pass to the estimation functions
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @keywords profiled likelihood
#' @export PLCI.mirt
#' @seealso
#' \code{\link{boot.mirt}}
#'
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Chalmers, R. P., Pek, J., & Liu, Y. (2017). Profile-likelihood Confidence
#' Intervals in Item Response Theory Models. \emph{Multivariate Behavioral Research, 52}, 533-550.
#' \doi{10.1080/00273171.2017.1329082}
#'
#' Neale, M. C. & Miller, M. B. (1997). The use of likelihood-based confidence intervals in genetic
#' models. \emph{Behavior Genetics, 27}, 113-120.
#'
#' @examples
#'
#' \donttest{
#' if(interactive()) mirtCluster() #use all available cores to estimate CI's in parallel
#' dat <- expand.table(LSAT7)
#' mod <- mirt(dat, 1)
#'
#' result <- PLCI.mirt(mod)
#' result
#'
#' }
#'
#' \dontrun{
#' mod2 <- mirt(Science, 1)
#' result2 <- PLCI.mirt(mod2)
#' result2
#'
#' # only estimate CI's slopes
#' sv <- m2v(mod2)
#' parnum <- sv$parnum[sv$parname == 'a1']
#' result3 <- PLCI.mirt(mod2, parnum)
#' result3
#'
#' # multiple-group model: latent mean and variance in the second group
#' group <- rep(c('G1', 'G2'), length.out = nrow(Science))
#' mod3 <- multipleGroup(Science, 1, group = group,
#'                       invariance = c('slopes', 'intercepts', 'free_means', 'free_var'))
#' sv <- mod2values(mod3)
#' PLCI.mirt(mod3, parnum = sv$parnum[sv$group == 'G2' & sv$item == 'GROUP'])
#'
#' }
PLCI.mirt <- function(mod, parnum = NULL, alpha = .05,
                      search_bound = TRUE, step = .5,
                      lower = TRUE, upper = TRUE, inf2val = 30,
                      NealeMiller = FALSE, verbose = interactive(), ...){

    #silently accepts print_debug = TRUE for printing the minimization criteria

    f.min <- function(value, which, sv, get.LL, asigns, EMargs, constrain, path,
                      print_debug = FALSE){
        sv$value <- path_values(path, value=value, sv=sv)
        sv$est[which] <- FALSE
        sv$value[which] <- value
        if(length(constrain)){
            for(i in length(constrain):1L){
                if(which %in% constrain[[i]]){
                    sv$est[constrain[[i]]] <- FALSE
                    sv$value[constrain[[i]]] <- value
                    constrain[[i]] <- NULL
                }
            }
        }
        for(i in rev(seq_along(EMargs$nconstrain))){
            con <- EMargs$nconstrain[[i]]
            if(which %in% con){
                sv$est[con] <- FALSE
                sv$value[con] <- -value
                sv$value[which] <- value
                EMargs$nconstrain[[i]] <- NULL
            }
        }
        if(sv$class[which] == 'graded'){
            if(!(sv$parname[which] %in% paste0('a', 1L:30L))){
                itemname <- sv$item[which]
                itemnum <- sv$parnum[which]
                itemsv <- sv[sv$group == sv$group[which] & sv$item == itemname &
                                 !(sv$parname %in% paste0('a', 1L:30L)), ]
                ds <- dsnew <- itemsv$value
                srtds <- sort(ds, decreasing = TRUE)
                if(!all(ds == srtds)){
                    est <- itemsv$est
                    if(est[1]) dsnew[1L] <- max(ds) + 1
                    if(est[length(est)]) dsnew[length(est)] <- min(ds) - 1
                    seqd <- seq(from=dsnew[1L], to=dsnew[length(est)], length.out = length(ds))
                    ds[est] <- seqd[est]
                    sv$value[itemsv$parnum] <- ds
                }
            }
        }
        fit <- EM_refit(EMargs, sv=sv, constrain=constrain)
        # the likelihood is flat in the logit of g and u near 0 and 1, so asymptotes that start there
        # do not move. Try again from interior values, and keep the better fit
        at_bound <- sv$est & ((sv$parname == 'g' & fit$value < .01) |
                                  (sv$parname == 'u' & fit$value > .99))
        if(any(at_bound)){
            sv$value <- fit$value
            sv$value[at_bound] <- ifelse(sv$parname[at_bound] == 'g', .1, .9)
            fit2 <- try(EM_refit(EMargs, sv=sv, constrain=constrain), silent=TRUE)
            if(!is(fit2, 'try-error') && isTRUE(fit2$LL > fit$LL)) fit <- fit2
        }
        as <- fit$value[sv$parname %in% paste0('a', 1L:30L)]
        if(sum(asigns * sign(as)) < 0L) return(-1e10)
        path$x <- c(path$x, value)
        path$values <- cbind(path$values, fit$value)
        ret <- fit$LL - get.LL
        if(print_debug) cat('parnum = ', which, '; value = ', round(value, 3),
                            '; min = ', round(ret, 3), '\n')
        ret
    }

    # starting values for the other parameters: linear prediction from the two closest models
    # already fitted along the profile, or the values from mod if none of these are nearby
    path_values <- function(path, value, sv){
        pick <- order(abs(path$x - value))
        pick <- pick[abs(path$x[pick] - value) <= 1]
        if(!length(pick)) return(sv$value)
        ret <- path$values[ , pick[1L]]
        if(length(pick) > 1L && path$x[pick[1L]] != path$x[pick[2L]]){
            slope <- (ret - path$values[ , pick[2L]]) / (path$x[pick[1L]] - path$x[pick[2L]])
            pred <- ret + slope * (value - path$x[pick[1L]])
            ok <- sv$est & is.finite(pred) & pred > sv$lbound & pred < sv$ubound
            ret[ok] <- pred[ok]
        }
        ret
    }

    LLpar <- function(X, parnums, constrain, direction, sv, get.LL, asigns, EMargs, inf2val,
                      maxLL, search_bound, step, NealeMiller, ...){
        parnum <- parnums[X]
        TOL <- .001
        lower <- ifelse(sv$lbound[parnum] == -Inf, -inf2val, sv$lbound[parnum])
        upper <- ifelse(sv$ubound[parnum] == Inf, inf2val, sv$ubound[parnum])
        mid <- sv$value[parnum]
        if(closeEnough(lower, -1e-2, 1e-2) && closeEnough(upper, 1 + -1e-2, 1 + 1e-2))
            step <- step/10
        if(closeEnough(lower, -1e-2, 1e-2) && upper > 10L) step <- step/3
        conv <- TRUE
        path <- new.env()
        reset <- function(){
            path$x <- mid
            path$values <- matrix(sv$value)
        }
        reset()
        fn <- function(value){
            fit <- function() f.min(value, which=parnum, sv=sv, get.LL=get.LL, asigns=asigns,
                                    EMargs=EMargs, constrain=constrain, path=path, ...)
            ret <- try(fit(), silent=TRUE)
            if(is(ret, 'try-error')){ # use the starting values from mod
                reset()
                ret <- try(fit(), silent=TRUE)
            }
            # values that are not permitted (e.g., correlations above 1) are outside of the interval
            if(is(ret, 'try-error')) -1e10 else ret
        }
        # search from the estimate to the limit, where fn() changes from positive to negative
        sgn <- if(direction[X] == 'lower') -1 else 1
        bound <- if(direction[X] == 'lower') lower else upper
        inside <- mid
        f.inside <- maxLL - get.LL
        f.bound <- NULL
        possible_bound <- TRUE
        if(search_bound){
            for(g in mid + sgn * cumsum(rep(step, floor(abs(upper/step))))){
                Xval <- fn(g)
                if(Xval < 0){
                    bound <- g
                    f.bound <- Xval
                    break
                }
                inside <- g
                f.inside <- Xval
            }
            possible_bound <- !is.null(f.bound)
        }
        opt <- if(!possible_bound){
            NULL
        } else if(NealeMiller){
            tmp <- try(optimize(function(value) fn(value)^2 - sgn * value,
                                sort(c(mid, bound)), tol = TOL), silent = TRUE)
            if(!is(tmp, 'try-error')) list(root=tmp$minimum, f.root=TOL/10)
        } else {
            tmp <- try({
                if(is.null(f.bound)) f.bound <- fn(bound)
                ord <- order(c(inside, bound))
                f <- c(f.inside, f.bound)[ord]
                uniroot(fn, c(inside, bound)[ord], f.lower=f[1L], f.upper=f[2L], tol = TOL/10)
            }, silent = TRUE)
            if(!is(tmp, 'try-error')) tmp
        }
        if(is.null(opt)) opt <- list(root = bound, f.root=1e10)
        if(abs(opt$f.root) > TOL) conv <- FALSE
        c(CI=opt$root, conv=conv)
    }

    stop_if_pirt('Profiled-likelihood confidence intervals are', list(mod),
                 instead = 'the Wald-based intervals from coef()')
    MULTIPLE <- is(mod, 'MultipleGroupClass')
    if(!MULTIPLE && !is(mod, 'SingleGroupClass'))
        stop('Only models from mirt(), bfactor(), and multipleGroup() are supported', call.=FALSE)
    stopifnot(extract.mirt(mod, 'converged'))
    if(.hasSlot(mod@Model$lrPars, 'beta'))
        stop('Latent regression models not yet supported', call.=FALSE)
    stopifnot(lower | upper)
    dat <- extract.mirt(mod, 'data')
    model <- mod@Model$model
    sv <- mod2values(mod)
    itemtype <- extract.mirt(mod, 'itemtype')
    # reuse the original estimation settings (dentype, quadpts, weights, ...), letting
    # arguments supplied in ... take precedence
    settings <- refit_dots(refit_settings(mod), list(...), drop='itemtype')
    # moving or rescaling the histogram together with the item parameters gives the same likelihood,
    # so the profile is flat and the limits are not defined
    if(isTRUE(settings$dentype %in% c('EH', 'empiricalhist')))
        stop('Profiled-likelihood confidence intervals are not defined for dentype = \'EH\', because ',
             'the mean and variance of the empirical histogram are not fixed. ',
             'Please fit the model with dentype = \'EHW\' instead', call.=FALSE)
    settings$technical <- refit_technical(mod, as.list(settings$technical))
    settings$technical[c('message', 'warn', 'parallel', 'omp')] <- FALSE
    settings$technical$PLCI <- TRUE
    settings$verbose <- settings$calcNull <- FALSE
    constraints <- extract.mirt(mod, 'constrain')
    # the data and model are only organized once, and then reused by EM_refit()
    EMargs <- do.call(if(MULTIPLE) mirt::multipleGroup else mirt::mirt,
                      c(list(data=dat, model=model, itemtype=itemtype, pars=sv,
                             constrain=constraints, Return_EMargs=TRUE),
                        if(MULTIPLE) list(group=extract.mirt(mod, 'group')),
                        settings[names(settings) != 'print_debug']))
    as <- sv$value[sv$parname %in% paste0('a', 1L:30L)]
    asigns <- sign(as)
    if(!is.null(parnum)){
        tmp <- sv$parnum %in% parnum
        parnums <- sv$parnum[tmp]
    } else {
        parnums <- sv$parnum[sv$est]
    }
    # EM_refit() returns the log-posterior when there are priors, so use the same criterion for mod
    # (refitted because the density of the HYPER parameters is not included in the logPrior of mod)
    LL <- mod@Fit$logLik
    if(mod@Fit$logPrior != 0 || !is.null(EMargs$list$hyper))
        LL <- EM_refit(EMargs, sv=sv, constrain=constraints)$LL
    get.LL <- LL - qchisq(1-alpha, 1)/2
    if(length(constraints)){
        for(i in seq_len(length(constraints))){
            match <- which(parnums %in% constraints[[i]])
            if(length(match) > 1L){
                match <- match[-1L]
                parnums <- parnums[-match]
            }
        }
    }
    direction <- rep(c('lower', 'upper'), length.out = length(parnums)*2)
    if(!lower) direction <- direction[-seq(1L, length(direction), by=2)]
    if(!upper) direction <- direction[-seq(2L, length(direction), by=2)]
    parnumsold <- parnums
    if(lower && upper)
        parnums <- rep(parnums, each = 2)
    X <- 1L:length(parnums)
    result <- mySapply(X=X, FUN=LLpar, progress=verbose, parnums=parnums, asigns=asigns,
                       constrain=constraints, sv=sv, get.LL=get.LL, EMargs=EMargs,
                       inf2val=inf2val, maxLL=LL, direction=direction,
                       search_bound=search_bound, step=step, NealeMiller=NealeMiller,
                       print_debug=isTRUE(settings$print_debug))
    lowerCIs <- lowerconv <- upperCIs <- upperconv <- NA
    if(lower){
        lowerCIs <- result[direction == 'lower', 'CI']
        lowerconv <- as.logical(result[direction == 'lower', 'conv'])
    }
    if(upper){
        upperCIs <- result[direction == 'upper', 'CI']
        upperconv <- as.logical(result[direction == 'upper', 'conv'])
    }
    result <- data.frame(lower=lowerCIs, upper=upperCIs, lower_conv=lowerconv,
                         upper_conv=upperconv)
    colnames(result) <- c(paste0('lower_', alpha/2*100), paste0('upper_', (1-alpha/2)*100),
                                 'lower_conv', 'upper_conv')
    ret <- data.frame(group=sv$group[parnumsold], Item=sv$item[parnumsold], class=sv$class[parnumsold], parname=sv$parname[parnumsold],
                      parnum=parnumsold, value=sv$value[parnumsold], result, row.names=NULL)
    if(!MULTIPLE) ret$group <- NULL
    if(!lower) ret <- ret[,!grepl('lower', colnames(ret)), drop=FALSE]
    if(!upper) ret <- ret[,!grepl('upper', colnames(ret)), drop=FALSE]
    ret
}

# Refit a model with the EM algorithm after changing the starting values or
# estimated parameters (sv, in the form of mod2values()) and equality constraints. EMargs is from
# mirt(..., Return_EMargs = TRUE), which avoids organizing the data and model on repeated calls.
# Returns the log-likelihood (plus log-prior) and the parameter estimates in the order of sv
EM_refit <- function(EMargs, sv, constrain){
    logits <- sv$parname %in% c('g', 'u')
    value <- sv$value
    value[logits] <- logit(value[logits])
    for(g in seq_along(EMargs$pars)){
        pars <- EMargs$pars[[g]]
        for(i in seq_along(pars)){
            pick <- match(pars[[i]]@parnum, sv$parnum)
            pars[[i]]@par[] <- value[pick]
            pars[[i]]@est[] <- sv$est[pick]
            if(is(pars[[i]], 'graded') && any(diff(ExtractZetas(pars[[i]])) >= 0))
                stop('Graded model intercepts are not in descending order', call.=FALSE)
        }
        EMargs$pars[[g]] <- pars
    }
    constrain <- signed_constrain(constrain, EMargs$nconstrain)
    EMargs$constrain <- EMargs$list$constrain <- constrain
    EMargs$Ls <- makeLmats(EMargs$pars, constrain, nconstrain=EMargs$nconstrain)
    fit <- do.call(EM.group, EMargs)
    LL <- fit$logPrior
    for(g in seq_along(fit$rlist)){
        freq <- if(EMargs$list$full) EMargs$Data$sw[[g]] else EMargs$Data$Freq[[g]]
        pick <- freq != 0
        LL <- LL + sum(freq[pick] * logExpected(fit$rlist[[g]])[pick])
    }
    pars <- unlist(fit$pars, recursive=FALSE)
    value <- unlist(lapply(pars, function(x) x@par))
    value <- value[match(sv$parnum, unlist(lapply(pars, function(x) x@parnum)))]
    value[logits] <- antilogit(value[logits])
    list(LL=LL, value=unname(value))
}
