#' Test whether fixed or constrained parameters should be freed
#'
#' Performs a Lagrange multiplier (i.e., score) test, which evaluates whether a model would fit
#' significantly better if one or more of its fixed or constrained parameters were freely estimated.
#' An advantage of this test is that the less constrained model does not need to be fitted.
#'
#' Not available for projective IRT models from
#' \code{\link{pirt}}, as these are not fitted by maximizing the likelihood of the observed
#' data; use \code{\link{wald}} instead.
#'
#' For models with \code{survey.weights.type = 'sampling'} (see \code{\link{mirt}}) the statistic and
#' its p-value are corrected for the weights in the same way as the likelihood-ratio tests in
#' \code{\link{anova-method}}, where the information matrix and case-wise scores are evaluated at the
#' estimates of the constrained model. The scaling factors and the degrees of freedom used for
#' the p-values are stored in the attributes \code{'X2_scale'} and \code{'p_df'} of the result.
#'
#' @param mod an estimated model
#' @param parnum a vector, or list of vectors, containing the numbers of the parameter(s) to be
#'   tested. When a list is supplied each element is tested separately.
#'   See objects returned from \code{\link{mod2values}} for the parameter numbers. Parameters that are
#'   constrained to be equal are released from their equality set; if every member of a set is
#'   listed then the degrees of freedom are reduced by 1
#' @param SE.type type of information matrix estimator to use. See \code{\link{mirt}} for
#'   further details. Always \code{'Oakes'} for models with sampling weights
#' @param type type of numerical derivative to use (see \code{\link{numerical_deriv}})
#' @param ... additional arguments to pass to \code{\link{mirt}}
#'
#' @seealso \code{\link{wald}}
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords Lagrange test
#' @export lagrange
#' @examples
#'
#' \donttest{
#' dat <- expand.table(LSAT7)
#' mod <- mirt(dat, 1, 'Rasch')
#' (values <- m2v(mod))
#'
#' # test all fixed slopes individually
#' parnum <- values$parnum[values$parname == 'a1']
#' lagrange(mod, parnum)
#'
#' # compare to LR test for first two slopes
#' mod2 <- mirt(dat, 'F = 1-5
#'                    FREE = (1, a1)', 'Rasch')
#' coef(mod2, simplify=TRUE)$items
#' anova(mod, mod2)
#'
#' mod2 <- mirt(dat, 'F = 1-5
#'                    FREE = (2, a1)', 'Rasch')
#' coef(mod2, simplify=TRUE)$items
#' anova(mod, mod2)
#'
#' mod2 <- mirt(dat, 'F = 1-5
#'                    FREE = (3, a1)', 'Rasch')
#' coef(mod2, simplify=TRUE)$items
#' anova(mod, mod2)
#'
#' # test slopes first two slopes and last three slopes jointly
#' lagrange(mod, list(parnum[1:2], parnum[3:5]))
#'
#' # test all 5 slopes and first + last jointly
#' lagrange(mod, list(parnum[1:5], parnum[c(1, 5)]))
#'
#' ######
#' ## DIF using score (Lagrange) test example
#'
#' n <- 10
#' N <- 500
#'
#' # generate 2PL data with DIF on Item_1's intercept in the focal group
#' a  <- matrix(rep(1, n), ncol = 1)
#' d1 <- matrix(rnorm(n), ncol = 1)
#' d2 <- d1
#' d2[1, 1] <- d1[1, 1] + 1          # shift Item_1's difficulty for the focal group
#'
#' dat1 <- simdata(a, d1, N, itemtype = '2PL')
#' dat2 <- simdata(a, d2, N, itemtype = '2PL')
#' dat  <- rbind(dat1, dat2)
#' colnames(dat) <- paste0('Item_', 1:n)
#' group <- c(rep('Reference', N), rep('Focal', N))
#'
#' # fully equality-constrained (no-DIF) baseline: all a1/d equated across
#' # groups, with the latent mean/variance freed in the focal group for
#' # identification (standard mirt DIF baseline)
#' mod_baseline <- multipleGroup(dat, model = 1, itemtype = '2PL', group = group,
#'                               invariance = c(colnames(dat), 'free_means', 'free_var'),
#'                               SE = TRUE)
#'
#' values <- m2v(mod_baseline)
#' (i1 <- values[values$item == 'Item_1', ])     # inspect parnum for this item
#'
#' parnum_a1 <- i1$parnum[i1$parname == 'a1' & i1$group == 'Focal']
#' parnum_d  <- i1$parnum[i1$parname == 'd'& i1$group == 'Focal']
#'
#' # joint 2-df score test: does freeing both a1 and d for Item_1 in the
#' # focal group improve fit relative to the constrained baseline?
#' lagrange(mod_baseline, list(c(parnum_a1, parnum_d)))
#'
#' # compare to LR and Wald tests
#' mod_nest <- multipleGroup(dat, model = 1, itemtype = '2PL', group = group,
#'                               invariance = c(colnames(dat)[-1], 'free_means', 'free_var'),
#'                               SE = TRUE)
#' anova(mod_baseline, mod_nest)
#' wald(mod_nest)
#' wald(mod_nest, c('a1.1 = a1.43', 'd.2 = d.44'))
#'
#' # separate 1-df tests: slope-only DIF vs. intercept-only DIF
#' lagrange(mod_baseline, list(parnum_a1, parnum_d))
#'
#' }
lagrange <- function(mod, parnum, SE.type = 'Oakes', type = 'Richardson', ...){
    refit <- function(MG, args, ...){
        if(MG) do.call(mirt::multipleGroup, c(args, list(...)))
        else do.call(mirt::mirt, c(args, list(...)))
    }
    fn <- function(par, mod, pn, dat, model, parprior, PrepList, large, sv, ObJeCtIvE, MG, group,
                   settings, ...){
        sv2 <- sv
        sv2$value[pn] <- par
        args <- c(list(data=dat, model=model, pars=sv2, verbose=FALSE, parprior=parprior,
                       PrepList=PrepList, large=large, TOL=NaN, calcNull=FALSE,
                       technical=refit_technical(mod, list(message=FALSE, warn=FALSE, parallel=FALSE,
                                                           Etable=FALSE, omp=FALSE))), settings)
        if(MG) args$group <- group
        mod2 <- refit(MG, args, ...)
        ret <- extract.mirt(mod2, 'logLik')
        ret
    }
    grads <- function(mod, pn, dat, model, parprior, PrepList, large, sv, ObJeCtIvE,
                      type = 'Richardson', MG, group, settings, ...){
        par <- sv$value[pn]
        g <- numerical_deriv(par, fn, mod=mod, pn=pn, dat=dat, model=model, parprior=parprior,
                             PrepList=PrepList, large=large, sv=sv, MG=MG, group=group,
                             ObJeCtIvE=ObJeCtIvE, type=type, settings=settings, ...)
        g
    }

    if(missing(mod)) missingMsg('mod')
    if(missing(parnum)) missingMsg('parnum')
    if(SE.type %in% c('SEM', 'MHRM', 'FMHRM'))
        stop('SE.type not supported for Lagrange tests', call.=FALSE)
    if(!(is(mod, 'SingleGroupClass') || is(mod, 'MultipleGroupClass')) || is(mod, 'MixtureClass'))
        stop('lagrange() only supports models from mirt() or multipleGroup()', call.=FALSE)
    stop_if_pirt('Lagrange tests are', list(mod))
    ObJeCtIvE <- extract.mirt(mod, 'logLik')
    group <- extract.mirt(mod, 'group')
    parnum <- as.list(parnum)
    MG <- is(mod, 'MultipleGroupClass')
    dat <- extract.mirt(mod, 'data')
    # reuse the original estimation settings (itemtype, dentype, quadpts, weights, ...),
    # letting arguments supplied in ... take precedence. Freed slopes in bfactor() models can break
    # the structure required by the dimension reduction, so the full quadrature grid is used
    settings <- refit_settings(mod)
    settings <- settings[!(names(settings) %in% c('BFACTOR', names(list(...))))]
    base_args <- c(list(data=dat, model=1), settings)
    if(MG) base_args$group <- group
    large <- refit(MG, base_args[names(base_args) != 'technical'], large='return',
                   technical=c(list(customK=extract.mirt(mod, 'K')), as.list(base_args$technical)))
    model <- extract.mirt(mod, "model")
    # equality constraints are supplied through the 'const' column of the parameter table, so
    # drop them from the syntax as otherwise they would be re-imposed on the freed parameters
    if(is(model, 'mirt.model'))
        model$x <- model$x[!(model$x[ ,1L] %in% c('CONSTRAIN', 'CONSTRAINB')), , drop=FALSE]
    parprior <- extract.mirt(mod, "parprior")
    PrepList <- do.call(mirt::mirt, c(list(data=dat, model=model, Return_PrepList=TRUE),
                                      settings[names(settings) != 'covdata' &
                                                   names(settings) != 'formula']))
    sv0 <- mod2values(mod)
    # the score of a lower/upper asymptote is not defined at the bounds of 0 and 1
    tested <- unlist(parnum)
    bad <- tested[(sv0$parname[tested] == 'g' & sv0$value[tested] <= 0) |
                      (sv0$parname[tested] == 'u' & sv0$value[tested] >= 1)]
    if(length(bad))
        stop('Asymptote parameters located at their bound (g = 0 or u = 1) cannot be tested: ',
             paste0(sv0$item[bad], ' (', sv0$parname[bad], ')', collapse=', '),
             '. Use anova() to compare models with and without these parameters instead',
             call.=FALSE)
    # equality sets that the tested parameters are released from. Fixed parameters are omitted
    # as their sets do not contribute an estimated parameter
    released <- lapply(parnum, function(pn){
        sets <- unique(sv0$const[pn][sv0$est[pn]])
        lapply(sets[sets != 'none'], function(s){
            members <- which(sv0$const == s)
            list(tested=which(pn %in% members), rest=setdiff(members, pn))
        })
    })
    # releasing every member of a set tests one fewer constraint than there are parameters
    df <- mapply(function(pn, sets)
        length(pn) - sum(vapply(sets, function(s) !length(s$rest), logical(1L))),
        parnum, released)
    # the correction for sampling weights requires the Oakes information
    sampling <- isTRUE(mod@Data$sampling_weights)
    if(sampling) SE.type <- 'Oakes'
    stats <- mySapply(seq_len(length(parnum)), function(i, mod, dat, model, parprior, MG, group,
                                              PrepList, large, sv0, ObJeCtIvE, type,
                                              settings, SE.type, ...){
        pn <- parnum[[i]]
        sv <- sv0
        sv$const[pn] <- 'none'
        # equality sets left with a single member are no longer constraints
        ctab <- table(sv$const[sv$const != 'none'])
        sv$const[sv$const %in% names(ctab)[ctab == 1L]] <- 'none'
        sv2 <- sv
        sv2$est[pn] <- TRUE
        nms <- paste0(as.character(sv2$parname[pn]), '.', pn)
        info_args <- c(list(data=dat, model=model, pars=sv2, TOL=NaN, SE=TRUE, SE.type=SE.type,
                            large=large,
                            technical=refit_technical(mod, list(infoAsVcov=TRUE, warn=FALSE)),
                            verbose=FALSE), settings)
        if(MG) info_args$group <- group
        info_mod <- refit(MG, info_args)
        info <- vcov(info_mod)
        if(!all(nms %in% colnames(info)))
            stop('Could not compute the information matrix for the tested parameters',
                 call.=FALSE)
        g <- grads(mod=mod, pn=pn, dat=dat, model=model, parprior=parprior, MG=MG, group=group,
                   PrepList=PrepList, large=large, sv=sv, ObJeCtIvE=ObJeCtIvE, type=type,
                   settings=settings, ...)
        # at the constrained solution the gradients within an equality set sum to zero, so
        # members still constrained have a gradient equal and opposite to the released members
        score <- setNames(numeric(ncol(info)), colnames(info))
        score[nms] <- g
        locs <- lapply(strsplit(sub('^.*?((\\.[0-9]+)+)$', '\\1', names(score), perl=TRUE),
                                '.', fixed=TRUE), function(x) as.integer(x[-1L]))
        # columns of J are the parameters of the constrained model (used for sampling weights)
        J <- diag(length(score))[ , !(names(score) %in% nms), drop=FALSE]
        for(s in released[[i]]){
            column <- as.numeric(names(score) %in% nms[s$tested])
            if(length(s$rest)){
                pick <- vapply(locs, function(x) s$rest[1L] %in% x, logical(1L))
                score[pick] <- score[pick] - sum(g[s$tested])
                J[pick, ] <- 0
                J <- J[ , colSums(J) > 0, drop=FALSE]
                column[pick] <- 1
            }
            J <- cbind(J, column)
        }
        if(sampling) return(sampling_LM(info_mod, score=score, J=J, df=df[i]))
        c(as.numeric(score %*% solve(info) %*% score), 1, df[i])
    }, mod=mod, dat=dat, model=model, parprior=parprior, MG=MG, group=group, type=type,
    PrepList=PrepList, large=large, sv0=sv0, ObJeCtIvE=ObJeCtIvE, settings=settings,
    SE.type=SE.type, ...)
    # columns are X2, the scaling factor, and the df for the p-value
    stats <- matrix(stats, ncol=3L)
    X2 <- stats[ ,1L]
    ret <- data.frame(X2=X2, df=df, p=1 - pchisq(X2 * stats[ ,3L] / df, stats[ ,3L]))
    ret <- as.mirt_df(ret)
    rownames(ret) <- sapply(parnum, function(x) paste0(x, collapse = '.'))
    if(sampling){
        attr(ret, 'X2_scale') <- stats[ ,2L]
        attr(ret, 'p_df') <- stats[ ,3L]
    }
    ret
}
