#' Lagrange test for freeing parameters
#'
#' Lagrange (i.e., score) test to test whether parameters should be freed from a
#' more constrained baseline model.
#'
#' @param mod an estimated model
#' @param parnum a vector, or list of vectors, containing one or more parameter
#'   locations/sets of locations to be tested.
#'   See objects returned from \code{\link{mod2values}} for the locations
#' @param SE.type type of information matrix estimator to use. See \code{\link{mirt}} for
#'   further details
#' @param type type of numerical algorithm passed to \code{\link{numerical_deriv}} to
#'   obtain the gradient terms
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
#' (values <- mod2values(mod))
#'
#' # test all fixed slopes individually
#' parnum <- values$parnum[values$name == 'a1']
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
#' values <- mod2values(mod_baseline)
#' (i1 <- values[values$item == 'Item_1', ])     # inspect parnum for this item
#'
#' parnum_a1 <- i1$parnum[i1$name == 'a1' & i1$group == 'Focal']
#' parnum_d  <- i1$parnum[i1$name == 'd'& i1$group == 'Focal']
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
                       technical=list(message=FALSE, warn=FALSE, parallel=FALSE,
                                      Etable=FALSE, omp=FALSE)), settings)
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
    ObJeCtIvE <- extract.mirt(mod, 'logLik')
    group <- extract.mirt(mod, 'group')
    parnum <- as.list(parnum)
    df <- sapply(parnum, length)
    MG <- is(mod, 'MultipleGroupClass')
    dat <- extract.mirt(mod, 'data')
    # reuse the original estimation settings (itemtype, dentype, quadpts, weights, ...),
    # letting arguments supplied in ... take precedence
    settings <- refit_settings(mod)
    settings <- settings[!(names(settings) %in% names(list(...)))]
    base_args <- c(list(data=dat, model=1), settings)
    if(MG) base_args$group <- group
    large <- refit(MG, base_args, large='return')
    model <- extract.mirt(mod, "model")
    parprior <- extract.mirt(mod, "parprior")
    PrepList <- do.call(mirt::mirt, c(list(data=dat, model=model, Return_PrepList=TRUE),
                                      settings[names(settings) != 'covdata' &
                                                   names(settings) != 'formula']))
    sv <- mod2values(mod)
    sv$const[do.call(c, parnum)] <- 'none'
    # equality sets left with a single member are no longer constraints
    ctab <- table(sv$const[sv$const != 'none'])
    sv$const[sv$const %in% names(ctab)[ctab == 1L]] <- 'none'
    sv2 <- sv
    sv2$est[do.call(c, parnum)] <- TRUE
    nms <- vector('list', length(parnum))
    for(i in seq_len(length(parnum))){
        nms[[i]] <- apply(cbind(as.character(sv2$name[parnum[[i]]]), '.', parnum[[i]]),
                            1, paste0, collapse='')
    }
    info_args <- c(list(data=dat, model=model, pars=sv2, TOL=NaN, SE=TRUE, SE.type=SE.type,
                        large=large, technical=list(infoAsVcov=TRUE, warn=FALSE),
                        verbose=FALSE), settings)
    if(MG) info_args$group <- group
    modInfo <- refit(MG, info_args)
    info <- vcov(modInfo)
    if(!all(do.call(c, nms) %in% colnames(info)))
        stop('Could not compute the information matrix for the tested parameters', call.=FALSE)
    X2 <- mySapply(seq_len(length(parnum)), function(i, mod, dat, model, parprior, MG, group,
                                              PrepList, large, sv, ObJeCtIvE, info, nms, type,
                                              settings, ...){
        pn <- parnum[[i]]
        g <- grads(mod=mod, pn=pn, dat=dat, model=model, parprior=parprior, MG=MG, group=group,
                   PrepList=PrepList, large=large, sv=sv, ObJeCtIvE=ObJeCtIvE, type=type,
                   settings=settings, ...)
        pick <- colnames(info)
        tmp <- do.call(c, nms[-i])
        tmp <- tmp[!(tmp %in% nms[[i]])]
        pick <- pick[!(pick %in% tmp)]
        vcov <- solve(info[pick, pick])
        h <- vcov[colnames(vcov) %in% nms[[i]], colnames(vcov) %in% nms[[i]], drop=FALSE]
        as.numeric(g %*% h %*% g)
    }, mod=mod, dat=dat, model=model, parprior=parprior, MG=MG, group=group, type=type,
    PrepList=PrepList, large=large, sv=sv, ObJeCtIvE=ObJeCtIvE, info=info, nms=nms,
    settings=settings, ...)
    ret <- data.frame(X2=as.numeric(X2), df=df, p=sapply(seq_len(length(parnum)),
                                             function(ind, X2, df) 1 - pchisq(X2[ind], df[ind]),
                                             X2=X2, df=df))
    ret <- as.mirt_df(ret)
    rownames(ret) <- sapply(parnum, function(x) paste0(x, collapse = '.'))
    ret
}
