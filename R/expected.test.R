#' Expected test score
#'
#' Computes the average total score that people with given latent trait values are expected to
#' obtain on the test, according to the fitted model. The scores are on the same scale as the total
#' scores in the original data.
#'
#' @aliases expected.test
#' @param x an estimated mirt object
#' @param Theta a matrix of latent trait values (if a vector is supplied, will be coerced to a matrix with one column)
#' @param group a number or character string indicating which group to use.
#'   Required for multiple-group models; for mixture models a number indicating the
#'   latent class
#' @param mins logical; include the lowest category value of each item, so that the scores are on the
#'   same scale as the data? If FALSE, each item is scored from 0 to the number of categories minus 1
#' @param individual logical; return the expected scores for each item instead of the total?
#' @param probs.only logical; return the probability of each category instead of
#'    the expected scores? Only useful when \code{individual=TRUE}
#' @param which.items an integer vector indicating which items to include in the expected test score. Default
#'   uses all items
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords expected score
#' @seealso \code{\link{expected.item}}
#' @export expected.test
#' @examples
#'
#' \donttest{
#' dat <- expand.table(deAyala)
#' model <- 'F = 1-5
#'           CONSTRAIN = (1-5, a1)'
#' mod <- mirt(dat, model)
#'
#' Theta <- matrix(seq(-6,6,.01))
#' tscore <- expected.test(mod, Theta)
#' tail(cbind(Theta, tscore))
#'
#' # use only first two items (i.e., a bundle)
#' bscore <- expected.test(mod, Theta, which.items = 1:2)
#' tail(cbind(Theta, bscore))
#'
#' # more low-level output (score and probabilty elements)
#' expected.test(mod, Theta, individual=TRUE)
#' expected.test(mod, Theta, individual=TRUE, probs.only=TRUE)
#'
#' }
expected.test <- function(x, Theta, group = NULL, mins = TRUE,
                          individual = FALSE, which.items = NULL,
                          probs.only = FALSE){
    if(missing(x)) missingMsg('x')
    if(missing(Theta)) missingMsg('Theta')
    if(is(x, 'MixedClass'))
        stop('expected.test() not supported for mixedmirt() models', call.=FALSE)
    if(!is.matrix(Theta)) Theta <- as.matrix(Theta)
    if(is(x, 'MultipleGroupClass') || is(x, 'MixtureClass') || is(x, 'DiscreteClass')){
        ngroups <- length(x@ParObjects$pars)
        if(is.null(group)){
            if(ngroups > 1L)
                stop('group input must be supplied for multiple-group and mixture models',
                     call.=FALSE)
            group <- 1L
        }
        if(is.character(group))
            group <- match(group, extract.mirt(x, 'groupNames'))
        if(length(group) != 1L || is.na(group) || !(group %in% seq_len(ngroups)))
            stop('group input does not match a group (or mixture class) in the model',
                 call.=FALSE)
        x2 <- x@ParObjects$pars[[group]]
        x2@Data <- x@Data
        x2@Internals$CUSTOM.IND <- x@Internals$CUSTOM.IND
        x <- x2
    }
    Theta <- simdata_prodterms(Theta, x)
    pars <- x@ParObjects$pars
    K <- extract.mirt(x, 'K')
    if(is.null(which.items)){
        pick <- 1L:(length(K)+1L)
        which.items <- 1L:length(K)
    } else pick <- c(which.items, length(pars))
    stopifnot(all(pick %in% 1L:(length(K)+1L)))
    pars <- pars[pick]
    itemloc <- c(1L, 1L + cumsum(K[which.items]))
    MINS <- x@Data$mins[which.items]
    # positions of the R-level items after selecting which.items
    CUSTOM.IND <- which(which.items %in% x@Internals$CUSTOM.IND)
    trace <- computeItemtrace(pars, Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND)
    cont <- which(vapply(pars[seq_along(which.items)], function(p) is(p, 'crm'), logical(1L)))
    if(length(cont)){
        # continuous items contribute their expected responses on the raw response scale
        if(probs.only)
            stop('probs.only = TRUE is not defined for crm items', call.=FALSE)
        ret <- sapply(seq_along(MINS), function(item){
            if(item %in% cont) return(crm_expected(pars[[item]], Theta))
            index <- itemloc[item]:(itemloc[item+1L]-1L)
            as.vector((index - min(index)) %*% t(trace[ ,index, drop=FALSE])) +
                if(mins) MINS[item] else 0
        })
        if(!is.matrix(ret)) ret <- matrix(ret, nrow=nrow(Theta))
        if(!individual) ret <- rowSums(ret)
        return(ret)
    }
    if(individual){
        if(probs.only) return(trace)
        ret <- sapply(1L:length(MINS), function(item, trace, itemloc){
            index <- score <- itemloc[item]:(itemloc[item+1L]-1L)
            score <- score - min(score)
            as.vector(score %*% t(trace[ ,index, drop=FALSE]))
        }, trace=trace, itemloc=itemloc)
        if(!is.matrix(ret)) ret <- matrix(ret, nrow=nrow(Theta))
        if(mins) ret <- t(t(ret) + MINS)
    } else {
        score <- do.call(c, lapply(K[which.items], function(x) 0L:(x-1L)))
        ret <- as.numeric(score %*% t(trace))
        if(mins) ret <- ret + sum(MINS)
    }
    return(ret)
}
