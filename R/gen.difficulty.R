#' Overall difficulty of polytomous items
#'
#' Items with more than two categories have several difficulty (threshold) parameters.
#' This function summarizes them as a single value per item, indicating how difficult the item is
#' overall, using the four methods described by Ali, Chang, and Anderson (2015).
#'
#' @param mod a single factor model estimated by \code{\link{mirt}} or
#'   \code{\link{multipleGroup}}. With several groups a matrix is returned, with one column per
#'   group
#' @param type how the overall difficulty is computed.
#'   Can be \code{'IRF'} (default) for the latent trait value at which half of the
#'   maximum item score is expected,
#'   \code{'mean'} for the average of the difficulty estimates,
#'   \code{'median'} for the median of the difficulty estimates, and
#'   \code{'trimmed'} for the average after removing the lowest
#'   and highest difficulty estimates
#' @param interval range of latent trait values to search when using the \code{'IRF'} type
#' @param ... additional arguments to pass to \code{\link{uniroot}}
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Ali, U. S., Chang, H.-H., & Anderson, C. J. (2015). \emph{Location indices for ordinal
#' polytomous items based on item response theory} (Research Report No. RR-15-20).
#' Princeton, NJ: Educational Testing Service. http://dx.doi.org/10.1002/ets2.12065
#'
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' @export
#' @examples
#'
#' \donttest{
#'
#' mod <- mirt(Science, 1)
#' coef(mod, simplify=TRUE, IRTpars = TRUE)$items
#'
#' gen.difficulty(mod)
#' gen.difficulty(mod, type = 'mean')
#'
#' # also works for dichotomous items (though this is unnecessary)
#' dat <- expand.table(LSAT7)
#' mod <- mirt(dat, 1)
#' coef(mod, simplify=TRUE, IRTpars = TRUE)$items
#'
#' gen.difficulty(mod)
#' gen.difficulty(mod, type = 'mean')
#'
#' }
gen.difficulty <- function(mod, type = "IRF", interval = c(-30, 30), ...){

    LImean <- function(mod, type){
        cfs <- coef(mod, IRTpars = TRUE)
        cfs <- cfs[seq_len(extract.mirt(mod, 'nitems'))]
        ret <- sapply(cfs, function(x){
            x <- x[1L, , drop=FALSE] # estimates only, not their confidence intervals
            bs <- x[colnames(x) %in% c('b', paste0('b', 2L:length(x) - 1))]
            mb <- ifelse(length(bs) > 0,
                         if(type == 'mean') mean(bs)
                         else if(type == 'median') median(bs)
                         else if(type == 'trimmed')
                             mean(sort(bs)[c(-1, -length(bs))]),
                         NA)
            mb
        })
        ret
    }

    LIIRF_1 <- function(item, ...){
        m <- attr(item, 'm')
        fn <- function(theta) expected.item(item, theta) - m
        uniroot(fn, interval=interval, ...)$root
    }

    stopifnot(extract.mirt(mod, 'nfact') == 1L)
    if(is(mod, 'MultipleGroupClass') || is(mod, 'MixtureClass')){
        groupNames <- extract.mirt(mod, 'groupNames')
        ret <- sapply(seq_along(groupNames), function(g)
            gen.difficulty(extract.group(mod, g), type=type, interval=interval, ...))
        ret <- matrix(ret, ncol=length(groupNames),
                      dimnames=list(extract.mirt(mod, 'itemnames'), groupNames))
        return(ret)
    }
    if(type %in% c("mean", "median", "trimmed")){
        ret <- LImean(mod, type=type)
    } else if(type == "IRF"){
        m <- (extract.mirt(mod, 'K') - 1)/2
        items <- sapply(1:extract.mirt(mod, 'nitems'),
                        function(x){
                           out <- extract.item(mod, x)
                           # midpoint of the response scale for continuous items
                           attr(out, 'm') <- if(is(out, 'crm')) mean(out@bounds) else m[x]
                           out
                        })
        ret <- sapply(items, LIIRF_1, ...)
    } else stop('type not supported', call.=FALSE)
    names(ret) <- extract.mirt(mod, 'itemnames')
    ret
}
