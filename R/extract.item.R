#' Extract an item from an estimated model
#'
#' Extracts a single item from a fitted model. The object returned can be passed to
#' functions that work with individual items, such as \code{\link{iteminfo}},
#' \code{\link{probtrace}}, and \code{\link{expected.item}}.
#'
#' @aliases extract.item
#' @param x mirt model of class \code{'SingleGroupClass'}, \code{'MultipleGroupClass'}, or
#'   \code{'MixtureClass'}
#' @param item a number or character signifying which item to extract
#' @param group which group the item should be extracted from (applies to
#'   \code{'MultipleGroupClass'} and \code{'MixtureClass'} only). Can be a numeric
#'   value or the name of the group to be extracted
#' @param drop.zeros logical; drop the dimensions on which the item has a slope of (near) zero?
#'   Useful for objects returned from \code{\link{bfactor}} or other confirmatory
#'   models, where each item only loads on some of the factors
#' @keywords extract
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @seealso \code{\link{extract.group}}, \code{\link{extract.mirt}}
#' @export extract.item
#' @examples
#'
#' \donttest{
#' mod <- mirt(Science, 1)
#' extr.1 <- extract.item(mod, 1)
#' }
extract.item <- function(x, item, group = NULL, drop.zeros = FALSE){
    if(missing(x)) missingMsg('x')
    if(missing(item)) missingMsg('item')
    if(is(x, 'MixedClass'))
        stop('Lower-level functions do not support extracted items from MixedClass objects',
             call.=FALSE)
    inames <- extract.mirt(x, 'itemnames')
    ind <- 1L:length(inames)
    if(!is.numeric(item)) item <- ind[inames == item]
    if(is(x, 'DiscreteClass') && is.null(group) && length(extract.mirt(x, 'pars')) == 1L)
        group <- 1L
    if(is(x, 'MultipleGroupClass') || is(x, 'MixtureClass') || is(x, 'DiscreteClass')){
        if(is.null(group)) stop('Which group are you trying to extract from?', call.=FALSE)
        if(is.character(group)){
            grp <- extract.mirt(x, 'groupNames')
            group <- which(group == grp)
        }
        ret <- extract.mirt(extract.mirt(x, 'pars')[[group]], 'pars')[[item]]
    } else {
        ret <- extract.mirt(x, 'pars')[[item]]
    }
    if(drop.zeros){
        zeros <- ret@par > -1e-8 & ret@par < 1e-8
        nfact <- extract.mirt(x, 'nfact')
        zeros[-c(1L:nfact)] <- FALSE
        ret@par <- ret@par[!zeros]
        ret@est <- ret@est[!zeros]
        ret@parnum <- ret@parnum[!zeros]
        ret@nfact <- sum(!zeros[c(1L:nfact)])
    }
    ret
}
