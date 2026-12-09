#' Function to calculate probability trace lines
#'
#' Given an internal mirt object extracted from an estimated model, or the
#' single-group estimated model itself, compute the probability trace
#' lines for all categories.
#'
#' @aliases probtrace
#' @param x either an extracted internal mirt object containing item information
#'   (see \code{\link{extract.item}}) or an estimated model returned by
#'   \code{\link{mirt}}, \code{\link{bfactor}}, \code{\link{multipleGroup}}, or
#'   \code{\link{mdirt}}. Models from \code{\link{mixedmirt}} are not supported
#' @param Theta a vector (unidimensional) or matrix (unidimensional/multidimensional) of
#'   latent trait values. For \code{mdirt} models this defaults to the latent class
#'   design matrix stored in the model
#' @return a matrix of category probabilities with one column per item category.
#'   For multiple-group and mixture models a named list of these matrices is returned,
#'   one per group (or latent class)
#' @keywords tracelines
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @export probtrace
#' @seealso
#' \code{\link{extract.item}}, \code{\link{extract.group}}
#' @examples
#'
#' mod <- mirt(Science, 1)
#'
#' # single item probabilty tracelines for Item 2
#' extr.2 <- extract.item(mod, 2)
#' Theta <- matrix(seq(-4,4, by = .1))
#' traceline <- probtrace(extr.2, Theta)
#' head(data.frame(traceline, Theta=Theta))
#'
#' # probability tracelines for all items in test
#' tracelines <- probtrace(mod, Theta)
#' head(tracelines)
#'
probtrace <- function(x, Theta){
    if(missing(x)) missingMsg('x')
    if(is(x, 'MixedClass'))
        stop('probtrace() not supported for mixedmirt() models', call.=FALSE)
    if(is(x, 'DiscreteClass') && missing(Theta))
        Theta <- x@Model$Theta
    if(missing(Theta)) missingMsg('Theta')
    if(is(x, 'AllModelClass')){
        itemnames <- extract.mirt(x, 'itemnames')
        nitems <- length(itemnames)
        trace_items <- function(pars){
            ret <- lapply(seq_len(nitems), function(i){
                P <- probtrace(x=pars[[i]], Theta=Theta)
                colnames(P) <- paste0(itemnames[i], '.', colnames(P))
                P
            })
            do.call(cbind, ret)
        }
        if(is(x, 'SingleGroupClass'))
            return(trace_items(x@ParObjects$pars))
        # one set of trace lines per group (or mixture class)
        ret <- lapply(x@ParObjects$pars, function(g) trace_items(g@ParObjects$pars))
        names(ret) <- if(is(x, 'MixtureClass')) paste0('class_', seq_along(ret))
                      else extract.mirt(x, 'groupNames')
        if(length(ret) == 1L) ret <- ret[[1L]]
        return(ret)
    } else {
        if(is(Theta, 'vector')) Theta <- as.matrix(Theta)
        if(!is.matrix(Theta)) stop('Theta input must be a matrix', call.=FALSE)
        if(ncol(Theta) != x@nfact)
            stop('Theta does not have the correct number of dimensions', call.=FALSE)
        P <- ProbTrace(x=x, Theta=Theta)
        cats <- 1:ncol(P)
        if(ncol(P) == 2) cats <- cats - 1
        colnames(P) <- paste0('P.', cats)
        return(P)
    }
}
