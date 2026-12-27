#' Area under the information curve
#'
#' Computes how much information a test, or a selection of its items, provides within a given
#' range of the latent trait. This is useful for judging how well a test measures people in a region
#' of interest (e.g., between -1 and 1), and what proportion of the total information falls there.
#' Only available for unidimensional models.
#'
#' @aliases areainfo
#' @param x an object of class 'SingleGroupClass', or an object of class 'MultipleGroupClass' if a
#'   suitable \code{group} input is supplied
#' @param theta_lim a vector of two values giving the lower and upper limits of the latent trait
#'   range of interest
#' @param which.items an integer vector indicating which items to include. Default uses all items
#' @param group the group to use, passed to \code{\link{extract.group}}. Required when the input
#'   object is a multiple-group model
#' @param ... additional arguments passed to \code{\link{integrate}}
#'
#' @return a \code{data.frame} with the lower and upper limits of the range (\code{LowerBound} and
#'   \code{UpperBound}), the information within this range (\code{Info}), the total information
#'   across the whole latent trait (\code{TotalInfo}), the proportion of the total information that
#'   falls within the range (\code{Proportion}), and the number of items included (\code{nitems})
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords information area
#' @export areainfo
#' @examples
#'
#' dat <- expand.table(LSAT7)
#' mod <- mirt(dat, 1)
#'
#' areainfo(mod, c(-2,0), which.items = 1) #item 1
#' \donttest{
#' areainfo(mod, c(-2,0), which.items = 1:3) #items 1 to 3
#' areainfo(mod, c(-2,0)) # all items (total test information)
#'
#' # plot the area
#' area <- areainfo(mod, c(-2,0))
#' Theta <- matrix(seq(-3,3, length.out=1000))
#' info <- testinfo(mod, Theta)
#' plot(info ~ Theta, type = 'l')
#'
#' pick <- Theta >= -2 & Theta <=0
#' polygon(c(-2, Theta[pick], 0), c(0, info[pick], 0), col='lightblue')
#' text(x = 2, y = 0.5, labels = paste("Total Information:", round(area$TotalInfo, 3),
#'            "\n\nInformation in (-2, 0):", round(area$Info, 3),
#'            paste("(", round(100 * area$Proportion, 2), "%)", sep = "")), cex = 1.2)
#'
#' }
areainfo <- function(x, theta_lim, which.items = 1:extract.mirt(x, 'nitems'), group = NULL, ...){
    if(is(x, 'AllModelClass') &&
       any(x@Model$itemtype[which.items] %in% continuous_itemtypes()))
        stop(paste0('areainfo() is not defined for crm items: their information is constant ',
                    'in theta, so the total information is infinite'), call.=FALSE)
    if(is(x, 'MultipleGroupClass') && is.null(group))
        stop('Input must be a SingleGroupClass object or a MultipleGroupClass object with a suitable group input',
             call.=FALSE)
    if(!is.null(group) && is(x, 'MultipleGroupClass'))
        x <- extract.group(x=x, group=group)
    f <- function(theta, x, which.items)
        testinfo(x=x, Theta=matrix(theta), which.items=which.items)
    if(missing(x)) missingMsg('x')
    if(missing(theta_lim)) missingMsg('theta_lim')
    stopifnot(is(x, 'SingleGroupClass'))
    stopifnot(length(theta_lim) == 2L)
    stopifnot(extract.mirt(x, 'nfact') == 1L)

    nitems <- ifelse(is.null(which.items), extract.mirt(x, 'nitems'), length(which.items))
    ii <- integrate(f, lower = theta_lim[1L], upper = theta_lim[2L],
                    x=x, which.items=which.items, ...)
    limits <- c(-Inf, Inf)
    if(any(extract.mirt(x, 'itemtype')[which.items] %in% count_itemtypes())){
        # the information of count items decreases exponentially in the tails, and cannot be
        # computed accurately for extreme values
        as <- sapply(which.items, function(i) ExtractLambdas(extract.item(x, i)))
        limits <- c(min(theta_lim, -60 / max(abs(as))), max(theta_lim, 60 / max(abs(as))))
    }
    iT <- integrate(f, lower = limits[1L], upper = limits[2L], x=x, which.items=which.items, ...)
    ret <- data.frame(LowerBound=min(theta_lim), UpperBound=max(theta_lim),
                      Info=ii$value, TotalInfo=iT$value, Proportion=ii$value/iT$value,
                      nitems=nitems)
    rownames(ret) <- ''
    ret
}
