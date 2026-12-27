#' Plot individual items
#'
#' Draws plots that show how an item behaves across the latent trait, such as the probability of
#' each response category, the expected score, and the amount of information the item provides.
#' Items from models with up to three dimensions can be plotted.
#'
#'
#' @aliases itemplot
#' @param object a computed model object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{MixtureClass} (where the latent classes are treated
#'   as groups). Input may also be a \code{list} for comparing similar item types
#'   (e.g., 1PL vs 2PL). \code{DiscreteClass} objects are not supported
#' @param item a single numeric value, or the item name, indicating which item to plot
#' @param type type of plot to draw. Can be item trace lines, i.e., the probability of each category
#'   (\code{'trace'}), cumulative probability plots to indicate thresholds
#'   (\code{'threshold'}), expected score (\code{'score'}), information (\code{'info'}),
#'   standard errors (\code{'SE'}), information and standard errors (\code{'infoSE'}),
#'   information and trace lines (\code{'infotrace'}),
#'   category and total information (\code{'infocat'}),
#'   relative efficiency lines (\code{'RE'}),
#'   or information and trace line contours (\code{'infocontour'} and
#'   \code{'tracecontour'}; not supported for \code{MultipleGroupClass} objects)
#' @param degrees the angles at which to evaluate the information if there are two or three factors.
#'   See \code{\link{iteminfo}} for more detail. A new vector will be required for three dimensional
#'   models to override the default
#' @param CE logical; plot confidence envelope?
#' @param CEalpha area remaining in the tail for confidence envelope. Default gives 95\% confidence
#'   region
#' @param CEdraws number of draws to use for the confidence envelope
#' @param empirical_proportions logical; for unidimensional models, include the observed (empirical)
#'   proportions when \code{type = 'trace'}?
#' @param rot a list of rotation coordinates to be used for 3 dimensional plots
#' @param drop.zeros logical; drop the dimensions on which the item has a slope of (near) zero?
#'   Useful for objects returned from \code{\link{bfactor}} or other confirmatory
#'   models, where each item only loads on some of the factors
#' @param theta_lim lower and upper limits of the latent trait (theta) to be evaluated, and is
#'   used in conjunction with \code{npts}. Default uses \code{c(-6,6)}
#' @param npts number of points used to draw the plot.
#'   Larger values make plots look smoother
#' @param shiny logical; run interactive display for item plots using the \code{shiny} interface.
#'   This is primarily a teaching tool for demonstrating how item response curves
#'   change when adjusting their parameters
#' @param auto.key plotting argument passed to \code{\link[lattice]{lattice}}
#' @param par.strip.text plotting argument passed to \code{\link[lattice]{lattice}}
#' @param par.settings plotting argument passed to \code{\link[lattice]{lattice}}
#' @param ... additional arguments to be passed to \code{\link[lattice]{lattice}} and \code{coef()}
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords plot
#' @export itemplot
#' @examples
#' \donttest{
#'
#' data(LSAT7)
#' fulldata <- expand.table(LSAT7)
#' mod1 <- mirt(fulldata,SE=TRUE)
#' mod2 <- mirt(fulldata, itemtype = 'Rasch')
#' mod3 <- mirt(fulldata, 2)
#'
#' itemplot(mod1, 2)
#' itemplot(mod1, 2, CE = TRUE)
#' itemplot(mod1, 2, type = 'info')
#' itemplot(mod1, 2, type = 'info', CE = TRUE)
#' itemplot(mod1, 2, empirical_proportions=TRUE)
#' itemplot(mod2, 2, empirical_proportions=TRUE)
#'
#' mods <- list(twoPL = mod1, onePL = mod2)
#' itemplot(mods, 1, type = 'RE')
#'
#' # multidimensional
#' itemplot(mod3, 4, type = 'info')
#' itemplot(mod3, 4, type = 'info',
#'   col.regions = colorRampPalette(c("white", "red"))(100))
#' itemplot(mod3, 4, type = 'infocontour')
#' itemplot(mod3, 4, type = 'tracecontour')
#'
#' # polytomous items
#' pmod <- mirt(Science, 1, SE=TRUE)
#' itemplot(pmod, 3)
#' itemplot(pmod, 3, type = 'threshold')
#' itemplot(pmod, 3, CE = TRUE)
#' itemplot(pmod, 3, type = 'score')
#' itemplot(pmod, 3, type = 'score', CE = TRUE)
#' itemplot(pmod, 3, type = 'infotrace')
#' itemplot(pmod, 3, type = 'infocat')
#'
#'
#' # use the directlabels package to put labels on tracelines
#' library(directlabels)
#' plt <- itemplot(pmod, 3)
#' direct.label(plt, 'top.points')
#'
#' # change colour theme of plots
#' bwtheme <- standard.theme("pdf", color=FALSE)
#' plot(pmod, type='trace', par.settings=bwtheme)
#' itemplot(pmod, 1, type = 'trace', par.settings=bwtheme)
#'
#' # additional modifications can be made via update().
#' # See ?update.trellis for further documentation
#' (plt <- itemplot(pmod, 1))
#' update(plt, ylab = expression(Prob(theta))) # ylab changed
#'
#' # infoSE plot
#' itemplot(pmod, 1, type = 'infoSE')
#'
#' # uncomment to run interactive shiny applet
#' # itemplot(shiny = TRUE)
#'     }
#'
itemplot <- function(object, item, type = 'trace', degrees = 45, CE = FALSE, CEalpha = .05,
                     CEdraws = 1000, drop.zeros = FALSE, theta_lim = c(-6,6), empirical_proportions=FALSE,
                     shiny = FALSE, rot = list(xaxis = -70, yaxis = 30, zaxis = 10),
                     par.strip.text = list(cex = 0.7), npts = 200,
                     par.settings = list(strip.background = list(col = '#9ECAE1'),
                                         strip.border = list(col = "black")),
                     auto.key = list(space = 'right', points=FALSE, lines=TRUE), ...){
    if(!missing(object) && is(object, 'MixedClass'))
        stop('itemplot() not supported for mixedmirt() models', call.=FALSE)
    if(!missing(object) && !is.list(object) && !is(object, 'DiscreteClass')){
        tmp <- if(is(object, 'MultipleGroupClass') || is(object, 'MixtureClass'))
            object@ParObjects$pars[[1L]]@ParObjects$pars else object@ParObjects$pars
        gp <- tmp[[extract.mirt(object, 'nitems')+1L]]
        if(gp@dentype == 'custom')
            theta_lim <- plot_theta_lim(object@Internals$theta_lim, gp)
    }
    if(shiny){
        if(requireNamespace("shiny", quietly = TRUE)){
            shiny::runApp(shinyItemplot(), ...)
        } else {
            stop('shiny package is not available. Please install.', call.=FALSE)
        }
    }
    dots <- list(...)
    if(missing(object)) missingMsg('object')
    if(missing(item)) missingMsg('item')
    if(is(object, 'MixtureClass')) class(object) <- "MultipleGroupClass"
    if(is(object, 'DiscreteClass')){
        if(type != 'trace')
            stop('Only type = \'trace\' is supported for discrete latent structures', call.=FALSE)
        if(!is.numeric(item)) item <- match(item, extract.mirt(object, 'itemnames'))
        return(plot(object, which.items=item, par.strip.text=par.strip.text,
                    par.settings=par.settings, auto.key=auto.key, ...))
    }
    if(is.list(object)) inames <- colnames(object[[1]]@Data$data)
    else inames <- colnames(object@Data$data)
    ind <- 1:length(inames)
    if(!is.numeric(item)) item <- ind[inames == item]
    rot <- list(x = rot[[1]], y = rot[[2]], z = rot[[3]])
    if(is.list(object)){
        if(object[[1]]@Model$nfact == 1L) degrees <- 0
    } else if(object@Model$nfact == 1L) degrees <- 0
    rotate <- if(is.null(dots$rotate)) 'none' else dots$rotate
    if(type == 'infoSE') par.settings <- c(par.settings,
                                           lattice::simpleTheme(col = c("#0080ff",'red'), lty = 1:2))
    if(!is.list(object) && any(object@Model$itemtype[item] %in% continuous_itemtypes()))
        return(crm_itemplot(object=object, item=item, type=type, theta_lim=theta_lim, npts=npts,
                            CE=CE, CEalpha=CEalpha, CEdraws=CEdraws, auto.key=auto.key,
                            par.strip.text=par.strip.text, par.settings=par.settings, ...))
    ret <- itemplot.internal(object=object, item=item, type=type, degrees=degrees, CE=CE,
                             CEalpha=CEalpha, CEdraws=CEdraws, drop.zeros=drop.zeros, rot=rot,
                             theta_lim=theta_lim, par.strip.text=par.strip.text,
                             par.settings=par.settings, auto.key=auto.key, npts=npts,
                             empirical_proportions=empirical_proportions, ...)
    if(!is.list(object) && object@Options$exploratory)
        ret$main <- paste0(ret$main, ' (rotate = \'', rotate, '\')')
    return(ret)
}
