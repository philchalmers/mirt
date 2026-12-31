#' Extract a single group from a multiple-group model
#'
#' Extracts one group from a model fitted with \code{\link{multipleGroup}}, or one latent class
#' from a mixture model, and returns it as a single-group model. This allows
#' functions that only support single-group models to be used on the group of interest.
#'
#' @aliases extract.group
#' @param x model object of class \code{'MultipleGroupClass'} or \code{'MixtureClass'}
#' @param group the name of the group to extract
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords extract
#' @seealso \code{\link{extract.item}}, \code{\link{extract.mirt}}
#' @export extract.group
#' @examples
#'
#' \donttest{
#' set.seed(12345)
#' a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
#' d <- matrix(rnorm(15,0,.7),ncol=1)
#' itemtype <- rep('2PL', nrow(a))
#' N <- 1000
#' dataset1 <- simdata(a, d, N, itemtype)
#' dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
#' dat <- rbind(dataset1, dataset2)
#' group <- c(rep('D1', N), rep('D2', N))
#' models <- 'F1 = 1-15'
#'
#' mod_configural <- multipleGroup(dat, models, group = group)
#' group.1 <- extract.group(mod_configural, 'D1') #extract first group
#' summary(group.1)
#' plot(group.1)
#' }
extract.group <- function(x, group){
    if(missing(x)) missingMsg('x')
    if(!is(x, 'MultipleGroupClass') && !is(x, 'MixtureClass'))
        stop('Model was not estimated with multipleGroup()', call.=FALSE)
    if(missing(group)) stop('Must specify group number or name', call.=FALSE)
    stopifnot(length(group) == 1L)
    groupNames <- extract.mirt(x, 'groupNames')
    if(is.character(group)){
        stopifnot(any(group == groupNames))
        group <- which(group == groupNames)
    }
    vals <- mod2values(x)
    vals <- vals[vals$group == groupNames[group], ]
    vals <- vals[vals$parname != 'PI',]
    dat <- extract.mirt(x, 'data')
    nfact <- extract.mirt(x, 'nfact')
    K <- extract.mirt(x, 'K')
    groupvec <- extract.mirt(x, 'group')
    mins <- extract.mirt(x, 'mins')
    # plot() and itemplot() pass mixture models with the class 'MultipleGroupClass'
    mixture <- is(x, 'MixtureClass') || identical(x@Options$odentype, 'mixture')
    pick <- if(mixture) rep(TRUE, length(groupvec)) else groupvec == groupNames[group]
    if(!any(pick)) pick <- rep(TRUE, nrow(dat))
    # reuse the original estimation settings for the selected group
    settings <- refit_settings(x)
    if(mixture) settings$dentype <- NULL
    if(is.list(settings$customGroup)) settings$customGroup <- settings$customGroup[[group]]
    if(!is.null(settings$survey.weights))
        settings$survey.weights <- settings$survey.weights[pick]
    settings$survey.strata <- settings$survey.strata[pick]
    settings$survey.clusters <- settings$survey.clusters[pick]
    model <- nfact
    if(!is.null(settings$BFACTOR)){
        # only the factor definitions are required, as the remainder is within the parameter table
        model <- extract.mirt(x, 'model')
        model$x <- model$x[!(gsub('\\s*\\[.*', '', model$x[ ,1L]) %in% mirt.model_keywords()), ,
                           drop=FALSE]
    }
    # a single node is sufficient if the original model did not use quadrature
    no_quad <- is.null(settings$quadpts) && is.null(x@Options$technical$customTheta)
    if(no_quad) settings$quadpts <- 1L
    technical <- refit_technical(x, list(customK=K))
    sv <- do.call(mirt::mirt, c(list(data=dat[pick, , drop=FALSE], model=model, pars='values',
                                     technical=technical), settings))
    sv$value <- vals$value
    sv$est <- vals$est
    constrain <- extract.mirt(x, 'constrain')
    constrain <- lapply(constrain, function(x) x - vals$parnum[1L] + 1L)
    if(length(constrain)){
        parnum <- sv$parnum
        for(i in length(constrain):1L)
            if(!all(constrain[[i]] %in% parnum)) constrain[[i]] <- NULL
    }
    technical <- c(technical, list(warn=FALSE, mins=mins))
    customPriorFun <- refit_prior(x, group)
    if(!is.null(customPriorFun)) technical$customPriorFun <- customPriorFun
    mod <- do.call(mirt::mirt, c(list(data=dat[pick, , drop=FALSE], model=model, pars=sv,
                                      technical=technical, TOL=NaN, constrain=constrain),
                                 settings))
    mod@Call <- match.call()
    mod@Data$labels <- x@Data$labels
    if(no_quad) mod@Options$quadpts <- NaN
    if(!is.null(customPriorFun)) # only required to evaluate the estimated histogram
        mod@Options$customPriorFun <- mod@Options$technical$customPriorFun <- NULL
    return(mod)
}
