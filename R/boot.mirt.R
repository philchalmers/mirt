#' Bootstrap standard errors for estimated models
#'
#' Computes standard errors by resampling the rows of the data with replacement and refitting the
#' model to each new sample. This is an alternative to the standard errors obtained with
#' \code{SE = TRUE} in \code{\link{mirt}}, and can also be used to study other quantities computed
#' from a fitted model (see \code{boot.fun}).
#'
#' Because the model is refitted many times this function can be slow, so it may help to run the
#' computations in parallel (e.g., using the \code{parallel} package; see
#' \code{\link[boot]{boot}}). By default, results are returned for the freely estimated parameters in
#' the order they appear in \code{mod2values(x)}, including parameters that were constrained to
#' be equal.
#'
#' The model is refitted with the settings used to estimate \code{x} (e.g., \code{quadpts},
#' \code{dentype}, and custom items), which can be replaced using \code{...}. Any
#' \code{survey.weights} and person covariates are resampled together with the rows of the data.
#' Persons are resampled individually, so the strata and clusters of a survey design are ignored.
#'
#' @aliases boot.mirt
#' @param x an estimated model object
#' @param R number of bootstrap samples to draw (passed to the \code{boot()} function)
#' @param technical technical arguments passed to estimation engine. See \code{\link{mirt}}
#'   for details
#' @param boot.fun an optional function that extracts the information of interest from each
#'   fitted model. Must be of the form \code{boot.fun(x)}, where \code{x} is the model fitted to
#'   the bootstrap sample, and must return a numeric vector. If omitted, the estimated
#'   parameters of the model are used
#' @param ... additional arguments to be passed on to \code{boot(...)} and mirt's
#'   estimation engine
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords bootstrapped standard errors
#' @export boot.mirt
#' @examples
#'
#' \donttest{
#'
#' # standard
#' mod <- mirt(Science, 1)
#' booted <- boot.mirt(mod, R=20)
#' plot(booted)
#' booted
#'
#' \dontrun{
#' #run in parallel using snow back-end using all available cores
#' mod <- mirt(Science, 1)
#' booted <- boot.mirt(mod, parallel = 'snow', ncpus = parallel::detectCores())
#' booted
#' }
#'
#' }
#'
#' \dontrun{
#' ####
#' # bootstrapped CIs for standardized factor loadings
#' boot.fun <- function(mod){
#'   so <- summary(mod, verbose=FALSE)
#'   as.vector(so$rotF)
#' }
#'
#' # test to see if it works before running
#' boot.fun(mod)
#'
#' # run
#' booted.loads <- boot.mirt(mod, boot.fun=boot.fun)
#' booted.loads
#'
#' }
boot.mirt <- function(x, R = 100, boot.fun = NULL, technical = NULL, ...){
    boot.draws <- function(orgdat, ind, boot.fun, npars, group, class, settings,
                           DTF = NULL, technical, ...) {
        ngroup <- length(unique(group))
        dat <- orgdat[ind, , drop=FALSE]
        rownames(dat) <- NULL
        g <- group[ind]
        if(length(unique(g)) != ngroup) return(rep(NA, npars))
        # the original estimation settings, where the weights and covariates follow the resampled rows
        if(!is.null(settings$survey.weights))
            settings$survey.weights <- settings$survey.weights[ind]
        if(!is.null(settings$covdata))
            settings$covdata <- settings$covdata[ind, , drop=FALSE]
        args <- c(list(data=dat, verbose=FALSE, SE=FALSE, technical=technical), settings)
        if(!is.null(g)) args$group <- g
        fun <- switch(class, MixedClass=mirt::mixedmirt, DiscreteClass=mirt::mdirt,
                      MultipleGroupClass=, MixtureClass=mirt::multipleGroup, mirt::mirt)
        mod <- try(do.call(fun, args))
        if(!is.null(DTF)){
            if(is(mod, 'try-error')) return(rep(NA, 4L))
            return(calc_DTFs(mod=mod, Theta = DTF$Theta, max_score = DTF$max_score, plot='none',
                             type=DTF$type))
        }
        if(is(mod, 'try-error') || !extract.mirt(mod, 'converged'))
            return(rep(NA, npars))
        ret <- boot.fun(mod)
        ret
    }

    if(missing(x)) missingMsg('x')
    if(x@Options$exploratory)
        warning('Note: bootstrapped standard errors for slope parameters in exploratory
                       models are not meaningful.', call.=FALSE)
    dat <- extract.mirt(x, 'data')
    class <- class(x)
    group <- if(class %in% c('MultipleGroupClass', 'DiscreteClass')) x@Data$group else NULL
    # reuse the original estimation settings, letting arguments supplied in ... take precedence
    settings <- refit_settings(x)
    if(!is.null(x@Data$survey_design)){
        message('boot.mirt() resamples persons, and therefore does not account for survey.strata ',
                'and survey.clusters')
        settings$survey.strata <- settings$survey.clusters <- NULL
    }
    settings$model <- x@Model$model
    settings$constrain <- if(length(x@Model$constrain)) x@Model$constrain
    settings$parprior <- if(length(x@Model$parprior)) x@Model$parprior
    if(is.null(technical)) technical <- list()
    technical$parallel <- FALSE
    technical <- refit_technical(x, technical)
    if(is.null(technical$nconstrain)) technical$nconstrain <- x@Model$nconstrain
    if(class == 'MixedClass'){
        fm <- x@Model$formulas
        settings$dentype <- settings$quadpts <- settings$method <- NULL
        settings <- c(settings, list(fixed=fm$fixed, random=fm$random, lr.fixed=fm$lr.fixed,
                                     lr.random=fm$lr.random, draws=1))
        if(length(x@Data$itemdesign)) settings$itemdesign <- x@Data$itemdesign
        if(length(x@Data$covdata)) settings$covdata <- x@Data$covdata
    } else if(class == 'DiscreteClass'){
        settings$quadpts <- NULL
        settings$customTheta <- technical$customTheta
        technical$customTheta <- NULL
        settings$structure <- x@Options$structure
        settings$item.Q <- x@Options$item.Q
    } else {
        settings$calcNull <- FALSE
        settings$draws <- 1
        settings$method <- x@Options$method
        if(class == 'MultipleGroupClass')
            settings$invariance <- extract.mirt(x, 'invariance')
        if(class == 'MixtureClass')
            settings$group <- rep('full', nrow(dat))
    }
    # start from the estimates so that the order of the latent classes is retained
    if(class %in% c('DiscreteClass', 'MixtureClass')){
        settings$pars <- mod2values(x)
        settings$constrain <- technical$nconstrain <- NULL
        # starting at the solution can trigger M-step warnings
        if(is.null(technical$warn)) technical$warn <- FALSE
    }
    # arguments for boot() stay in ..., while the remainder replace the original settings
    dots <- list(...)
    settings <- refit_dots(settings, dots[!(names(dots) %in% c(names(formals(boot::boot)), 'DTF'))])
    boot_args <- dots[names(dots) %in% c(names(formals(boot::boot)), 'DTF')]
    structure <- mod2values(x)
    longpars <- structure$value
    npars <- sum(structure$est)
    invariance <- extract.mirt(x, 'invariance')
    if(is.null(boot.fun)){
        boot.fun <- function(x){
            structure <- mod2values(x)
            longpars <- structure$value[structure$est]
            if(length(longpars) != npars) return(rep(NA, npars)) #in case intercepts dropped
            longpars
        }
    } else npars <- length(boot.fun(x))
    boots <- do.call(boot::boot, c(list(data=dat, statistic=boot.draws, R=R, npars=npars,
                                        class=class, group=group, settings=settings,
                                        technical=technical, boot.fun=boot.fun), boot_args))
    boots$call <- match.call()
    if(!is.null(DTF)) return(boots)
    names(boots$t0) <- paste(paste(structure$item[structure$est],
                             structure$parname[structure$est], sep='.'),
                             structure$parnum[structure$est], sep='_')
    return(boots)
}
