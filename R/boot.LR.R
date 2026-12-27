#' Compare two models with a bootstrap likelihood-ratio test
#'
#' Tests whether a less restrictive model fits significantly better than a more restrictive one.
#' Instead of relying on a theoretical chi-squared distribution, new datasets are repeatedly
#' simulated from the more restrictive model, and both models are refitted to each of them to see how
#' large the improvement in fit would typically be by chance alone.
#'
#' The test can also be used when prior parameter distributions are included in either model. As both
#' models are fitted many times this function can be slow, so consider defining a
#' \code{\link{mirtCluster}} beforehand to run the computations in parallel.
#'
#' @aliases boot.LR
#' @param mod an estimated model object, more constrained than \code{mod2}
#' @param mod2 an estimated model object
#' @param R number of bootstrap datasets to generate
#' @param verbose logical; include additional information in the console?
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @return a p-value evaluating whether the more restrictive model fits significantly worse
#'   than the less restrictive model
#' @keywords parametric bootstrap
#' @export boot.LR
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @examples
#'
#' \donttest{
#'
#' # standard
#' dat <- expand.table(LSAT7)
#' mod1 <- mirt(dat, 1)
#' mod2 <- mirt(dat, 1, '3PL')
#'
#' # standard LR test
#' anova(mod1, mod2)
#'
#' }
#'
#' \dontrun{
#' # bootstrap LR test (run in parallel to save time)
#' if(interactive()) mirtCluster()
#' boot.LR(mod1, mod2, R=200)
#'
#' }
boot.LR <- function(mod, mod2, R = 1000, verbose=interactive()){
    stopifnot(is(mod, 'SingleGroupClass'))
    df1 <- extract.mirt(mod, 'df')
    df2 <- extract.mirt(mod2, 'df')
    if(df1 < df2){
        tmp <- mod
        mod <- mod2
        mod2 <- tmp
    }
    LR <- anova(mod, mod2)$X2[2L]
    results <- mySapply(1L:R, function(r, mod, mod2){
        # refit with the original estimation settings. The simulated data are not weighted
        refit <- function(dat, mod){
            settings <- refit_dots(refit_settings(mod),
                                   drop=c('survey.weights', 'survey.weights.type'))
            do.call(mirt::mirt, c(list(data=dat, model=extract.mirt(mod, 'model'), verbose=FALSE,
                                       technical=refit_technical(mod, list(warn=FALSE, message=FALSE,
                                                                           omp=FALSE))), settings))
        }
        while(TRUE){
            dat <- refit_simdata(mod)
            m0 <- refit(dat, mod)
            if(!extract.mirt(m0, 'converged')) next
            m1 <- refit(dat, mod2)
            if(!extract.mirt(m1, 'converged')) next
            lr0 <- anova(m0, m1)$X2[2L]
            # clearly negative values indicate a local maximum in the larger model, while those near
            # 0 are expected when the null hypothesis is on the boundary of the parameter space
            if(lr0 < -.1) next
            break
        }
        max(lr0, 0)
    }, progress=verbose, mod=mod, mod2=mod2)
    p <- (1 + sum(LR <= results, na.rm = TRUE)) / (1 + R)
    p
}
