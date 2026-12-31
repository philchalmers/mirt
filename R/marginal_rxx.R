#' Marginal reliability implied by a model
#'
#' Computes a single value that summarizes how reliably a test is expected to measure the people in the
#' population, according to the fitted model (Thissen and Wainer, 2001). Unlike
#' \code{\link{empirical_rxx}}, no latent trait estimates are required. Only available for
#' unidimensional tests.
#'
#' @aliases marginal_rxx
#' @param mod an object of class \code{'SingleGroupClass'} or \code{'MultipleGroupClass'}
#' @param density a density function describing the latent trait distribution. Default assumes a
#'   normal distribution
#' @param ... additional arguments passed to the density function
#'
#' @return a single reliability estimate, generally between 0 and 1. When using the default normal
#'   density the mean and variance of the latent trait are taken from \code{mod}, unless \code{mean}
#'   or \code{sd} are supplied through \code{...}. For latent regression models the density is that of
#'   the whole sample, which includes the differences between people explained by the covariates.
#'   For multiple-group models a named vector with one estimate for each group, where each group uses
#'   its own item parameters, latent mean, and latent variance
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Thissen, D. and Wainer, H. (2001). Test Scoring. Lawrence Erlbaum Associates.
#'
#' @keywords reliability
#' @export marginal_rxx
#' @seealso \code{\link{empirical_rxx}}, \code{\link{extract.group}}, \code{\link{testinfo}}
#' @examples
#'
#'
#' dat <- expand.table(deAyala)
#' mod <- mirt(dat)
#'
#' # marginal estimate treating item parameters as known
#' marginal_rxx(mod)
#'
#' # compare to alpha
#' itemstats(dat)$overall$alpha
#'
#' \donttest{
#'
#' # empirical estimate (assuming the same prior)
#' fscores(mod, returnER = TRUE)
#'
#' # empirical rxx the alternative way, given theta scores and SEs
#' fs <- fscores(mod, full.scores.SE=TRUE)
#' head(fs)
#' empirical_rxx(fs)
#'
#' #############
#' # example demonstrating correlation attenuation
#'
#' theta <- rnorm(1000)
#' X <- theta + rnorm(1000, sd=2)
#' cor(X, theta)    # correlation without measurement error (what you want)
#'
#' # measured with a 10 item GRM test
#' nitems <- 10
#' a <- matrix(rlnorm(nitems,.2,.3))
#' diffs <- t(apply(matrix(runif(nitems*4, .3, 1), nitems), 1, cumsum))
#' diffs <- -(diffs - rowMeans(diffs))
#' d <- diffs + rnorm(nitems)
#' dat <- simdata(a, d, itemtype = 'graded', Theta=matrix(theta))
#'
#' # correlation with total score (attenuated)
#' cor(rowSums(dat), X)
#'
#' # fit single group model
#' mod <- mirt(dat)
#'
#' # EAP correlation (also attenuated)
#' fs <- fscores(mod)
#' cor(fs, X)
#'
#' # correction for attenuation, r_x.theta = r_x.theta.hat / sqrt(rxx_theta.hat)
#' (rxx <- marginal_rxx(mod))  # alternatively, could use empirical_rxx()
#' cor(fs, X) / sqrt(rxx)  # correction estimate
#' cor(X, theta)           # compare to true correlation
#'
#' #############
#' # multiple-group models return one estimate for each group
#'
#' group <- rep(c('G1', 'G2'), each = 500)
#' mod_mg <- multipleGroup(dat, 1, group = group,
#'                         invariance = c(colnames(dat), 'free_means', 'free_var'))
#' marginal_rxx(mod_mg)
#'
#' }
marginal_rxx <- function(mod, density = dnorm, ...){
    stopifnot(extract.mirt(mod, 'nfact') == 1L)
    if(is(mod, 'MultipleGroupClass'))
        return(sapply(extract.mirt(mod, 'groupNames'), function(group)
            marginal_rxx(extract.group(mod, group), density=density, ...)))
    stopifnot(is(mod, 'SingleGroupClass'))
    cfs <- coef(mod, simplify=TRUE)
    var_theta <- as.vector(cfs$cov)
    dots <- list(...)
    limits <- c(-Inf, Inf)
    if(has_lr_population(mod) && identical(density, dnorm) && !length(dots)){
        # total variance of the latent trait: residual variance plus variance of the predictions
        pop <- lr_population(mod)
        sigma <- sqrt(var_theta)
        var_theta <- var_theta + sum(pop$w * (pop$mus - sum(pop$w * pop$mus))^2)
        limits <- range(pop$mus) + c(-10, 10) * sigma
        density <- function(theta)
            rowSums(sapply(seq_along(pop$w), function(i) pop$w[i] * dnorm(theta, pop$mus[i], sigma)))
    } else if(identical(density, dnorm)){
        if(is.null(dots$mean)) dots$mean <- as.vector(cfs$means)
        if(is.null(dots$sd)) dots$sd <- sqrt(var_theta)
        # the density is negligible outside of this range, where the information of count items
        # cannot be computed accurately
        limits <- dots$mean + c(-10, 10) * dots$sd
    }
    fn <- function(theta){
        TI <- testinfo(mod, matrix(theta))
        TI / (TI + 1/var_theta) * do.call(density, c(list(theta), dots))
    }
    integrate(fn, lower = limits[1L], upper = limits[2L])$value
}
