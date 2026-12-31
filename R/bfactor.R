#' Fit bifactor, testlet, and two-tier models
#'
#' Fits models in which each item measures a general trait along with, at most, one specific factor.
#' This structure is common when groups of items share something in addition to the main
#' trait of interest, such as a set of questions about the same reading passage (a testlet).
#' In a bifactor model there is one general factor, while in a two-tier model there may be several
#' (possibly correlated) general factors.
#'
#' These models can also be fitted with \code{\link{mirt}}, but \code{bfactor} is much faster and more
#' accurate when there are several specific factors. This is because the required
#' computations only depend on the number of general factors, no matter how many specific
#' factors are included.
#'
#' The fitted model can be used with the same functions as those from \code{\link{mirt}},
#' such as \code{coef()}, \code{summary()}, \code{anova()}, and \code{\link{fscores}}. See
#' \code{\link{mirt}} for more details regarding the estimation.
#'
#' @section Technical details:
#'
#' \code{bfactor} uses the dimension reduction approach by
#' Gibbons and Hedeker (1992), Gibbons et al. (2007), and Cai (2010). The specific factors are
#' assumed to be uncorrelated with all other factors and have a fixed variance of 1, while the
#' variances and covariances of the general factors can be estimated. Hence, the covariance matrix has
#' the form
#'
#' \deqn{\Sigma_{two-tier} = \left(\begin{array}{cc} G & 0 \\ 0 & diag(S) \end{array} \right)}
#'
#' where \eqn{G} contains the general factors and \eqn{S} the specific factors. The bifactor model is
#' the special case where \eqn{G} is a 1x1 matrix. The number of dimensions required in the
#' numerical integration is only \eqn{ncol(G) + 1} (e.g., 2 for the bifactor model).
#'
#' For multiple-group models only the means and variances of the general factors
#' should be freed, since the specific factors are not treated independently in the
#' dimension reduction approach.
#'
#' @return function returns an object of class \code{SingleGroupClass}
#'   (\link{SingleGroupClass-class}) or \code{MultipleGroupClass}(\link{MultipleGroupClass-class}).
#'
#' @aliases bfactor
#' @param data a \code{matrix} or \code{data.frame} that consists of
#'   numerically ordered data, organized in the form of integers,
#'   with missing data coded as \code{NA}. Logical and factor responses are
#'   also accepted (see \code{\link{mirt}})
#' @param model a numeric vector specifying which specific factor each item belongs to.
#'   For example, in a 4 item test with two specific factors, if the first
#'   specific factor affects the first two items and the second specific factor
#'   the last two, then the vector is \code{c(1,1,2,2)}. For items that are only affected
#'   by the general factor(s) use \code{NA}. The specific factors are named with
#'   the letter 'S' followed by their number (e.g., \code{S1})
#'
#'   Alternatively, input can be specified using the \code{\link{mirt.model}} syntax with the
#'   restriction that each item must load on exactly one specific factor (or no specific factors,
#'   if it is only predicted by the general factor specified in \code{model2})
#'
#'   IMPORTANT: Additional model information (e.g., keywords such as
#'   \code{CONSTRAIN}, \code{MEAN}, etc) must be specified in the \code{model2} input
#'   instead of this specification
#' @param model2 the structure of the general factor(s), given as a string using the
#'   \code{\link{mirt.model}} syntax or an object returned by this function. By default
#'   a single general factor affecting all items is used (i.e., the bifactor model)
#' @param group a factor, character, or numeric variable indicating group membership used for multiple group analyses
#' @param quadpts number of quadrature nodes per dimension. The defaults are the same as in
#'   \code{\link{mirt}}, but based on the reduced number of
#'   dimensions (e.g., a bifactor model only has 2 dimensions)
#' @param invariance see \code{\link{multipleGroup}} for details. Note that the specific factor
#'   variances and means are kept fixed
#' @param nruns number of times the model should be fit to the data using different random starting
#'   values. See \code{\link{mirt}} for details
#' @param return_max logical; when \code{nruns > 1}, return only the model with the highest
#'   log-likelihood (or log-posterior when priors are used)? If FALSE, returns a list of all the
#'   estimated objects
#' @param GenRandomPars see \code{\link{mirt}} for details
#' @param verbose see \code{\link{mirt}} for details
#' @param technical see \code{\link{mirt}} for details
#' @param ... additional arguments to be passed to the estimation engine. See \code{\link{mirt}}
#'   for more details and examples
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @seealso \code{\link{mirt}}
#' @references
#'
#' Cai, L. (2010). A two-tier full-information item factor analysis model with applications.
#' \emph{Psychometrika, 75}, 581-612.
#'
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Bradlow, E.T., Wainer, H., & Wang, X. (1999). A Bayesian random effects model for testlets.
#' \emph{Psychometrika, 64}, 153-168.
#'
#' Gibbons, R. D., & Hedeker, D. R. (1992). Full-information Item Bi-Factor
#' Analysis. \emph{Psychometrika, 57}, 423-436.
#'
#' Gibbons, R. D., Darrell, R. B., Hedeker, D., Weiss, D. J., Segawa, E., Bhaumik, D. K.,
#' Kupfer, D. J., Frank, E., Grochocinski, V. J., & Stover, A. (2007).
#' Full-Information item bifactor analysis of graded response data.
#' \emph{Applied Psychological Measurement, 31}, 4-19.
#'
#' Wainer, H., Bradlow, E.T., & Wang, X. (2007). Testlet response theory and its applications.
#' New York, NY: Cambridge University Press.
#'
#' @keywords models
#' @export bfactor
#' @examples
#'
#' \donttest{
#'
#' ### load SAT12 and compute bifactor model with 3 specific factors
#' data(SAT12)
#' data <- key2binary(SAT12,
#'   key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#' specific <- c(2,3,2,3,3,2,1,2,1,1,1,3,1,3,1,2,1,1,3,3,1,1,3,1,3,3,1,3,2,3,1,2)
#' mod1 <- bfactor(data, specific)
#' summary(mod1)
#' itemplot(mod1, 18, drop.zeros = TRUE) #drop the zero slopes to allow plotting
#'
#' # complete factor score predictions (general + specific factors)
#' eaps <- fscores(mod1)
#'
#' # factor score predictions for general factors only (more accurate due
#' # to lower dimensional integration)
#' eaps_gen <- fscores(mod1, method = 'EAP_general')
#' head(cbind(eaps_gen, NA, eaps))
#'
#' # similar EAP estimates, but with respect to sum-scores
#' fscores(mod1, method = 'EAPsum_2.0', full.scores=FALSE)
#'
#' # alternative model definition via ?mirt.model syntax
#' specific2 <- "S1 = 7,9,10,11,13,15,17,18,21,22,24,27,31
#'               S2 = 1,3,6,8,16,29,32
#'               S3 = 2,4,5,12,14,19,20,23,25,26,28,30"
#' mod2 <- bfactor(data, specific2)
#' anova(mod1, mod2) # same
#'
#' # also equivalent using item names instead (not run)
#' specific3 <- "S1 = Item.7, Item.9, Item.10, Item.11, Item.13, Item.15,
#'                 Item.17, Item.18, Item.21, Item.22, Item.24, Item.27, Item.31
#'               S2 = Item.1, Item.3, Item.6, Item.8, Item.16, Item.29, Item.32
#'               S3 = Item.2, Item.4, Item.5, Item.12, Item.14, Item.19,
#'                 Item.20, Item.23, Item.25, Item.26, Item.28, Item.30"
#' # mod3 <- bfactor(data, specific3)
#' # anova(mod1, mod2, mod3)  # all same
#'
#' ### Try with fixed guessing parameters added
#' guess <- rep(.1,32)
#' mod2 <- bfactor(data, specific, item_args = list(guess = guess))
#' coef(mod2)
#' anova(mod1, mod2)
#'
#' ## don't estimate specific factor for item 32
#' specific[32] <- NA
#' mod3 <- bfactor(data, specific)
#' anova(mod3, mod1)
#'
#' # same, but with syntax (not run)
#' specific3 <- "S1 = 7,9,10,11,13,15,17,18,21,22,24,27,31
#'               S2 = 1,3,6,8,16,29
#'               S3 = 2,4,5,12,14,19,20,23,25,26,28,30"
#' # mod3b <- bfactor(data, specific3)
#' # anova(mod3b)
#'
#'
#' }
#'
#' \dontrun{
#' #########
#' # mixed itemtype example
#'
#' # simulate data
#' a <- matrix(c(
#' 1,0.5,NA,
#' 1,0.5,NA,
#' 1,0.5,NA,
#' 1,0.5,NA,
#' 1,0.5,NA,
#' 1,0.5,NA,
#' 1,0.5,NA,
#' 1,NA,0.5,
#' 1,NA,0.5,
#' 1,NA,0.5,
#' 1,NA,0.5,
#' 1,NA,0.5,
#' 1,NA,0.5,
#' 1,NA,0.5),ncol=3,byrow=TRUE)
#'
#' d <- matrix(c(
#' -1.0,NA,NA,
#' -1.5,NA,NA,
#'  1.5,NA,NA,
#'  0.0,NA,NA,
#' 2.5,1.0,-1,
#' 3.0,2.0,-0.5,
#' 3.0,2.0,-0.5,
#' 3.0,2.0,-0.5,
#' 2.5,1.0,-1,
#' 2.0,0.0,NA,
#' -1.0,NA,NA,
#' -1.5,NA,NA,
#'  1.5,NA,NA,
#'  0.0,NA,NA),ncol=3,byrow=TRUE)
#' items <- rep('2PL', 14)
#' items[5:10] <- 'graded'
#'
#' sigma <- diag(3)
#' dataset <- simdata(a,d,5000,itemtype=items,sigma=sigma)
#' itemstats(dataset)
#'
#' specific <- "S1 = 1-7
#'              S2 = 8-14"
#' simmod <- bfactor(dataset, specific)
#' coef(simmod, simplify=TRUE)
#' }
#'
#' \donttest{
#'
#'
#' #########
#' # General testlet response model (Wainer, 2007)
#'
#' # simulate data
#' set.seed(1234)
#' a <- matrix(0, 12, 4)
#' a[,1] <- rlnorm(12, .2, .3)
#' ind <- 1
#' for(i in 1:3){
#'    a[ind:(ind+3),i+1] <- a[ind:(ind+3),1]
#'    ind <- ind+4
#' }
#' print(a)
#' d <- rnorm(12, 0, .5)
#' sigma <- diag(c(1, .5, 1, .5))
#' dataset <- simdata(a,d,2000,itemtype=rep('2PL', 12),sigma=sigma)
#' itemstats(dataset)
#'
#' # estimate by applying constraints and freeing the latent variances
#' specific <- "S1 = 1-4
#'              S2 = 5-8
#'              S3 = 9-12"
#' model <- "G = 1-12
#'           CONSTRAIN = (1, a1, a2), (2, a1, a2), (3, a1, a2), (4, a1, a2),
#'             (5, a1, a3), (6, a1, a3), (7, a1, a3), (8, a1, a3),
#'             (9, a1, a4), (10, a1, a4), (11, a1, a4), (12, a1, a4)
#'           COV = S1*S1, S2*S2, S3*S3"
#'
#' simmod <- bfactor(dataset, specific, model)
#' coef(simmod, simplify=TRUE)
#'
#' # Constrained testlet model (Bradlow, 1999)
#' model2 <- "G = 1-12
#'           CONSTRAIN = (1, a1, a2), (2, a1, a2), (3, a1, a2), (4, a1, a2),
#'             (5, a1, a3), (6, a1, a3), (7, a1, a3), (8, a1, a3),
#'             (9, a1, a4), (10, a1, a4), (11, a1, a4), (12, a1, a4),
#'             (GROUP, COV_22, COV_33, COV_44)
#'           COV = S1*S1, S2*S2, S3*S3"
#'
#' simmod2 <- bfactor(dataset, specific, model2)
#' coef(simmod2, simplify=TRUE)
#' anova(simmod2, simmod)
#'
#'
#' }
#'
#' \dontrun{
#' #########
#' # Two-tier model
#'
#' # simulate data
#' set.seed(1234)
#' a <- matrix(c(
#'   1,0,0.5,NA,NA,
#'   1,0,0.5,NA,NA,
#'   1,0,0.5,NA,NA,
#'   1,0,0.5,NA,NA,
#'   1,0,0.5,NA,NA,
#'   1,0,NA,0.5,NA,
#'   1,0,NA,0.5,NA,
#'   1,0,NA,0.5,NA,
#'   0,1,NA,0.5,NA,
#'   0,1,NA,0.5,NA,
#'   0,1,NA,0.5,NA,
#'   0,1,NA,NA,0.5,
#'   0,1,NA,NA,0.5,
#'   0,1,NA,NA,0.5,
#'   0,1,NA,NA,0.5,
#'   0,1,NA,NA,0.5),ncol=5,byrow=TRUE)
#'
#' d <- matrix(rnorm(16))
#' items <- rep('2PL', 16)
#'
#' sigma <- diag(5)
#' sigma[1,2] <- sigma[2,1] <- .4
#' dataset <- simdata(a,d,2000,itemtype=items,sigma=sigma)
#' itemstats(dataset)
#'
#' specific <- "S1 = 1-5
#'              S2 = 6-11
#'              S3 = 12-16"
#' model <- '
#'     G1 = 1-8
#'     G2 = 9-16
#'     COV = G1*G2'
#'
#' # quadpts dropped for faster estimation, but not as precise
#' simmod <- bfactor(dataset, specific, model, quadpts = 15, TOL = 1e-3)
#' coef(simmod, simplify=TRUE)
#' summary(simmod)
#' itemfit(simmod, QMC=TRUE)
#' M2(simmod, QMC=TRUE)
#' residuals(simmod, QMC=TRUE)
#'
#' # EAP predictions for all factors (high dimensional)
#' eaps_all <- fscores(simmod, QMC=TRUE, quadpts=50000)
#' head(eaps_all)
#' maps <- fscores(simmod, method = 'MAP')
#' head(maps)
#'
#' ######
#' # Multiple-group bifactor example from Cai, Yang, Hansen (2011)
#'
#' # Table 1 info from Cai, Yang, and Hansen (2011)
#' intercept <- c(1, .25, -.25, -1, 1, .25, -.25, -1,1,
#'                .25, -.25, -1,1, .25, -.25, -1)
#' theta0 <- c(1, 1.4,1.7,2,
#'             1.4,1.7,2,1,
#'             1.7,2,1,1.4,
#'             2, 1, 1.4, 1.7)
#' thetan <- c(.8,1.5,1.2,1,
#'             1,.8,1.5,1.2,
#'             1.2,1,.8,1.5,
#'             1.5,1.2,1,.8)
#' thetaN <- matrix(0, 16, 4)
#' thetaN[1:4, 1] <- thetan[1:4]
#' thetaN[1:4+4, 2] <- thetan[1:4+4]
#' thetaN[1:4+8, 3] <- thetan[1:4+8]
#' thetaN[1:4+12, 4] <- thetan[1:4+12]
#'
#' as <- cbind(theta0, thetaN)
#' as
#'
#' # data generation for focal group in publication does not have response
#' # for items 13-16. However, full-data approach presented first
#' N <- 1000
#' itemtype <- '2PL'
#' gmeans <- c(1, -.5, 0, .5, 0)
#' sigma <- diag(c(.8, 1.2, 1.5, 1, 1))
#'
#' datG1 <- simdata(as, intercept, N=N, itemtype='2PL')
#' datG2 <- simdata(as, intercept, N=N, itemtype='2PL',
#'   mu = gmeans, sigma = sigma)
#'
#' dat <- rbind(datG1, datG2)
#' group <- rep(c('G1', 'G2'), each=N)
#'
#' specific <- "S1 = 1-4
#'              S2 = 5-8
#'              S3 = 9-12
#'              S4 = 13-16"
#'
#' mod <- bfactor(dat, specific, group=group, SE=TRUE,
#'   invariance=c('free_means', 'free_vars', colnames(dat)))
#' coef(mod, simplify=TRUE)
#'
#' # DIF testing for general dimension only with likelihood ratio tests (not run)
#' if(FALSE){
#'   mirtCluster()  # allocate computing cores
#'   DIF(mod, which.par=c('a1', 'd'), scheme='drop')
#' }
#'
#' ## same analysis, however items 13:16 do not exist in the focal group
#' datG2[,13:16] <- NA    # use this to match publication
#' dat <- rbind(datG1, datG2)
#' head(dat)
#' tail(dat)
#'
#' # specify mean/cov structure explicitly
#' model2 <- "G = 1-16
#'            MEAN [G2] = G, S1, S2, S3
#'            COV [G2] = G*G, S1*S1, S2*S2, S3*S3"
#'
#' mod2 <- bfactor(dat, specific, model2, group=group, invariance=colnames(dat))
#' coef(mod2, simplify=TRUE)
#'
#' }
#'
bfactor <- function(data, model, model2 = paste0('G = 1-', ncol(data)),
                    group = NULL, quadpts = NULL, invariance = '',
                    nruns = 1, return_max = TRUE, GenRandomPars = FALSE,
                    verbose = TRUE, technical = list(), ...)
{
    Call <- match.call()
    dots <- list(...)
    check_dots(names(dots), 'bfactor', technical)
    if(!is.null(dots$dentype))
        stop('bfactor does not currently support changing the dentype input', call.=FALSE)
    if(!is.null(dots$method))
        stop('method cannot be changed for bifactor models', call.=FALSE)
    if(!is.null(dots$formula))
        stop('bfactor does not currently support latent regression models', call.=FALSE) #TODO
    if(missing(model)) missingMsg('model')
    if(is.character(model))
        model <- mirt.model(model, itemnames=colnames(data))
    if(is(model, 'mirt.model')){
        tmp <- rep(NA, ncol(data))
        toparse <- model$x
        toparse <- toparse[sapply(toparse[,1], \(x)
                                  !any(sapply(mirt.model_keywords(), \(y) grepl(y,x)))), 2]
        toparse <- replace_dash(toparse)
        loads <- lapply(toparse, \(x) as.integer(strsplit(x, split=',')[[1L]]))
        stopifnot("bifactor model specific loadings not unique; please fix" =
                      all(table(do.call(c, loads)) == 1L))
        for(i in 1L:length(loads)) tmp[loads[[i]]] <- i
        model <- tmp
    }
    if(!is.numeric(model))
        stop('model must be a numeric vector', call.=FALSE)
    if(is.numeric(model))
        if(length(model) != ncol(data))
            stop('length of model must equal the number of items', call.=FALSE)
    uniq_vals <- sort(na.omit(unique(model)))
    specific <- model
    for(i in seq_len(length(uniq_vals)))
        specific[uniq_vals[i] == model & !is.na(model)] <- i
    nspec <- length(uniq_vals)
    if(is.character(model2)){
        tmp <- any(sapply(colnames(data), grepl, x=model2))
        model2 <- mirt.model(model2, itemnames = if(tmp) colnames(data) else NULL)
    }
    if(!is(model2, 'mirt.model'))
        stop('model2 must be an appropriate second-tier model', call.=FALSE)
    model <- bfactor2mod(specific, ncol(data))
    model$x <- rbind(model2$x, model$x)
    attr(model, 'nspec') <- nspec
    attr(model, 'specific') <- specific
    if(is.null(group)) group <- rep('all', nrow(data))
    if(nruns > 1) GenRandomPars <- TRUE
    estimate_nruns(function(technical)
        ESTIMATION(data=data, model=model, group=group,
                   method='EM', quadpts=quadpts,
                   BFACTOR = TRUE, invariance=invariance, GenRandomPars=GenRandomPars,
                   technical=technical, verbose=verbose && nruns == 1, ...),
        nruns=nruns, return_max=return_max, Call=Call, technical=technical, pars=dots$pars,
        verbose=verbose)
}
