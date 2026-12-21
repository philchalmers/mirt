#' Compute factor score estimates (a.k.a, ability estimates, latent trait estimates, etc)
#'
#' Computes MAP, EAP, ML (Embretson & Reise, 2000), EAP for sum-scores (Thissen et al., 1995),
#' or WLE (Warm, 1989) factor scores with a multivariate normal
#' prior distribution using equally spaced quadrature. EAP scores for models with more than
#' three factors are generally not recommended since the integration grid becomes very large,
#' resulting in slower estimation and less precision if the \code{quadpts} are too low.
#' Therefore, MAP scores should be used instead of EAP scores for higher dimensional models.
#' Multiple imputation variants are possible for each estimator if a parameter
#' information matrix was computed, which are useful if the sample size/number of items were small.
#' As well, if the model contained latent regression predictors this information will
#' be used in computing MAP and EAP estimates (for these models, \code{full.scores=TRUE}
#' will always be used). Finally, plausible value imputation is also available, and will also account
#' for latent regression predictor effects.
#'
#' The function will return either a table with the computed scores and standard errors,
#' the original data matrix with scores appended to the rightmost column, or the scores only. By
#' default the latent means and covariances are determined from the estimated object,
#' though these can be overwritten. Iterative estimation methods can be estimated
#' in parallel to decrease estimation times if a \code{\link{mirtCluster}} object is available.
#'
#' If the input object is a discrete latent class object estimated from \code{\link{mdirt}}
#' then the returned results will be with respect to the posterior classification for each
#' individual. The method inputs for \code{'DiscreteClass'} objects may only be \code{'EAP'},
#' for posterior classification of each response pattern, \code{'EAPsum'} and \code{'EAPsum_2.0'}
#' for posterior classification based on the raw sum-score (\code{'EAPsum_2.0'} results in marginal
#' estimates of the primary dimensions only using the 2.0 algorithm described by Cai, 2015).
#' For more information on these algorithms refer to
#' the \code{mirtCAT} package and the associated JSS paper (Chalmers, 2016).
#'
#'
#' @aliases fscores
#' @param object a computed model object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{DiscreteClass}
#' @param full.scores if \code{FALSE} then a summary table with factor scores
#'   for each unique pattern is displayed as a formatted \code{matrix} object.
#'   Otherwise, a matrix of factor scores for each response pattern in the data
#'   is returned (default)
#' @param rotate prior rotation to be used when estimating the factor scores. See
#'   \code{\link{summary-method}} for details. If the object is not an exploratory model
#'   then this argument is ignored
#' @param Target target rotation; see \code{\link{summary-method}} for details
#' @param EAPsum.scores logical; include the model-implied expected values and variance for the item
#'   and total scores when using \code{method = 'EAPsum'} or \code{method = 'EAPsum_2.0'}
#'   with \code{full.scores=FALSE}?
#'   This information is included in the hidden \code{'fit'} attribute which
#'   can be extracted via \code{attr(., 'fit')} for later use
#' @param plausible.draws number of plausible values to draw for future researchers
#'   to perform secondary analyses of the latent trait scores. Typically used in conjunction
#'   with latent regression predictors (see \code{\link{mirt}} for details), but can
#'   also be generated when no predictor variables were modelled. If \code{plausible.draws}
#'   is greater than 0 a list of plausible values will be returned
#' @param plausible.type type of plausible values to obtain. Can be either \code{'normal'} (default)
#'   to use a normal approximation based on the ACOV matrix, or \code{'MH'} to obtain Metropolis-Hastings
#'   samples from the posterior (silently passes object to \code{\link{mirt}}, therefore arguments like
#'   \code{technical} can be supplied to increase the number of burn-in draws and discarded samples).
#'   For mixture models (\code{dentype = 'mixture-k'}) only \code{'normal'} is available: each
#'   draw first samples the latent class from its posterior class probabilities, and then
#'   samples from a normal approximation to the class-conditional posterior. For models with
#'   continuous \code{'crm'} items, \code{'MH'} instead draws exactly from the (unidimensional)
#'   posterior by inverse-CDF sampling on the quadrature grid
#' @param item_weights a user-defined weight vector used in the likelihood expressions
#'   to add more/less weight for a given observed response. Default is a vector of 1's,
#'   indicating that all the items receive the same weight
#' @param method type of factor score estimation method. Can be:
#' \itemize{
#'     \item \code{"EAP"} for the expected a-posteriori (default). For models fit using
#'       \code{\link{mdirt}} this will return the posterior classification probabilities
#'     \item \code{"EAP_general"} for the expected a-posteriori estimates using dimension reduction
#'       to obtain estimates of the general factor(s) only (Gibbons, et al., 2007). This is generally
#'       more accurate than the \code{'EAP'} approach as the dimensions to integrate are reduced to the
#'       number of general factors plus one, and therefore higher number of quadrature nodes can be used
#'       (see \code{quadpts} for the defaults. For a bifactor model, for example,
#'       this method requires exactly 2 dimensions). Model must have been fit using \code{\link{bfactor}}
#'     \item \code{"MAP"} for the maximum a-posteriori (i.e, Bayes modal)
#'     \item \code{"ML"} for maximum likelihood. Response patterns with no finite ML estimate
#'       (e.g., all lowest or all highest categories, after accounting for negative slopes) return
#'       \code{-Inf} or \code{Inf} with \code{NA} standard errors
#'     \item \code{"WLE"} or \code{"WML"} for weighted maximum-likelihood estimation
#'     \item \code{"EAPsum"} and \code{"EAPsum_2.0"} for the expected a-posteriori for each sum
#'       score (the latter is relevant for bifactor models)
#'     \item \code{"plausible"} for a single plausible value imputation for each case.
#'       This is equivalent to setting \code{plausible.draws = 1}
#'     \item \code{"classify"} for the posteriori classification probabilities (only
#'       applicable when the input model was of class \code{MixtureClass})
#'  }
#' @param expected.info logical; instead of using the observed information when
#'   \code{method = 'ML'} or \code{method = 'WLE'} use the expected information computed via
#'   \code{\link{testinfo}}? Only currently supported for unidimensional models
#' @param quadpts number of quadrature to use per dimension. If not specified, a suitable
#'   one will be created which decreases as the number of dimensions increases
#'   (and therefore for estimates such as EAP, will be less accurate). This is determined from
#'   the switch statement
#'   \code{quadpts <- switch(as.character(nfact), '1'=121, '2'=61, '3'=31, '4'=19, '5'=11, '6'=7, 5)}
#' @param theta_lim lower and upper range to evaluate latent trait integral for each dimension. If
#'   omitted, a range will be generated automatically based on the number of dimensions
#' @param max_theta the maximum/minimum value any given factor score estimate will achieve using
#'   any modal estimator method (e.g., MAP, WLE, ML). ML estimates that reach this bound are
#'   treated as diverging and returned as \code{-Inf} or \code{Inf}
#' @param mean a vector for custom latent variable means. If NULL, the default for 'group' values
#'   from the computed mirt object will be used
#' @param cov a custom matrix of the latent variable covariance matrix. If NULL, the default for
#'   'group' values from the computed mirt object will be used
#' @param covdata when latent regression model has been fitted, and the \code{response.pattern}
#'   input is used to score individuals, then this argument is used to include the latent regression
#'   covariate terms for each row vector supplied to \code{response.pattern}
#' @param MI a number indicating how many multiple imputation draws to perform. Default is 0,
#'   indicating that no MI draws will be performed
#' @param use_dentype_estimate logical; if the density of the latent trait was estimated in the model
#'   (e.g., via Davidian curves or empirical histograms), should this information be used to compute
#'   the latent trait estimates? Only applicable for EAP-based estimates (EAP, EAPsum, and plausible),
#'   and for MAP with empirical histogram models (\code{dentype = 'EH'} or \code{'EHW'})
#' @param response.pattern an optional argument used to calculate the factor scores and standard
#'   errors for a given response vector or matrix/data.frame. Not supported for
#'   \code{MultipleGroupClass} objects; extract the desired group first with
#'   \code{\link{extract.group}} and pass that object instead
#' @param append_response.pattern logical; should the inputs from \code{response.pattern} also be
#'   appended to the factor score output?
#' @param na.rm logical; remove rows with any missing values? This is generally not required due to
#'   the nature of computing factors scores, however for the "EAPsum" method this may be necessary
#'   to ensure that the sum-scores correspond to the same composite score
#' @param returnER logical; return empirical reliability (also known as marginal reliability)
#'   estimates as a numeric values?
#' @param T_as_X logical; should the observed variance be equal to
#'   \code{var(X) = var(T) + E(E^2)} or \code{var(X) = var(T)} when computing
#'   empirical reliability estimates? Default (\code{FALSE}) uses the former
#' @param return.acov logical; return a list containing covariance matrices instead of factors
#'   scores? \code{impute = TRUE} not supported with this option
#' @param start a matrix of starting values to use for iterative estimation methods. Default
#'   will start at a vector of 0's for each response pattern, or will start at the EAP
#'   estimates (unidimensional models only). Must be in the form that matches
#'   \code{full.scores = FALSE} (mostly used in the \code{mirtCAT} package)
#' @param full.scores.SE logical; when \code{full.scores == TRUE}, also return the
#'   standard errors associated with each respondent? Default is \code{FALSE}
#' @param verbose logical; print verbose output messages?
#' @param QMC logical; use quasi-Monte Carlo integration? If \code{quadpts} is omitted the
#'   default number of nodes is 5000
#' @param QMC.type see \code{\link{mirt}} for details
#' @param AQ logical; compute \code{method = 'EAP'} estimates with adaptive Gauss-Hermite
#'   quadrature? Each response pattern then gets its own grid, first centred at the
#'   posterior mode and scaled by the curvature there, and then moved to the posterior mean
#'   and scaled by the posterior covariance until both settle (Naylor and Smith, 1982;
#'   Schilling and Bock, 2005). This gives accurate EAP estimates and standard errors with
#'   few nodes, so it is well suited to multidimensional models. \code{quadpts} is then
#'   the number of nodes per dimension, with default
#'   \code{switch(as.character(nfact), '1'=21, '2'=11, '3'=7, '4'=5, '5'=4, 3)}.
#'   Only available for Gaussian latent traits without latent regression effects
#' @param custom_den a function used to define the integration density (if required). The NULL default
#'   assumes that the multivariate normal distribution with the 'GroupPars' hyper-parameters are
#'   used. At the minimum must be of the form:
#'
#'   \code{function(Theta, ...)}
#'
#'   where Theta is a matrix of latent trait values (will be a grid of values
#'   if \code{method == 'EAPsum'} or \code{method == 'EAP'}, otherwise Theta will have only 1 row).
#'   Additional arguments may included and are caught through the \code{fscores(...)} input. The
#'   function \emph{must} return a numeric vector of density weights (one for each row in Theta)
#' @param custom_theta a matrix of custom integration nodes to use instead of the default, where
#'   each column corresponds to the respective dimension in the model
#' @param min_expected when computing goodness of fit tests when \code{method = 'EAPsum'}, this value is used
#'   to collapse across the conditioned total scores until the expected values are greater than this value. Note
#'   that this only affect the goodness of fit tests and not the returned EAP for sum scores table
#' @param ... additional arguments to be passed to \code{nlm}
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @keywords factor.scores
#' @seealso \code{\link{averageMI}}
#' @export fscores
#' @references
#'
#' Cai, L. (2015). Lord–Wingersky algorithm version 2.0 for hierarchical item
#' factor models with applications in test scoring, scale alignment, and model fit testing.
#' \emph{Psychometrika, 80}(2), 535–559.
#'
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Chalmers, R. P. (2016). Generating Adaptive and Non-Adaptive Test Interfaces for
#' Multidimensional Item Response Theory Applications. \emph{Journal of Statistical Software, 71}(5),
#' 1-39. \doi{10.18637/jss.v071.i05}
#'
#' Embretson, S. E. & Reise, S. P. (2000). Item Response Theory for Psychologists. Erlbaum.
#'
#' Gibbons. R. D., Bock, R. D., Hedeker, D., et al. (2007). Full-Information item bifactor
#' analysis of graded response data. \emph{Applied Psychological Measurement, 31}(1), 4-19.
#'
#' Naylor, J. C. & Smith, A. F. M. (1982). Applications of a method for the efficient
#' computation of posterior distributions. \emph{Applied Statistics, 31}(3), 214-225.
#'
#' Schilling, S. & Bock, R. D. (2005). High-dimensional maximum marginal likelihood item factor
#' analysis by adaptive quadrature. \emph{Psychometrika, 70}(3), 533-555.
#'
#' Thissen, D., Pommerich, M., Billeaud, K., & Williams, V. S. L. (1995).
#' Item Response Theory for Scores on Tests Including Polytomous Items with Ordered Responses.
#' \emph{Applied Psychological Measurement, 19}, 39-49.
#'
#' Warm, T. A. (1989). Weighted likelihood estimation of ability in item response theory.
#' \emph{Psychometrika, 54}, 427-450.
#'
#' @examples
#'
#' mod <- mirt(Science)
#' tabscores <- fscores(mod, full.scores = FALSE)
#' head(tabscores)
#'
#' # convert scores into expected total score information with 95% CIs
#' E.total <- expected.test(mod, Theta=tabscores[,'F1'])
#' E.total_2.5 <- expected.test(mod, Theta=tabscores[,'F1'] +
#'                                        tabscores[,'SE_F1'] * qnorm(.05/2))
#' E.total_97.5 <- expected.test(mod, Theta=tabscores[,'F1'] +
#'                                        tabscores[,'SE_F1'] * qnorm(1-.05/2))
#'
#' data.frame(Total_score=rowSums(tabscores[,1:4]),
#'            E.total, E.total_2.5, E.total_97.5) |> head()
#'
#' \donttest{
#' fullscores <- fscores(mod)
#' fullscores_with_SE <- fscores(mod, full.scores.SE=TRUE)
#' head(fullscores)
#' head(fullscores_with_SE)
#'
#' # convert scores into expected total score information with 95% CIs
#' E.total <- expected.test(mod, Theta=fullscores[,'F1'])
#' E.total_2.5 <- expected.test(mod, Theta=fullscores_with_SE[,'F1'] +
#'                                  fullscores_with_SE[,'SE_F1'] * qnorm(.05/2))
#' E.total_97.5 <- expected.test(mod, Theta=fullscores_with_SE[,'F1'] +
#'                                fullscores_with_SE[,'SE_F1'] * qnorm(1-.05/2))
#'
#' data.frame(Total_score=rowSums(Science),
#'            E.total, E.total_2.5, E.total_97.5) |> head()
#'
#' # change method argument to use MAP estimates
#' fullscores <- fscores(mod, method='MAP')
#' head(fullscores)
#'
#' # calculate MAP for a given response vector
#' fscores(mod, method='MAP', response.pattern = c(1,2,3,4))
#' # or matrix
#' fscores(mod, method='MAP', response.pattern = rbind(c(1,2,3,4), c(2,2,1,3)))
#'
#' # return only the scores and their SEs
#' fscores(mod, method='MAP', response.pattern = c(1,2,3,4))
#'
#' # use custom latent variable properties (diffuse prior for MAP is very close to ML)
#' fscores(mod, method='MAP', cov = matrix(1000), full.scores = FALSE)
#' fscores(mod, method='ML', full.scores = FALSE)
#'
#' # EAPsum table of values based on total scores
#' (fs <- fscores(mod, method = 'EAPsum', full.scores = FALSE))
#'
#' # convert expected counts back into marginal probability distribution
#' within(fs,
#'    `P(y)` <- expected / sum(observed))
#'
#' # list of error VCOV matrices for EAPsum (works for other estimators as well)
#' acovs <- fscores(mod, method = 'EAPsum', full.scores = FALSE, return.acov = TRUE)
#' acovs
#'
#' # WLE estimation, run in parallel using available cores
#' if(interactive()) mirtCluster()
#' head(fscores(mod, method='WLE', full.scores = FALSE))
#'
#' # multiple imputation using 30 draws for EAP scores. Requires information matrix
#' mod <- mirt(Science, 1, SE=TRUE)
#' fs <- fscores(mod, MI = 30)
#' head(fs)
#'
#' # plausible values for future work
#' pv <- fscores(mod, plausible.draws = 5)
#' lapply(pv, function(x) c(mean=mean(x), var=var(x), min=min(x), max=max(x)))
#'
#' ## define a custom_den function (*must* return a numeric vector).
#' #  EAP with a uniform prior between -3 and 3
#' fun <- function(Theta, ...) as.numeric(dunif(Theta, min = -3, max = 3))
#' head(fscores(mod, custom_den = fun))
#'
#' # compare EAP estimators with same modified prior
#' fun <- function(Theta, ...) as.numeric(dnorm(Theta, mean=.5))
#' head(fscores(mod, custom_den = fun))
#' head(fscores(mod, method = 'EAP', mean=.5))
#'
#' \dontrun{
#' # custom MAP prior: standard truncated normal between 5 and -2
#' library(msm)
#' # need the :: scope for parallel to see the function (not require if no mirtCluster() defined)
#' fun <- function(Theta, ...) msm::dtnorm(Theta, mean = 0, sd = 1, lower = -2, upper = 5)
#' head(fscores(mod, custom_den = fun, method = 'MAP', full.scores = FALSE))
#' }
#'
#'
#' ####################
#' # scoring via response.pattern input (with latent regression structure)
#' # simulate data
#' set.seed(1234)
#' N <- 1000
#'
#' # covariates
#' X1 <- rnorm(N); X2 <- rnorm(N)
#' covdata <- data.frame(X1, X2)
#' Theta <- matrix(0.5 * X1 + -1 * X2 + rnorm(N, sd = 0.5))
#'
#' # items and response data
#' a <- matrix(1, 20); d <- matrix(rnorm(20))
#' dat <- simdata(a, d, 1000, itemtype = '2PL', Theta=Theta)
#'
#' # conditional model using X1 and X2 as predictors of Theta
#' mod <- mirt(dat, 1, 'Rasch', covdata=covdata, formula = ~ X1 + X2)
#' coef(mod, simplify=TRUE)
#'
#' # all EAP estimates that include latent regression information
#' fs <- fscores(mod, full.scores.SE=TRUE)
#' head(fs)
#'
#' # score only two response patterns
#' rp <- dat[1:2, ]
#' cd <- covdata[1:2, ]
#'
#' fscores(mod, response.pattern=rp, covdata=cd)
#' fscores(mod, response.pattern=rp[2,], covdata=cd[2,]) # just one pattern
#'
#'}
fscores <- function(object, method = "EAP", full.scores = TRUE, rotate = 'oblimin', Target = NULL,
                    response.pattern = NULL, append_response.pattern = FALSE, na.rm = FALSE,
                    plausible.draws = 0, plausible.type = 'normal', quadpts = NULL,
                    item_weights = rep(1, extract.mirt(object, 'nitems')),
                    returnER = FALSE, T_as_X = FALSE, EAPsum.scores = FALSE,
                    return.acov = FALSE, mean = NULL, cov = NULL, covdata = NULL,
                    verbose = interactive(), full.scores.SE = FALSE, theta_lim = c(-6,6), MI = 0,
                    use_dentype_estimate=FALSE, QMC = FALSE, QMC.type = 'Halton', custom_den = NULL,
                    custom_theta = NULL, expected.info=FALSE,
                    min_expected = 1, max_theta = 20, start = NULL, AQ = FALSE, ...)
{
    if(is(object, 'MixedClass'))
        stop('fscores() not supported for mixedmirt() models; use randef() to predict the',
             ' latent traits and random effects', call.=FALSE)
    if(is(object, 'AllModelClass') && any(object@Model$itemtype %in% continuous_itemtypes()))
        return(fscores_crm(object, method=method, full.scores=full.scores,
                           response.pattern=response.pattern,
                           append_response.pattern=append_response.pattern,
                           plausible.draws=plausible.draws, plausible.type=plausible.type,
                           quadpts=quadpts, item_weights=item_weights, returnER=returnER,
                           T_as_X=T_as_X, mean=mean, cov=cov, verbose=verbose,
                           full.scores.SE=full.scores.SE, theta_lim=theta_lim, MI=MI,
                           return.acov=return.acov, custom_den=custom_den,
                           custom_theta=custom_theta, expected.info=expected.info,
                           max_theta=max_theta, covdata=covdata, QMC=QMC, AQ=AQ,
                           use_dentype_estimate=use_dentype_estimate, ...))
    if(method == 'WML') method <- 'WLE'
    if(expected.info)
        stopifnot("expected.info only currently supported unidimensional models"=
                  extract.mirt(object, 'nfact') == 1)
    if(!is(object, 'DiscreteClass')){
        if(QMC && is.null(quadpts)) quadpts <- 5000
        nfact <- object@Model$nfact
        if(method == 'EAPsum_2.0') nfact <- 2
        if(method == 'EAP_general')
            nfact <- nfact - attr(object@Model$model,"nspec") + 1
        if(is.null(quadpts) && AQ)
            quadpts <- select_AQ_fscores_quadpts(nfact)
        if(is.null(quadpts))
            quadpts <- switch(as.character(nfact),
                              '1'=121, '2'=61, '3'=31, '4'=19, '5'=11, '6'=7, 5)
    } else quadpts <- 1
    if(method == 'plausible'){
        plausible.draws <- 1
        method <- 'EAP'
    }
    if(is(object, "MultipleGroupClass") && !is.null(response.pattern))
        stop(c("response.pattern input cannot be used with multiple-group models. ",
               "Please extract the group you want first with the extract.group() and supply this object to fscores()"), call.=FALSE)
    if(returnER) full.scores <- FALSE
    if(na.rm)
        object <- removeMissing(object)
    if(theta_lim[1L] < -max_theta) theta_lim[1L] <- -max_theta
    if(theta_lim[2L] > max_theta) theta_lim[2L] <- max_theta
    if(is(object, 'DiscreteClass') && plausible.draws > 0L){
        fs <- fscores(object, item_weights=item_weights)
        ret <- lapply(seq_len(plausible.draws), function(ind, fs){
            mat <- matrix(0L, nrow(fs), ncol(fs))
            for(i in seq_len(ncol(fs))){
                if(all(fs[,i] > 1-1e-10)){
                    mat[,i] <- 1L
                } else if(all(fs[,i] < 1e-10)){
                    mat[,i] <- 0L
                } else {
                    mat[,i] <- sapply(fs[,i], function(prob)
                        sample(c(0L,1L), 1L, prob = c(1-prob, prob)))
                }
            }
            mat
        }, fs=fs)
        return(ret)
    }
    stopifnot(is.numeric(item_weights) ||
                  length(item_weights) != extract.mirt(object, 'nitems') ||
                  any(item_weights < 0))
    ret <- fscores.internal(object=object, rotate=rotate, full.scores=full.scores, method=method,
                            quadpts=quadpts, response.pattern=response.pattern, QMC=QMC, QMC.type=QMC.type,
                            verbose=verbose, returnER=returnER, gmean=mean, gcov=cov,
                            theta_lim=theta_lim, MI=MI, covdata=covdata,
                            item_weights=item_weights, T_as_X=T_as_X, EAPsum.scores=EAPsum.scores,
                            full.scores.SE=full.scores.SE, return.acov=return.acov,
                            plausible.draws = plausible.draws, custom_den=custom_den,
                            custom_theta=custom_theta, Target=Target, min_expected=min_expected,
                            plausible.type=plausible.type, max_theta=max_theta, start=start,
                            use_dentype_estimate=use_dentype_estimate, expected.info=expected.info,
                            append_response.pattern=append_response.pattern, AQ=AQ, ...)
    ret
}
