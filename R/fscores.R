#' Estimate latent trait scores (factor scores, ability estimates)
#'
#' Estimates each person's position on the latent trait(s), based on their responses and a fitted
#' model. By default, one row of estimates per person is returned; standard errors can be added
#' with \code{full.scores.SE = TRUE}, and \code{full.scores = FALSE} returns a summary
#' table with one row per unique response pattern instead. New response patterns that were not
#' part of the original data can be scored with \code{response.pattern}.
#'
#' Several scoring methods are available through the \code{method} input. The default (EAP) works well
#' for most models with up to three factors. For models with more factors, EAP
#' becomes slow and less accurate because of the number of integration points required, so consider
#' using \code{method = 'MAP'}, \code{QMC = TRUE}, or \code{AQ = TRUE} instead.
#'
#' EAP and MAP scores combine the responses with information about the population, which by default is
#' the latent trait distribution estimated in the model (including the effects of any latent
#' regression predictors). Other values may be supplied using \code{mean} and \code{cov}.
#'
#' If the scores will be used in later analyses, consider drawing plausible values
#' (\code{plausible.draws}), which reflect the uncertainty in each person's score. The uncertainty in
#' the item parameters can also be included, using multiple imputation (\code{MI}), if the model was
#' fitted with standard errors; this is mainly useful when the sample size or number of items is small.
#'
#' For models fitted with \code{\link{mdirt}} the results are the probabilities that each person
#' belongs to each latent class. For these models \code{method} can only be \code{'EAP'},
#' to use the full response pattern, or \code{'EAPsum'} and \code{'EAPsum_2.0'},
#' to use the total score (\code{'EAPsum_2.0'} returns
#' estimates for the primary dimensions only, using the algorithm described by Cai, 2015).
#'
#' Estimation can be performed in parallel, for methods other than EAP, if a \code{\link{mirtCluster}}
#' has been defined. For more information on the scoring algorithms refer to
#' the \code{mirtCAT} package and the associated JSS paper (Chalmers, 2016).
#'
#'
#' @aliases fscores
#' @param object a computed model object of class \code{SingleGroupClass},
#'   \code{MultipleGroupClass}, or \code{DiscreteClass}
#' @param full.scores if \code{TRUE} (default) return a matrix with one row for each row in the
#'   original data. If \code{FALSE}, a summary table with the scores for each unique response pattern
#'   is returned instead
#' @param rotate rotation to apply before computing the scores. See
#'   \code{\link{summary-method}} for details. If the object is not an exploratory model
#'   then this argument is ignored.
#'
#'   For exploratory mixture models (\code{dentype = 'mixture-k'}) the factors are rotated separately
#'   within each latent class. The rotated factors in the second, third, ... classes are then
#'   reordered and reflected to best match the loadings in the first class, and the scores are
#'   averaged over the classes using each person's class membership probabilities. These scores are
#'   only meaningful when the classes measure similar factors, so compare the loadings
#'   with \code{\link{summary-method}} first
#' @param Target target rotation; see \code{\link{summary-method}} for details
#' @param EAPsum.scores logical; include the model-implied expected values and variance for the item
#'   and total scores when using \code{method = 'EAPsum'} or \code{method = 'EAPsum_2.0'}
#'   with \code{full.scores=FALSE}?
#'   This information is included in the hidden \code{'fit'} attribute which
#'   can be extracted via \code{attr(., 'fit')} for later use
#' @param plausible.draws number of plausible values to draw for each person, for use in
#'   secondary analyses of the latent trait scores. Often used when the model contains latent
#'   regression predictors (see \code{\link{mirt}} for details), though this is not required. If
#'   greater than 1 a list of plausible values will be returned
#' @param plausible.type type of plausible values to obtain. Can be either \code{'normal'} (default)
#'   to use a normal approximation, or \code{'MH'} to obtain Metropolis-Hastings
#'   samples from the posterior (silently passes object to \code{\link{mirt}}, therefore arguments like
#'   \code{technical} can be supplied to increase the number of burn-in draws and discarded samples).
#'   For mixture models (\code{dentype = 'mixture-k'}) each draw first samples the latent class, and
#'   then samples the latent traits within this class, using either the normal approximation or
#'   Metropolis-Hastings samples. In the latter case \code{technical} may contain
#'   \code{BURNIN}, \code{MHDRAWS}, and \code{MHcand}. For models with
#'   continuous \code{'crm'} items, \code{'MH'} instead draws exactly from the (unidimensional)
#'   posterior using the quadrature grid
#' @param item_weights a vector of weights that make some items count more, or less, towards
#'   the scores. Default is a vector of 1's,
#'   indicating that all the items receive the same weight
#' @param method how the scores are estimated. Can be:
#' \itemize{
#'     \item \code{"EAP"} for the expected a-posteriori (default), which is the average of the trait
#'       values that are plausible given the responses. For models fit using
#'       \code{\link{mdirt}} this will return the posterior classification probabilities
#'     \item \code{"MAP"} for the maximum a-posteriori (i.e, Bayes modal), which is the single
#'       most plausible trait value given the responses
#'     \item \code{"ML"} for maximum likelihood, which only uses the responses and no information about
#'       the population. Response patterns with no finite ML estimate
#'       (e.g., all lowest or all highest categories, after accounting for negative slopes) return
#'       \code{-Inf} or \code{Inf} with \code{NA} standard errors
#'     \item \code{"WLE"} or \code{"WML"} for weighted maximum-likelihood estimation (Warm, 1989),
#'       which is similar to ML but less biased. See the section below for details
#'     \item \code{"EAPsum"} for EAP estimates based only on the total (sum) score (Thissen et al.,
#'       1995), so that everyone with the same total score receives the same estimate.
#'       \code{"EAPsum_2.0"} is the equivalent for bifactor models
#'       In latent regression models these scores do not depend on a person's covariates, and are
#'       based on the trait distribution of the whole sample
#'     \item \code{"EAP_general"} for EAP estimates of the general factor(s) only, for models that were
#'       fitted using \code{\link{bfactor}} (Gibbons, et al., 2007). This is generally
#'       more accurate than \code{'EAP'} for these models because fewer dimensions
#'       are required in the computations (e.g., only 2 for a bifactor model), and
#'       therefore more quadrature nodes can be used (see \code{quadpts} for the defaults)
#'     \item \code{"plausible"} for a single plausible value for each case.
#'       This is equivalent to setting \code{plausible.draws = 1}
#'     \item \code{"classify"} for the probability of belonging to each latent class (only
#'       applicable when the input model was of class \code{MixtureClass})
#'  }
#' @param expected.info logical; compute the standard errors for
#'   \code{method = 'ML'} or \code{method = 'WLE'} from the expected information (see
#'   \code{\link{testinfo}}) instead of the observed information? Only currently supported for
#'   unidimensional models
#' @param quadpts number of quadrature points to use per dimension. If not specified, a suitable
#'   value is chosen which decreases as the number of dimensions increases
#'   (and therefore estimates such as EAP will be less accurate). This is determined from
#'   the switch statement
#'   \code{quadpts <- switch(as.character(nfact), '1'=121, '2'=61, '3'=31, '4'=19, '5'=11, '6'=7, 5)}
#' @param theta_lim lower and upper limits of the latent trait range used for each dimension. If
#'   omitted, a range will be generated automatically based on the number of dimensions
#' @param max_theta the largest (absolute) value that a score estimate can take when using
#'   MAP, WLE, or ML. ML estimates that reach this bound are
#'   treated as diverging and returned as \code{-Inf} or \code{Inf}
#' @param mean a vector for custom latent variable means. If NULL, the values estimated in the
#'   model will be used
#' @param cov a custom covariance matrix of the latent variables. If NULL, the values estimated in
#'   the model will be used
#' @param covdata a \code{data.frame} with the latent regression covariates for each row in
#'   \code{response.pattern}. Only used when a latent regression model was fitted
#' @param MI number of multiple imputation draws used to include the uncertainty in the item
#'   parameters. Default is 0, which does not include this uncertainty
#' @param use_dentype_estimate logical; if the shape of the latent trait distribution was estimated in
#'   the model (e.g., via Davidian curves or empirical histograms), should this be used to compute
#'   the latent trait estimates? Only applicable for EAP-based estimates (EAP, EAPsum, and plausible),
#'   and for MAP with empirical histogram models (\code{dentype = 'EH'} or \code{'EHW'})
#' @param response.pattern an optional vector, or matrix/data.frame, of new responses to be scored
#'   using the fitted model. Not supported for
#'   \code{MultipleGroupClass} objects; extract the desired group first with
#'   \code{\link{extract.group}} and pass that object instead. If all of the column names (or the
#'   names of the vector) are item names then the columns are matched by name, and omitted
#'   items are treated as missing; otherwise, the columns must be in the same order as the items.
#'   Responses that are not categories of the fitted model are treated as missing, with a warning.
#'   If the model was estimated from factors then factors with the same labels can be used here
#' @param append_response.pattern logical; should the inputs from \code{response.pattern} also be
#'   appended to the factor score output?
#' @param na.rm logical; remove rows with any missing values? This is generally not required, as
#'   scores can be computed from the observed responses, however for the "EAPsum" method this may be
#'   necessary to ensure that the sum-scores are comparable
#' @param returnER logical; return the empirical reliability (also known as marginal reliability)
#'   of the scores instead? See \code{\link{empirical_rxx}}
#' @param T_as_X logical; how the total variance is defined when \code{returnER = TRUE}. See
#'   \code{\link{empirical_rxx}}
#' @param return.acov logical; return a list containing the covariance matrix of each person's
#'   estimates instead of the scores? \code{impute = TRUE} not supported with this option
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
#' @param AQ logical; compute \code{method = 'EAP'} estimates with adaptive quadrature? The
#'   integration points are then placed around the most plausible trait values for each response
#'   pattern (Naylor and Smith, 1982; Schilling and Bock, 2005), which gives accurate estimates and
#'   standard errors with few points. This is well suited to multidimensional models.
#'   \code{quadpts} is then the number of nodes per dimension, with default
#'   \code{switch(as.character(nfact), '1'=21, '2'=11, '3'=7, '4'=5, '5'=4, 3)}.
#'   Only available for Gaussian latent traits without latent regression effects
#' @param custom_den an optional function defining the density of the latent traits. The NULL default
#'   uses the multivariate normal distribution with the means and covariances from the
#'   model. At the minimum must be of the form:
#'
#'   \code{function(Theta, ...)}
#'
#'   where Theta is a matrix of latent trait values (will be a grid of values
#'   if \code{method == 'EAPsum'} or \code{method == 'EAP'}, otherwise Theta will have only 1 row).
#'   Additional arguments may be included and are caught through the \code{fscores(...)} input. The
#'   function \emph{must} return a numeric vector of density weights (one for each row in Theta)
#' @param custom_theta a matrix of custom integration nodes to use instead of the default, where
#'   each column corresponds to the respective dimension in the model
#' @param min_expected smallest expected frequency allowed in the goodness of fit tests for
#'   \code{method = 'EAPsum'}. Neighbouring total scores are combined until this is satisfied. This
#'   only affects the goodness of fit tests, not the table of scores
#' @param ... additional arguments to be passed to \code{nlm}. For \code{method = 'WLE'} only
#'   \code{iterlim} is used
#'
#' @section Weighted likelihood estimates:
#'
#' The WLE scores remove most of the bias in the ML scores, and are finite for people who
#' selected only the lowest or only the highest categories. For one trait they are the solution of
#' \deqn{\frac{\partial l}{\partial \theta} + \frac{J(\theta)}{2 I(\theta)} = 0, \quad
#'   J(\theta) = \sum_i \sum_k \frac{P_{ik}' P_{ik}''}{P_{ik}}}
#' where \eqn{l} is the log-likelihood, \eqn{I} is the expected test information, and \eqn{P_{ik}} is
#' the probability of category \eqn{k} of item \eqn{i}. This is the estimator from Warm (1989) for
#' dichotomous items. For several traits the same type of correction is used (Firth, 1993; Wang,
#' 2015).
#'
#' For many models, such as the 2PL, graded response, partial credit, and nominal response
#' models, these scores also maximize the likelihood multiplied by the square root of the (determinant
#' of the) information (Magis & Raiche, 2012; Magis, 2015). This is not the case for others, such
#' as the 3PL model.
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
#' Firth, D. (1993). Bias reduction of maximum likelihood estimates. \emph{Biometrika, 80}(1), 27-38.
#'
#' Gibbons. R. D., Bock, R. D., Hedeker, D., et al. (2007). Full-Information item bifactor
#' analysis of graded response data. \emph{Applied Psychological Measurement, 31}(1), 4-19.
#'
#' Magis, D. (2015). A note on weighted likelihood and Jeffreys modal estimation of proficiency levels
#' in polytomous item response models. \emph{Psychometrika, 80}(1), 200-204.
#'
#' Magis, D. & Raiche, G. (2012). On the relationships between Jeffreys modal and weighted likelihood
#' estimation of ability under logistic IRT models. \emph{Psychometrika, 77}(1), 163-169.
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
#' Wang, C. (2015). On latent trait estimation in multidimensional compensatory item response
#' models. \emph{Psychometrika, 80}(2), 428-449.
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
#' # WLE estimation
#' head(fscores(mod, method='WLE', full.scores = FALSE))
#'
#' # MAP estimation, run in parallel using available cores
#' if(interactive()) mirtCluster()
#' head(fscores(mod, method='MAP', full.scores = FALSE))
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
    if(!is.null(response.pattern)) response.pattern <- model_responses(response.pattern, object)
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
        # draw one class for each person from the class probabilities
        cumprobs <- matrix(apply(fs, 1L, cumsum), nrow(fs), ncol(fs), byrow=TRUE)
        ret <- lapply(seq_len(plausible.draws), function(ind){
            class <- 1L + rowSums(runif(nrow(fs)) > cumprobs[,-ncol(fs), drop=FALSE])
            mat <- outer(class, seq_len(ncol(fs)), `==`)
            storage.mode(mat) <- 'integer'
            mat[is.na(fs)] <- NA
            mat
        })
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
