#' Simulate item response data
#'
#' Generates artificial responses to a test, given a set of item parameters that you choose or
#' a model that has already been fitted (see the \code{model} input). The latent trait
#' values are drawn from a multivariate normal distribution, or can be supplied directly
#' through \code{Theta}. Every \code{itemtype} available in \code{\link{mirt}} is supported.
#'
#' For most applications only the slopes (\code{a}), intercepts (\code{d}), sample size
#' (\code{N}), and \code{itemtype} are needed. Returns a matrix of responses or, if
#' \code{returnList = TRUE}, a list which also contains the item objects and the latent trait
#' values.
#' @param a a matrix/vector of slope parameters. If slopes are to be constrained to
#'   zero then use \code{NA} or simply set them equal to 0
#' @param d a matrix/vector of intercepts. The matrix should have as many columns as
#'   the item with the largest number of categories, and filled empty locations
#'   with \code{NA}. When a vector is used the test is assumed to consist only of dichotomous items
#'   (because only one intercept per item is provided). When \code{itemtype = 'lca'} intercepts will not
#'   be used
#' @param itemtype a character vector of length \code{nrow(a)} (or 1, if all the item types are
#'   the same) specifying the type of items to simulate. Every \code{itemtype} accepted by
#'   \code{\link{mirt}} is supported (as are the internal class names, such as \code{'dich'},
#'   \code{'partcomp'}, \code{'nestlogit'}, \code{'rating'}, \code{'fivePL'}, \code{'cll'},
#'   \code{'ull'}, and \code{'Luo2001'}), as well as the names of user-defined items
#'   passed through \code{customItems}. The parameters for each item are taken from the
#'   inputs listed below, or alternatively from the respective element in \code{par.list}.
#'
#'   \describe{
#'     \item{\code{'Rasch', '1PL', '2PL', '3PL', '3PLu', '4PL'}}{\code{a}, a single
#'       intercept in \code{d}, \code{guess}, and \code{upper}. \code{'Rasch'} items with more
#'       than one value in \code{d} are simulated as \code{'gpcm'} items}
#'     \item{\code{'5PL'}}{requires \code{par.list}, with elements \code{c(a1, d, g, u, logS)}}
#'     \item{\code{'CLL'}}{a single intercept in \code{d}, where \eqn{b = -d}; \code{a} is not used}
#'     \item{\code{'ULL'}}{\code{a} is used for the \code{eta} parameter and \code{d} for the
#'       \code{log_lambda} values. When \code{Theta} is not supplied the latent traits are drawn from
#'       a log-normal distribution with parameters \code{mu} and \code{sigma}}
#'     \item{\code{'graded', 'sequential', 'Tutz'}}{\code{a} and the \eqn{K-1} intercepts in
#'       \code{d}. For \code{'Tutz'} the slopes should be set to 1. For sequential items the link
#'       and direction are set with \code{item_args}}
#'     \item{\code{'ibm'}}{\code{a} and a single intercept in \code{d} for the logit of the
#'       success probability, with the number of required successes given by the \code{size}
#'       element of \code{item_args}. Responses are the (unbounded) number of failures}
#'     \item{\code{'crm'}}{requires \code{par.list}, with elements \code{c(a, b, alpha)} in the
#'       parameterization of \code{\link{mirt}}. Responses are continuous values between the
#'       \code{bounds} given in \code{item_args} (default \code{c(0, 1)}), and \code{mins} is
#'       not applied to them}
#'     \item{\code{'gsequential'}}{requires \code{par.list}, with the step-specific slopes
#'       followed by the \eqn{K-1} intercepts (\code{c(a1_1, ..., a1_K-1, d1, ..., dK-1)} for
#'       unidimensional items); see also \code{item_args}}
#'     \item{\code{'grsm', 'grsmIRT'}}{\code{a} and the \eqn{K-1} decreasing \code{b} values in
#'       \code{d}; the \code{c} parameter is set to 0 (shift these \code{b} values instead)}
#'     \item{\code{'gpcm'}}{\code{a} and \eqn{K} intercepts in \code{d}, where the first is
#'       typically 0. Optionally uses \code{gpcm_mats} for the scoring functions}
#'     \item{\code{'gpcmIRT', 'rsm'}}{\code{a} and the \eqn{K-1} \code{b} values in \code{d};
#'       \code{c} is set to 0}
#'     \item{\code{'nominal'}}{\code{a}, \eqn{K} intercepts in \code{d}, and \eqn{K} slopes in
#'       \code{nominal}}
#'     \item{\code{'2PLNRM', '3PLNRM', '3PLuNRM', '4PLNRM'}}{the first column of \code{d} is the
#'       intercept of the correct response (with \code{guess} and \code{upper}), while the
#'       remaining columns of \code{d} and \code{nominal} contain the intercepts and slopes of the
#'       nominal model for the distractors. The 'correct' category is always the lowest
#'       category (i.e., == 1)}
#'     \item{\code{'mcm'}}{\code{a}, the \eqn{K+1} intercepts \code{d0, ..., dK} in \code{d},
#'       the \eqn{K+1} slopes \code{ak0, ..., akK} in \code{nominal}, and the \eqn{K} values
#'       \code{t1, ..., tK} in \code{t} (default is 0 for all, i.e., equal guessing).
#'       The first element of each is for the latent 'don't know' category}
#'     \item{\code{'PC1PL', 'PC2PL', 'PC3PL'}}{\code{a}, one intercept in \code{d} per factor,
#'       and \code{guess}}
#'     \item{\code{'PCgraded'}}{\code{a}, and in \code{d} the \eqn{K-1} decreasing intercepts for
#'       each factor with a non-zero slope, stacked factor by factor}
#'     \item{\code{'ideal'}}{\code{a} and a single negative intercept in \code{d}}
#'     \item{\code{'lca'}}{\code{a} only (\code{d} is not used); see \code{lca_cats}. Items with
#'       more than two categories require \code{par.list}}
#'     \item{\code{'spline', 'monospline'}}{requires \code{par.list} containing the spline
#'       coefficients, and optionally \code{spline_args}}
#'     \item{\code{'monopoly'}}{requires \code{par.list}, with elements
#'       \code{c(omega, xi1, ..., alpha1, tau1, ...)}; see also \code{monopoly.k}}
#'     \item{\code{'ggum'}}{\code{a}, the \code{b} values in \code{d} (one per factor), and the
#'       \code{t} values in \code{t}, which also determine the number of categories}
#'     \item{\code{'alm', 'galm', 'hcm', 'ghcm', 'paralla', 'gparalla', 'sslm', 'gsslm'}}{\code{a},
#'       a single intercept in \code{d}, and the positive values in \code{rho}}
#'     \item{\code{'poisson', 'rpcm'}}{\code{a} and a single intercept in \code{d}, where
#'       \eqn{log(\mu) = a'\theta + d} (set the slopes to 1 for \code{'rpcm'}). Counts are drawn
#'       directly from the model, so they have no upper limit}
#'     \item{\code{'negbin', 'cmp'}}{require \code{par.list}, with elements \code{c(a1, d, alpha)}
#'       and \code{c(a1, d, log_nu)}, respectively}
#'   }
#'
#'   It may be helpful to use \code{\link{coef}} or \code{\link{mod2values}} on models that
#'   have already been estimated to understand the itemtypes more intimately
#' @param nominal a matrix of category slopes for nominal models.
#'   Should have one row per item and one column per category, with \code{NA}
#'   in locations where not applicable. Note that during estimation the first slope will be
#'   constrained to 0 and the last will be constrained to the number of categories minus 1,
#'   so it is best to set these as the values for the first and last categories as well.
#'   Also used for the \code{ak} slopes of \code{'mcm'} items
#' @param t matrix of t-values for the 'ggum' and 'mcm' itemtypes, where each row corresponds to a
#'   given item. For 'ggum' this also determines the number of categories, where \code{NA} can be used
#'   for non-applicable categories
#' @param N sample size
#' @param guess a vector of guessing parameters for each item; only applicable
#'   for dichotomous items. Must be either a single value that will be used for all of
#'   the dichotomous items, or a vector with one value per item
#' @param upper same as \code{guess}, but for upper bound parameters
#' @param rho a matrix of \code{rho} values to be used for the Luo (2001) family of
#'   ordered unfolding models (see \code{\link{mirt}}) to control the latitude of
#'   acceptance. All values must be positive
#' @param gpcm_mats a list of matrices specifying the scoring scheme for generalized partial
#'   credit models (see \code{\link{mirt}} for details)
#' @param sigma the covariance matrix of the latent traits. Default is
#'   the identity matrix. Used when \code{Theta} is not supplied
#' @param mu the means of the latent traits. Default is a vector
#'   of zeros. Used when \code{Theta} is not supplied
#' @param Theta a user specified matrix of latent trait values,
#'   where \code{nrow(Theta) == N} and \code{ncol(Theta) == ncol(a)}. When this is supplied the
#'   \code{N} input is not required. For a \code{model} with product terms, such as
#'   \code{(F1*F2)}, only the values of the latent traits are needed, because the products are
#'   computed from them
#' @param returnList logical; return a list containing the data, the item objects containing the
#'   population parameters, and the latent trait matrix \code{Theta}? Default is FALSE
#' @param model a fitted single-group model, typically returned by functions such as \code{\link{mirt}} or
#'   \code{\link{bfactor}}, or a mixture model from \code{\link{multipleGroup}} (e.g.,
#'   \code{dentype = 'mixture-2'}). The data are then simulated using the parameters from this model, and
#'   the other inputs are not needed (except for
#'   \code{Theta}, \code{N}, \code{mu}, and \code{sigma}, which may still be supplied).
#'   This is useful for creating parametric bootstrap data, i.e., data that would be
#'   plausible if the fitted model were correct.
#'
#'   For mixture models each person is first assigned to a latent class at random, using the
#'   estimated class proportions, and then the latent traits and responses are drawn from the
#'   parameters for this class. If \code{Theta} is supplied then the class probabilities also
#'   depend on how likely these values are in each class, while \code{mu} and \code{sigma}
#'   replace the estimates in every class.
#'
#'   In models with a latent regression (see \code{covdata} in \code{\link{mirt}}) row \eqn{i} of the
#'   simulated data uses the covariates of person \eqn{i}; if \code{N} is not the original sample size then
#'   people are sampled with replacement from the original data. When the latent density was estimated
#'   (e.g., \code{dentype = 'EH'} or \code{'Davidian-4'}) or supplied by the user, the latent traits are
#'   drawn from the quadrature nodes of the fitted model, using the probabilities of this density.
#'   Supplying \code{mu} or \code{sigma} replaces both types of models with a normal density
#'
#'   For single-group models from \code{\link{mdirt}} each person is assigned to one of the latent
#'   classes (or attribute profiles) at random, using the estimated class probabilities. In models with
#'   covariates these probabilities differ between people, so by default row \eqn{i} of the simulated data
#'   uses the covariates of person \eqn{i}; if \code{N} is not the original sample size then people
#'   are sampled with replacement from the original data. A \code{Theta} input should contain one column
#'   per class or attribute, as in the \code{customTheta} input, while \code{mu} and \code{sigma}
#'   do not apply
#' @param equal.K logical; when a \code{model} input is supplied, should the generated data contain the same
#'   number of categories as the original data indicated by \code{extract.mirt(model, 'K')}? Default is TRUE,
#'   which will redraw data until this condition is satisfied (not applied to \code{'btm'},
#'   \code{'btmspline'}, and \code{'ibm'} items, where unobserved counts are expected, or to count
#'   items such as \code{'poisson'}, which are drawn directly from the model)
#' @param which.items an integer vector used to indicate which items to simulate when a
#'   \code{model} input is included. Default simulates all items
#' @param mins an integer vector (or single value to be used for each item) indicating what
#'   the lowest category should be. If \code{model} is supplied then this will be extracted from
#'   \code{slot(mod, 'Data')$mins}, otherwise the default is 0
#' @param lca_cats a vector indicating how many categories each lca item should have. If not supplied
#'   then it is assumed that 2 categories should be generated for each item
#' @param prob.list an optional list containing a matrix/data.frame of response probabilities for
#'   each item to be simulated, with one row per person and one column per category. This is useful
#'   when creating customized probability functions
#' @param par.list an optional list with one element per item containing the full vector of
#'   item parameters, in the same order and on the same scale as reported by
#'   \code{coef(mod)} (e.g., \code{g} and \code{u} on the probability scale).
#'   When an element is supplied the respective rows of \code{a}, \code{d}, \code{guess},
#'   etc are ignored for that item; elements set to \code{NULL} use these inputs instead.
#'   This is the most general way to define items, and is required for itemtypes with
#'   parameters that have no counterpart in the other inputs (\code{'5PL'}, \code{'spline'},
#'   \code{'monospline'}, \code{'monopoly'}, and \code{'lca'} items with more than two categories).
#'   If \code{a} is omitted the number of factors is taken from \code{Theta}, \code{sigma},
#'   or \code{mu}
#' @param spline_args a named list (names matching the simulated item names, \code{'Item_1'},
#'   \code{'Item_2'}, etc) or an unnamed list with one element per item, specifying the spline
#'   basis for \code{'spline'} items. Uses the same elements as \code{spline_args} in
#'   \code{\link{mirt}} (\code{fun}, \code{df}, \code{knots}, \code{degree}, \code{intercept}), plus
#'   \code{Boundary.knots} (default \code{c(-6, 6)}, matching the default quadrature range used
#'   during estimation)
#' @param monopoly.k an integer vector (or single value) indicating the degree of the monotone
#'   polynomial for \code{'monopoly'} items. Default is 1
#' @param customItems a named list of user-defined item objects created with
#'   \code{\link{createItem}}, where the names correspond to the \code{itemtype} inputs. The
#'   parameters stored in the objects are used unless an element in \code{par.list} is supplied
#' @param item_args a named list (names matching the simulated item names) or an unnamed list
#'   with one element per item, containing the \code{item_args} options used by
#'   \code{\link{mirt}} (e.g., \code{list(link = 'cloglog', direction = 'backward')} for
#'   \code{'sequential'}, \code{'Tutz'}, and \code{'gsequential'} items, or \code{list(size = 5)}
#'   for \code{'ibm'} items, or \code{list(bounds = c(0, 100))} for \code{'crm'} items)
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Reckase, M. D. (2009). \emph{Multidimensional Item Response Theory}. New York: Springer.
#' @keywords data
#' @export simdata
#' @examples
#'
#' ### Parameters from Reckase (2009), p. 153
#'
#' set.seed(1234)
#'
#' a <- matrix(c(
#'  .7471, .0250, .1428,
#'  .4595, .0097, .0692,
#'  .8613, .0067, .4040,
#' 1.0141, .0080, .0470,
#'  .5521, .0204, .1482,
#' 1.3547, .0064, .5362,
#' 1.3761, .0861, .4676,
#'  .8525, .0383, .2574,
#' 1.0113, .0055, .2024,
#'  .9212, .0119, .3044,
#'  .0026, .0119, .8036,
#'  .0008, .1905,1.1945,
#'  .0575, .0853, .7077,
#'  .0182, .3307,2.1414,
#'  .0256, .0478, .8551,
#'  .0246, .1496, .9348,
#'  .0262, .2872,1.3561,
#'  .0038, .2229, .8993,
#'  .0039, .4720, .7318,
#'  .0068, .0949, .6416,
#'  .3073, .9704, .0031,
#'  .1819, .4980, .0020,
#'  .4115,1.1136, .2008,
#'  .1536,1.7251, .0345,
#'  .1530, .6688, .0020,
#'  .2890,1.2419, .0220,
#'  .1341,1.4882, .0050,
#'  .0524, .4754, .0012,
#'  .2139, .4612, .0063,
#'  .1761,1.1200, .0870),30,3,byrow=TRUE)*1.702
#'
#' d <- matrix(c(.1826,-.1924,-.4656,-.4336,-.4428,-.5845,-1.0403,
#'   .6431,.0122,.0912,.8082,-.1867,.4533,-1.8398,.4139,
#'   -.3004,-.1824,.5125,1.1342,.0230,.6172,-.1955,-.3668,
#'   -1.7590,-.2434,.4925,-.3410,.2896,.006,.0329),ncol=1)*1.702
#'
#' mu <- c(-.4, -.7, .1)
#' sigma <- matrix(c(1.21,.297,1.232,.297,.81,.252,1.232,.252,1.96),3,3)
#'
#' dataset1 <- simdata(a, d, 2000, itemtype = '2PL')
#' dataset2 <- simdata(a, d, 2000, itemtype = '2PL', mu = mu, sigma = sigma)
#'
#' #mod <- mirt(dataset1, 3, method = 'MHRM')
#' #coef(mod)
#'
#' \donttest{
#'
#' ### Unidimensional graded response model with 5 categories each
#'
#' a <- matrix(rlnorm(20,.2,.3))
#'
#' # for the graded model, ensure that there is enough space between the intercepts,
#' # otherwise closer categories will not be selected often (minimum distance of 0.3 here)
#' diffs <- t(apply(matrix(runif(20*4, .3, 1), 20), 1, cumsum))
#' diffs <- -(diffs - rowMeans(diffs))
#' d <- diffs + rnorm(20)
#'
#' dat <- simdata(a, d, 500, itemtype = 'graded')
#' # mod <- mirt(dat, 1)
#'
#' ### An example of a mixed item, bifactor loadings pattern with correlated specific factors
#'
#' a <- matrix(c(
#' .8,.4,NA,
#' .4,.4,NA,
#' .7,.4,NA,
#' .8,NA,.4,
#' .4,NA,.4,
#' .7,NA,.4),ncol=3,byrow=TRUE)
#'
#' d <- matrix(c(
#' -1.0,NA,NA,
#'  1.5,NA,NA,
#'  0.0,NA,NA,
#' 0.0,-1.0,1.5,  #the first 0 here is the recommended constraint for nominal
#' 0.0,1.0,-1, #the first 0 here is the recommended constraint for gpcm
#' 2.0,0.0,NA),ncol=3,byrow=TRUE)
#'
#' nominal <- matrix(NA, nrow(d), ncol(d))
#' # the first 0 and last (ncat - 1) = 2 values are the recommended constraints
#' nominal[4, ] <- c(0,1.2,2)
#'
#' sigma <- diag(3)
#' sigma[2,3] <- sigma[3,2] <- .25
#' items <- c('2PL','2PL','2PL','nominal','gpcm','graded')
#'
#' dataset <- simdata(a,d,2000,items,sigma=sigma,nominal=nominal)
#'
#' #mod <- bfactor(dataset, c(1,1,1,2,2,2), itemtype=c(rep('2PL', 3), 'nominal', 'gpcm','graded'))
#' #coef(mod)
#'
#' #### Convert standardized factor loadings to slopes
#'
#' F2a <- function(F, D=1.702){
#'     h2 <- rowSums(F^2)
#'     a <- (F / sqrt(1 - h2)) * D
#'     a
#' }
#'
#' (F <- matrix(c(rep(.7, 5), rep(.5,5))))
#' (a <- F2a(F))
#' d <- rnorm(10)
#'
#' dat <- simdata(a, d, 5000, itemtype = '2PL')
#' mod <- mirt(dat, 1)
#' coef(mod, simplify=TRUE)$items
#' summary(mod)
#'
#' mod2 <- mirt(dat, 'F1 = 1-10
#'                    CONSTRAIN = (1-5, a1), (6-10, a1)')
#' summary(mod2)
#' anova(mod2, mod)
#'
#' #### Convert classical 3PL paramerization into slope-intercept form
#' nitems <- 50
#' as <- rlnorm(nitems, .2, .2)
#' bs <- rnorm(nitems, 0, 1)
#' gs <- rbeta(nitems, 5, 17)
#'
#' # convert first item (only intercepts differ in resulting transformation)
#' traditional2mirt(c('a'=as[1], 'b'=bs[1], 'g'=gs[1], 'u'=1), cls='3PL')
#'
#' # convert all difficulties to intercepts
#' ds <- numeric(nitems)
#' for(i in 1:nitems)
#'    ds[i] <- traditional2mirt(c('a'=as[i], 'b'=bs[i], 'g'=gs[i], 'u'=1),
#'                              cls='3PL')[2]
#'
#' dat <- simdata(as, ds, N=5000, guess=gs, itemtype = '3PL')
#'
#' # estimate with beta prior for guessing parameters
#' # mod <- mirt(dat, model="Theta = 1-50
#' #                         PRIOR = (1-50, g, expbeta, 5, 17)", itemtype = '3PL')
#' # coef(mod, simplify=TRUE, IRTpars=TRUE)$items
#' # data.frame(as, bs, gs, us=1)
#'
#'
#' #### Unidimensional nonlinear factor pattern
#'
#' theta <- rnorm(2000)
#' Theta <- cbind(theta,theta^2)
#'
#' a <- matrix(c(
#' .8,.4,
#' .4,.4,
#' .7,.4,
#' .8,NA,
#' .4,NA,
#' .7,NA),ncol=2,byrow=TRUE)
#' d <- matrix(rnorm(6))
#' itemtype <- rep('2PL',6)
#'
#' nonlindata <- simdata(a=a, d=d, itemtype=itemtype, Theta=Theta)
#'
#' #model <- '
#' #F1 = 1-6
#' #(F1 * F1) = 1-3'
#' #mod <- mirt(nonlindata, model)
#' #coef(mod)
#'
#' #### 2PLNRM model for item 4 (with 4 categories), 2PL otherwise
#'
#' a <- matrix(rlnorm(4,0,.2))
#'
#' # first column of item 4 is the intercept for the correct category of 2PL model,
#' #    otherwise nominal model configuration
#' d <- matrix(c(
#' -1.0,NA,NA,NA,
#'  1.5,NA,NA,NA,
#'  0.0,NA,NA,NA,
#'  1, 0.0,-0.5,0.5),ncol=4,byrow=TRUE)
#'
#' nominal <- matrix(NA, nrow(d), ncol(d))
#' nominal[4, ] <- c(NA,0,.5,.6)
#'
#' items <- c(rep('2PL',3),'nestlogit')
#'
#' dataset <- simdata(a,d,2000,items,nominal=nominal)
#'
#' #mod <- mirt(dataset, 1, itemtype = c('2PL', '2PL', '2PL', '2PLNRM'), key=c(NA,NA,NA,0))
#' #coef(mod)
#' #itemplot(mod,4)
#'
#' # return list of simulation parameters
#' listobj <- simdata(a,d,2000,items,nominal=nominal, returnList=TRUE)
#' str(listobj)
#'
#' # generate dataset from converged model
#' mod <- mirt(Science, 1, itemtype = c(rep('gpcm', 3), 'nominal'))
#' sim <- simdata(model=mod, N=1000)
#' head(sim)
#'
#' Theta <- matrix(rnorm(100))
#' sim <- simdata(model=mod, Theta=Theta)
#' head(sim)
#'
#' # alternatively, define a suitable object with functions from the mirtCAT package
#' # help(generate.mirt_object)
#' library(mirtCAT)
#'
#' nitems <- 50
#' a1 <- rlnorm(nitems, .2,.2)
#' d <- rnorm(nitems)
#' g <- rbeta(nitems, 20, 80)
#' pars <- data.frame(a1=a1, d=d, g=g)
#' head(pars)
#'
#' obj <- generate.mirt_object(pars, '3PL')
#' dat <- simdata(N=200, model=obj)
#'
#' #### 10 item GGUMs test with 4 categories each
#' a <- rlnorm(10, .2, .2)
#' b <- rnorm(10) #passed to d= input, but used as the b parameters
#' diffs <- t(apply(matrix(runif(10*3, .3, 1), 10), 1, cumsum))
#' t <- -(diffs - rowMeans(diffs))
#'
#' dat <- simdata(a, b, 1000, 'ggum', t=t)
#' apply(dat, 2, table)
#' # mod <- mirt(dat, 1, 'ggum')
#' # coef(mod)
#'
#' ### 10 items with the hyperbolic cosine model with differing category lengths
#' a <- matrix(1, 10)
#' d <- rnorm(10)
#' rho <- matrix(1:2, nrow=10, ncol=2, byrow=TRUE)
#' rho[1:2,2] <- NA   # first two items have K=2 categories
#'
#' dat <- simdata(a, d, 1000, 'hcm', rho=rho)
#' itemstats(dat)
#' # mod <- mirt(dat, 1, 'hcm')
#' # list(est=coef(mod, simplify=TRUE)$items, pop=cbind(a, d, log(rho)))
#'
#'
#' ### Itemtypes with additional parameters can be supplied via par.list, using the
#' # same parameter order and scale as coef(mod)
#' nitems <- 10
#' par.list <- lapply(1:nitems, function(i)
#'    c(a1 = rlnorm(1, .2, .2), d = rnorm(1), g = .1, u = .95, logS = log(1.5)))
#' dat <- simdata(par.list=par.list, N=1000, itemtype='5PL')
#'
#' # par.list also mixes with the standard inputs (NULL elements use a, d, etc)
#' a <- matrix(rlnorm(5, .2, .2))
#' d <- matrix(rnorm(5))
#' pl <- list(NULL, NULL, NULL, NULL, c(a1 = 1, d = -.5, g = .2, u = 1, logS = log(2)))
#' dat <- simdata(a, d, N=1000, itemtype = c(rep('2PL', 4), '5PL'), par.list=pl)
#'
#' # simulate from the coefficients of a fitted model (here, a monotonic polynomial model)
#' mod <- mirt(Science, 1, itemtype = 'monopoly')
#' cfs <- coef(mod)
#' pl <- lapply(1:4, function(i) cfs[[i]]['par', ])
#' dat <- simdata(par.list=pl, N=1000, itemtype='monopoly')
#'
#' ### Thissen-Steinberg (1984) multiple-choice model with 4 options, option 3 keyed
#' nominal <- matrix(c(-1, -.5, -.25, 4, -.5), 5, 5, byrow=TRUE)
#' d <- matrix(c(0, .5, -.5, 1, 0), 5, 5, byrow=TRUE)
#' dat <- simdata(matrix(1, 5), d, 1000, 'mcm', nominal=nominal)
#' # mod <- mirt(dat, 1, 'mcm', key=rep(3, 5))
#'
#' ######
#' # prob.list example
#'
#' # custom probability function that returns a matrix
#' fun <- function(a, b, theta){
#'     P <- 1 / (1 + exp(-a * (theta-b)))
#'     cbind(1-P, P)
#' }
#'
#' set.seed(1)
#' theta <- matrix(rnorm(100))
#' prob.list <- list()
#' nitems <- 5
#' a <- rlnorm(nitems, .2, .2); b <- rnorm(nitems, 0, 1/2)
#' for(i in 1:nitems) prob.list[[i]] <- fun(a[i], b[i], theta)
#' str(prob.list)
#'
#' dat <- simdata(prob.list=prob.list)
#' head(dat)
#'
#' # prob.list input is useful when defining custom items as well
#' name <- 'old2PL'
#' par <- c(a = .5, b = -2)
#' est <- c(TRUE, TRUE)
#' P.old2PL <- function(par,Theta, ncat){
#'      a <- par[1]
#'      b <- par[2]
#'      P1 <- 1 / (1 + exp(-1*a*(Theta - b)))
#'      cbind(1-P1, P1)
#' }
#'
#' x <- createItem(name, par=par, est=est, P=P.old2PL)
#'
#' prob.list[[1]] <- x@P(x@par, theta)
#'
#'
#' }
simdata <- function(a, d, N, itemtype, sigma = NULL, mu = NULL, guess = 0,
    upper = 1, rho = NULL, nominal = NULL, t = NULL, Theta = NULL, gpcm_mats = list(), returnList = FALSE,
    model = NULL, equal.K = TRUE, which.items = NULL, mins = 0, lca_cats = NULL, prob.list = NULL,
    par.list = NULL, spline_args = list(), monopoly.k = 1L, customItems = list(),
    item_args = list())
{
    if(!is.null(prob.list))
        return(simdata_prob.list(prob.list, mins=mins))
    if(!is.null(model))
        return(simdata_model(model, N=if(missing(N)) NULL else N, Theta=Theta, mu=mu,
                             sigma=sigma, equal.K=equal.K, which.items=which.items))

    #### dimensions and inputs
    if(missing(N) && is.null(Theta)) missingMsg('N or Theta')
    if(missing(itemtype)) missingMsg('itemtype')
    if(!is.null(par.list) && !is.list(par.list))
        stop('par.list must be a list', call.=FALSE)
    if(missing(a)){
        if(is.null(par.list)) missingMsg('a')
        nfact <- if(!is.null(Theta)) NCOL(Theta) else if(!is.null(sigma)) NCOL(sigma) else
            if(!is.null(mu)) length(mu) else 1L
        a <- matrix(NA_real_, length(par.list), nfact)
    }
    if(is.vector(a)) a <- matrix(a)
    a <- as.matrix(a)
    nfact <- ncol(a)
    nitems <- nrow(a)
    if(missing(d)) d <- matrix(NA_real_, nitems)
    if(is.vector(d)) d <- matrix(d)
    d <- as.matrix(d)
    if(nrow(d) != nitems) stop('a and d inputs must have the same number of rows', call.=FALSE)
    if(is.null(par.list)) par.list <- vector('list', nitems)
    if(length(par.list) != nitems)
        stop('par.list must have one element per item (use NULL for items defined by a, d, etc)',
             call.=FALSE)
    if(length(itemtype) == 1L) itemtype <- rep(itemtype, nitems)
    if(length(itemtype) != nitems) stop('itemtype must have length 1 or nrow(a)', call.=FALSE)
    if(length(mins) == 1L) mins <- rep(mins, nitems)
    if(length(mins) != nitems) stop('mins must have length 1 or nrow(a)', call.=FALSE)
    if(length(guess) == 1L) guess <- rep(guess,nitems)
    if(length(guess) != nitems) stop("Guessing parameter is incorrect", call.=FALSE)
    if(length(upper) == 1L) upper <- rep(upper,nitems)
    if(length(upper) != nitems) stop("Upper bound parameter is incorrect", call.=FALSE)
    if(any(guess > 1 | guess < 0)) stop('guess input must be between 0 and 1', call.=FALSE)
    if(any(upper > 1 | upper < 0)) stop('upper input must be between 0 and 1', call.=FALSE)
    if(length(gpcm_mats) && length(gpcm_mats) != nitems)
        stop('gpcm_mats must have one element per item', call.=FALSE)
    if(!is.null(lca_cats) && length(lca_cats) == 1L) lca_cats <- rep(lca_cats, nitems)
    if(length(monopoly.k) == 1L) monopoly.k <- rep(monopoly.k, nitems)
    itemnames <- paste("Item_", 1L:nitems, sep="")
    a[is.na(a)] <- 0
    cls <- simdata_itemclass(itemtype, customItems)

    #### latent traits
    if(is.null(sigma)) sigma <- diag(nfact)
    if(is.null(mu)) mu <- rep(0,nfact)
    if(!is.null(Theta)){
        if(!is.matrix(Theta)) Theta <- matrix(Theta)
        if(ncol(Theta) != nfact)
            stop("The input Theta matrix does not have the correct dimensions", call.=FALSE)
        N <- nrow(Theta)
    } else {
        Theta <- mirt_rmvnorm(N,mu,sigma,check=TRUE)
        # unipolar models are defined for theta > 0 only; use a log-normal(mu, sigma) density
        if(any(cls == 'ull')) Theta <- exp(Theta)
    }

    #### build items and draw responses
    data <- matrix(0, N, nitems)
    colnames(data) <- itemnames
    itemobjects <- vector('list', nitems)
    for(i in seq_len(nitems)){
        obj <- simdata_item(cls[i], itemtype=itemtype[i], a=a[i, ], d=d[i, ],
                            guess=guess[i], upper=upper[i],
                            nominal=if(!is.null(nominal)) nominal[i, ],
                            t=if(!is.null(t)) t[i, ], rho=if(!is.null(rho)) rho[i, ],
                            gpcm_mat=if(length(gpcm_mats)) gpcm_mats[[i]],
                            lca_cat=if(!is.null(lca_cats)) lca_cats[i],
                            par=par.list[[i]], monopoly.k=monopoly.k[i],
                            spline_args=simdata_spline_args(spline_args, i, itemnames[i]),
                            item_args=simdata_spline_args(item_args, i, itemnames[i]),
                            customItem=customItems[[itemtype[i]]], Theta=Theta, item=i)
        if(is(obj, 'countIRT')){
            # counts are drawn directly from the model (no upper limit)
            data[,i] <- count_draw(obj, Theta)
            obj@ncat <- as.integer(max(data[,i]) + 2L)
        } else if(is(obj, 'crm')){
            data[,i] <- crm_draw(obj, Theta)
        } else {
            data[,i] <- simdata_draw(obj, Theta)
        }
        itemobjects[[i]] <- obj
    }
    mins[cls == 'crm'] <- 0
    data <- (t(t(data) + mins))
    if(returnList){
        return(list(itemobjects=itemobjects, data=data, Theta=Theta))
    } else {
        return(data)
    }
}

#------------------------------------------------------------------------
# internal helpers for simdata()

# add the columns for product terms, such as (F1*F2), to the latent trait values. A Theta input that
# already contains these columns is used as is
simdata_prodterms <- function(Theta, model){
    prodlist <- extract.mirt(model, 'prodlist')
    if(!length(prodlist)) return(Theta)
    nfact <- extract.mirt(model, 'nfact')
    if(ncol(Theta) == nfact) return(prodterms(Theta, prodlist))
    if(ncol(Theta) != nfact + length(prodlist))
        stop(sprintf('Theta must have %i column(s), one for each latent trait in the model', nfact),
             call.=FALSE)
    Theta
}

simdata_prob.list <- function(prob.list, mins){
    if(!all(sapply(prob.list, function(x) is.matrix(x) || is.data.frame(x))))
        stop('Elements of prob.list must be either a matrix or data.frame', call.=FALSE)
    prob.list <- lapply(prob.list, as.matrix)
    if(!all(sapply(prob.list, nrow) == nrow(prob.list[[1L]])))
        stop('prob.list elements have unequal rows', call.=FALSE)
    K <- sapply(prob.list, ncol)
    nitems <- length(K)
    if(any(K == 1L)) stop('prob.list elements should have more than 1 column', call.=FALSE)
    if(length(mins) == 1L) mins <- rep(mins, nitems)
    stopifnot(length(mins) == nitems)
    data <- matrix(NA, nrow(prob.list[[1L]]), nitems)
    for(i in 1L:nitems) data[,i] <- respSample(prob.list[[i]])
    data <- (t(t(data) + mins))
    colnames(data) <- paste("Item_", 1L:nitems, sep="")
    data
}

simdata_model <- function(model, N, Theta, mu, sigma, equal.K, which.items){
    if(is(model, 'MixtureClass'))
        return(simdata_mixture(model, N=N, Theta=Theta, mu=mu, sigma=sigma, equal.K=equal.K,
                               which.items=which.items))
    if(is(model, 'DiscreteClass'))
        return(simdata_discrete(model, N=N, Theta=Theta, mu=mu, sigma=sigma, equal.K=equal.K,
                                which.items=which.items))
    if(!is(model, 'SingleGroupClass'))
        stop('model input must be a single group, mixture, or mdirt() object (e.g., from mirt() or bfactor())',
             call.=FALSE)
    nitems <- extract.mirt(model, 'nitems')
    if(is.null(which.items)) which.items <- 1L:nitems
    if(is.null(Theta)){
        gp <- extract.item(model, nitems + 1L)
        if(is_unipolar(gp)){
            # unipolar (ULL) models use a log-normal latent density
            if(is.null(N)) N <- nrow(extract.mirt(model, 'data'))
            Theta <- matrix(rlnorm(N, meanlog=gp@par[gp@parnames == 'meanlog'],
                                   sdlog=gp@par[gp@parnames == 'sdlog']))
        } else {
            if(is.null(sigma) && is.null(mu)) Theta <- simdata_latent(model, N=N)
            if(is.null(Theta)){
                cfs <- coef(model, simplify=TRUE)
                if(is.null(sigma)) sigma <- cfs$cov
                if(is.null(mu)) mu <- cfs$means
                if(is.null(mu) || is.null(sigma))
                    stop('mu and sigma must both be supplied for models with a custom latent density',
                         call.=FALSE)
                if(is.null(N)) N <- nrow(extract.mirt(model, 'data'))
                Theta <- mirt_rmvnorm(N,mu,sigma,check=TRUE)
            }
            N <- nrow(Theta)
        }
    } else {
        if(!is.matrix(Theta)) Theta <- matrix(Theta)
        N <- nrow(Theta)
    }
    Theta <- simdata_prodterms(Theta, model)
    data <- matrix(0, N, nitems)
    colnames(data) <- extract.mirt(model, 'itemnames')
    K <- extract.mirt(model, 'K')
    for(i in which.items)
        data[,i] <- simdata_model_item(list(extract.item(model, i)), Theta=Theta, K=K[i],
                                       item=i, equal.K=equal.K)
    ret <- t(t(data) + model@Data$mins)
    ret[,which.items, drop=FALSE]
}

# Draw the latent traits of a fitted model with a latent regression, or with a latent density that is not
# normal. Returns NULL when the density is normal
simdata_latent <- function(model, N){
    lrPars <- model@ParObjects$lrPars
    if(length(lrPars)){
        mus <- lrPars@mus
        # row i has the covariates of person i, unless a different number of people is requested
        if(!is.null(N) && N != nrow(mus))
            mus <- mus[sample.int(nrow(mus), N, replace=TRUE), , drop=FALSE]
        return(mus + mirt_rmvnorm(nrow(mus), sigma=coef(model, simplify=TRUE)$cov, check=TRUE))
    }
    nodes <- model@Model$Theta
    Prior <- if(length(model@Internals$Prior)) model@Internals$Prior[[1L]] else NULL
    nonnormal <- model@Options$dentype %in% c('EH', 'EHW', 'Davidian', 'custom') ||
        !is.null(model@Options$customPriorFun)
    if(!nonnormal || length(Prior) != NROW(nodes)) return(NULL)
    if(is.null(N)) N <- nrow(extract.mirt(model, 'data'))
    nodes[sample.int(nrow(nodes), N, replace=TRUE, prob=as.vector(Prior)),
          seq_len(extract.mirt(model, 'nfact')), drop=FALSE]
}

# mdirt() models: draw a latent class for each person, then the responses given its row in the grid
simdata_discrete <- function(model, N, Theta, mu, sigma, equal.K, which.items){
    if(extract.mirt(model, 'ngroups') > 1L)
        stop('simdata() does not support multiple-group models from mdirt()', call.=FALSE)
    if(!is.null(mu) || !is.null(sigma))
        stop('mu and sigma do not apply to models from mdirt()', call.=FALSE)
    nitems <- extract.mirt(model, 'nitems')
    if(is.null(which.items)) which.items <- 1L:nitems
    grid <- model@Model$Theta
    if(is.null(Theta)){
        Norg <- nrow(extract.mirt(model, 'data'))
        if(is.null(N)) N <- Norg
        prior <- model@Internals$Prior[[1L]]
        if(is.matrix(prior) && nrow(prior) == Norg){
            # models with covariates have one row of class probabilities for each person
            if(N != Norg) prior <- prior[sample.int(Norg, N, replace=TRUE), , drop=FALSE]
            cumprob <- t(apply(prior, 1L, cumsum))
            class <- pmin(rowSums(runif(N) * cumprob[, ncol(cumprob)] > cumprob) + 1L, nrow(grid))
        } else class <- sample.int(nrow(grid), N, replace=TRUE, prob=as.vector(prior))
        Theta <- grid[class, , drop=FALSE]
    } else {
        if(!is.matrix(Theta)) Theta <- as.matrix(Theta)
        if(ncol(Theta) != ncol(grid))
            stop(sprintf('Theta must have %i column(s), one for each latent class or attribute in the model',
                         ncol(grid)), call.=FALSE)
        N <- nrow(Theta)
    }
    data <- matrix(0, N, nitems)
    colnames(data) <- extract.mirt(model, 'itemnames')
    K <- extract.mirt(model, 'K')
    for(i in which.items)
        data[,i] <- simdata_model_item(list(extract.item(model, i)), Theta=Theta, K=K[i],
                                       item=i, equal.K=equal.K)
    ret <- t(t(data) + model@Data$mins)
    ret[,which.items, drop=FALSE]
}

# Mixture models: draw the latent classes, then the latent traits and responses given the class
simdata_mixture <- function(model, N, Theta, mu, sigma, equal.K, which.items){
    pis <- extract.mirt(model, 'pis')
    classes <- seq_along(pis)
    nitems <- extract.mirt(model, 'nitems')
    if(is.null(which.items)) which.items <- 1L:nitems
    cfs <- coef(model, simplify=TRUE)
    mus <- lapply(cfs, function(x) if(is.null(mu)) x$means else mu)
    sigmas <- lapply(cfs, function(x) if(is.null(sigma)) x$cov else sigma)
    prodlist <- extract.mirt(model, 'prodlist')
    if(is.null(Theta)){
        if(is.null(N)) N <- nrow(extract.mirt(model, 'data'))
        class <- sample.int(length(pis), N, replace=TRUE, prob=pis)
        Theta <- matrix(0, N, extract.mirt(model, 'nfact'))
        for(g in unique(class))
            Theta[class == g, ] <- mirt_rmvnorm(sum(class == g), mus[[g]], sigmas[[g]], check=TRUE)
    } else {
        if(!is.matrix(Theta)) Theta <- matrix(Theta)
        nfact <- extract.mirt(model, 'nfact')
        if(!(ncol(Theta) %in% c(nfact, nfact + length(prodlist))))
            stop(sprintf('Theta must have %i column(s), one for each latent trait in the model',
                         nfact), call.=FALSE)
        N <- nrow(Theta)
        # class probabilities given the latent traits
        logden <- sapply(classes, function(g)
            log(pis[g]) + mirt_dmvnorm(Theta[, seq_len(nfact), drop=FALSE], mus[[g]], sigmas[[g]],
                                       log=TRUE))
        logden <- matrix(logden, N)
        # largest of log(p) + Gumbel noise is a draw from the categories with probabilities p
        class <- max.col(logden - log(-log(matrix(runif(length(logden)), N))),
                         ties.method='first')
    }
    if(length(prodlist) && ncol(Theta) == extract.mirt(model, 'nfact'))
        Theta <- prodterms(Theta, prodlist)
    data <- matrix(0, N, nitems)
    colnames(data) <- extract.mirt(model, 'itemnames')
    K <- extract.mirt(model, 'K')
    for(i in which.items){
        objs <- lapply(classes, function(g) extract.item(model, i, group=g))
        data[,i] <- simdata_model_item(objs, Theta=Theta, K=K[i], item=i, equal.K=equal.K,
                                       class=class)
    }
    ret <- t(t(data) + model@Data$mins)
    ret[,which.items, drop=FALSE]
}

# draw the responses to one item of a fitted model. objs contains the item for each latent class,
# and class the class membership of each person
simdata_model_item <- function(objs, Theta, K, item, equal.K, class = rep(1L, nrow(Theta))){
    direct <- is(objs[[1L]], 'countIRT') || is(objs[[1L]], 'crm')
    groups <- lapply(sort(unique(class)), function(g){
        pick <- which(class == g)
        theta <- Theta[pick, , drop=FALSE]
        # items with an itemdesign store the fixed effects before the slopes
        if(objs[[g]]@nfixedeffects > 0L)
            theta <- cbind(objs[[g]]@fixed.design[rep(1L, length(pick)), , drop=FALSE], theta)
        list(pick=pick, Theta=theta, obj=objs[[g]],
             P=if(!direct) ProbTrace(objs[[g]], theta))
    })
    draw <- function(){
        ret <- numeric(nrow(Theta))
        for(x in groups)
            ret[x$pick] <- if(is(x$obj, 'countIRT')) count_draw(x$obj, x$Theta)
                else if(is(x$obj, 'crm')) crm_draw(x$obj, x$Theta)
                else simdata_draw(x$obj, x$Theta, x$P)
        ret
    }
    ret <- draw()
    if(direct || !equal.K || is(objs[[1L]], 'btm') || is(objs[[1L]], 'btmspline')) return(ret)
    tries <- 0L
    while(length(unique(ret)) != K){
        tries <- tries + 1L
        if(tries > 1000L){
            warning(sprintf(paste0('Could not generate all %i categories for item %i',
                                   ' after 1000 redraws; returning last draw'), K, item),
                    call.=FALSE)
            break
        }
        ret <- draw()
    }
    ret
}

# draw responses for one item; inverse binomial counts are unbounded, so they are drawn
# directly rather than from the (tail-collapsed) trace lines
simdata_draw <- function(obj, Theta, P = NULL){
    if(is(obj, 'ibm'))
        return(rnbinom(nrow(Theta), size=obj@size, prob=plogis(btm_eta(obj, Theta))))
    if(is.null(P)) P <- ProbTrace(obj, Theta)
    respSample(P)
}

# map user itemtype inputs to the internal item classes used by simdata
simdata_itemclass <- function(itemtype, customItems){
    custom <- itemtype %in% names(customItems)
    ret <- itemtype
    for(i in which(!custom & itemtype != 'Rasch')){
        definition <- itemtype_definition(itemtype[i])
        if(!is.null(definition)) ret[i] <- definition$class
    }
    ret[custom] <- 'custom'
    valid <- c('Rasch', 'dich', 'fivePL', 'cll', 'ull', 'graded', 'rating', 'grsmIRT',
               'gpcm', 'gpcmIRT', 'sequential', 'gsequential', 'nominal', 'mcm', 'nestlogit', 'partcomp',
               'PCgraded', 'ideal', 'lca', 'spline', 'monopoly', 'ggum', 'Luo2001', 'ibm', 'custom',
               'poisson', 'negbin', 'cmp', 'crm')
    bad <- !(ret %in% valid)
    if(any(bad))
        stop(paste0('Unknown itemtype(s) in simdata(): ', paste(unique(itemtype[bad]), collapse=', '),
                    '. Custom items must be supplied via the customItems argument'), call.=FALSE)
    ret
}

simdata_spline_args <- function(spline_args, i, itemname){
    if(!length(spline_args)) return(list())
    if(!is.null(names(spline_args)) && itemname %in% names(spline_args))
        return(spline_args[[itemname]])
    if(is.null(names(spline_args)) && length(spline_args) >= i && is.list(spline_args[[i]]))
        return(spline_args[[i]])
    list()
}

# number of categories implied by a full parameter vector (as in coef(mod)[[item]])
simdata_ncat_from_par <- function(cls, par, nfact, mat = FALSE, k = 1L){
    np <- length(par)
    K <- switch(cls,
                dich=, fivePL=, cll=, ideal=, partcomp=, spline=, ibm=2,
                graded=, sequential=np - nfact + 1,
                gsequential=np / (nfact + 1) + 1,
                rating=, grsmIRT=, gpcmIRT=, Luo2001=np - nfact,
                gpcm=if(mat) (np - nfact) / (nfact + 1) else (np - nfact) / 2,
                nominal=(np - nfact) / 2,
                mcm=(np - nfact - 2) / 3,
                nestlogit=(np - nfact - 3) / 2 + 1,
                PCgraded=(np - nfact) / nfact + 1,
                ggum=np - 2*nfact + 1,
                lca=np / nfact + 1,
                ull=np,
                monopoly=np - 2*k,
                NA)
    if(is.na(K) || K < 2 || K != round(K))
        stop(sprintf('par.list element for a \'%s\' item has an invalid number of parameters (%i)',
                     cls, np), call.=FALSE)
    as.integer(K)
}

# construct a single item object used to simulate data
simdata_item <- function(cls, itemtype, a, d, guess, upper, nominal, t, rho, gpcm_mat,
                         lca_cat, par, monopoly.k, spline_args, customItem, Theta, item,
                         item_args = list()){
    nona <- function(x) as.vector(x[!is.na(x)])
    nfact <- length(a)
    err <- function(...) stop(paste0('Item ', item, ' (', itemtype, '): ', ...), call.=FALSE)
    d <- nona(d)
    use_mat <- is.matrix(gpcm_mat)
    if(cls == 'Rasch')
        cls <- if(!is.null(par)) ifelse(length(par) == nfact + 3L, 'dich', 'gpcm') else
            ifelse(length(d) == 1L, 'dich', 'gpcm')
    if(cls %in% c('fivePL', 'cll', 'ull', 'gpcmIRT', 'grsmIRT', 'monopoly', 'spline') && nfact > 1L)
        err('only unidimensional models are supported for this itemtype')
    if(cls == 'custom'){
        obj <- customItem
        if(!is.null(par)) obj@par <- par
        K <- if(length(obj@ncat) && !is.na(obj@ncat[1L]) && obj@ncat[1L] > 1L) obj@ncat else
            if(length(d)) length(d) + 1L else 2L
        obj@nfact <- nfact
        obj@ncat <- as.integer(K)
        # the number of categories is whatever the user-defined P() function returns
        obj@ncat <- ncol(ProbTrace(obj, Theta[1L, , drop=FALSE]))
        return(obj)
    }
    if(cls == 'crm'){
        #### continuous responses: par.list element c(a, b, alpha), bounds from item_args
        if(nfact > 1L) err('only unidimensional models are supported for this itemtype')
        if(is.null(par)) err('this itemtype requires a par.list input with elements c(a, b, alpha)')
        par <- as.numeric(par)
        if(length(par) != 3L) err('par.list element should contain c(a, b, alpha)')
        if(par[1L] <= 0 || par[3L] <= 0) err('a and alpha must be positive')
        args <- crm_args(item_args, paste0('Item_', item))
        return(new('crm', par=par, nfact=1L, ncat=3L, nfixedeffects=0L, bounds=args$bounds))
    }
    if(cls %in% c('poisson', 'negbin', 'cmp')){
        #### count items: c(a, d) or, from par.list, c(a, d, alpha) / c(a, d, log_nu)
        np <- nfact + 1L + (cls != 'poisson')
        if(is.null(par)){
            if(cls != 'poisson')
                err('this itemtype requires a par.list input with elements c(a, d, ',
                    if(cls == 'negbin') 'alpha)' else 'log_nu)')
            if(length(d) != 1L) err('requires exactly one intercept in d')
            par <- c(a, d)
        }
        par <- as.numeric(par)
        if(length(par) != np)
            err('par.list element should contain ', np, ' parameters')
        if(cls == 'negbin' && par[np] < 0) err('alpha must be non-negative')
        return(new(cls, par=par, nfact=nfact, ncat=2L))
    }
    if(!is.null(par)){
        #### full parameter vectors, ordered and scaled as in coef(mod)
        par <- as.numeric(par)
        K <- simdata_ncat_from_par(cls, par, nfact, mat=use_mat, k=monopoly.k)
        gu <- switch(cls, dich=nfact + 2L:3L, nestlogit=nfact + 2L:3L,
                     partcomp=2L*nfact + 1L:2L, fivePL=3L:4L, integer(0))
        if(length(gu)){
            if(any(par[gu] < 0 | par[gu] > 1))
                err('g and u values in par.list must be between 0 and 1')
            par[gu] <- logit(par[gu])
        }
    } else {
        #### natural inputs from a, d, guess, upper, nominal, t, rho, and gpcm_mats
        need_par <- function() err('this itemtype requires a par.list input')
        if(!length(d) && !(cls %in% c('lca', 'ggum', 'Luo2001', 'fivePL', 'spline', 'monopoly')))
            err('d input contains only NA elements')
        if(cls == 'graded' && length(d) == 1L){
            cls <- 'dich'
            guess <- 0
            upper <- 1
        }
        g <- logit(guess)
        u <- logit(upper)
        K <- length(d) + 1L
        par <- switch(cls,
            dich={
                if(length(d) != 1L) err('requires exactly one intercept in d')
                c(a, d, g, u)
            },
            fivePL=need_par(),
            cll={
                if(length(d) != 1L) err('requires exactly one intercept in d')
                -d
            },
            ull=c(a, d),
            ibm={
                if(length(d) != 1L) err('requires exactly one intercept in d')
                c(a, d)
            },
            graded=, sequential=c(a, d),
            gsequential=need_par(),
            rating=, gpcmIRT=c(a, d, 0),
            grsmIRT={
                if(K > 2L && any(diff(d) >= 0)) err('d (the b values) must be strictly decreasing')
                c(a, d, 0)
            },
            gpcm={
                K <- length(d)
                if(use_mat){
                    if(nrow(gpcm_mat) != K || ncol(gpcm_mat) != nfact)
                        err('gpcm_mats element must have ', K, ' rows and ', nfact, ' columns')
                    c(a, as.vector(gpcm_mat), d)
                } else c(a, 0:(K-1L), d)
            },
            nominal={
                K <- length(d)
                ak <- nona(nominal)
                if(is.null(nominal) || length(ak) != K)
                    err('nominal and d inputs must have same length for nominal response model')
                c(a, ak, d)
            },
            mcm={
                K <- length(d) - 1L
                ak <- nona(nominal)
                if(is.null(nominal) || length(ak) != K + 1L)
                    err('nominal (ak0, ..., akK) and d (d0, ..., dK) inputs must have the same length')
                tt <- if(is.null(t)) rep(0, K) else nona(t)
                if(length(tt) != K) err('t input must contain the K values t1, ..., tK')
                c(a, ak, d, tt)
            },
            nestlogit={
                K <- length(d)
                ak <- nona(nominal[-1L])
                if(length(ak) != K - 1L)
                    err('nominal[-1] and d[-1] must have the same length for nested logit models')
                c(a, d[1L], g, u, ak, d[-1L])
            },
            partcomp={
                K <- 2L
                act <- which(a != 0)
                if(length(d) == length(act) && length(act) < nfact){
                    dd <- numeric(nfact)
                    dd[act] <- d
                    d <- dd
                }
                if(length(d) != nfact) err('requires one intercept per factor in d')
                c(a, d, g, u)
            },
            PCgraded={
                act <- which(a != 0)
                nb <- length(d) / length(act)
                if(!length(act) || nb != round(nb) || nb < 1)
                    err('d must contain K-1 intercepts for each factor with a non-zero slope')
                K <- as.integer(nb + 1)
                phi <- matrix(0, nb, nfact)
                dmat <- matrix(d, nb, length(act))
                if(nb > 1L && any(apply(dmat, 2L, diff) >= 0))
                    err('intercepts must be strictly decreasing within each factor')
                phi[1L, act] <- dmat[1L, ]
                if(nb > 1L)
                    phi[-1L, act] <- log(-apply(dmat, 2L, diff))
                c(a, as.vector(phi))
            },
            ideal={
                if(length(d) != 1L) err('ideal point models for dichotomous items only')
                if(d > 0) err('ideal point intercepts must be negative')
                c(a, d)
            },
            lca={
                K <- if(is.null(lca_cat)) 2L else as.integer(lca_cat)
                if(K > 2L) err('lca items with more than 2 categories require a par.list input')
                a
            },
            spline=need_par(),
            monopoly=need_par(),
            ggum={
                tt <- nona(t)
                if(!length(tt)) err('ggum requires t matrix input')
                if(length(d) != nfact)
                    err('ggums must have the same number of a and d values per item')
                K <- length(tt) + 1L
                c(a, d, tt)
            },
            Luo2001={
                if(is.null(rho)) err('requires rho input')
                rr <- nona(rho)
                if(any(rr <= 0)) err('rho values must be positive')
                K <- length(rr) + 1L
                c(a, d, log(rr))
            })
    }
    K <- as.integer(K)

    #### create object and fill class-specific slots
    if(cls == 'Luo2001'){
        fold <- sub('^g', '', itemtype)
        if(!(fold %in% c('alm', 'hcm', 'paralla', 'sslm'))) fold <- 'hcm'
        obj <- new('Luo2001', par=par, nfact=nfact, ncat=K, fn.fold=fold,
                   fn=pick.Lui2001.fn(fold), dfn=pick.Lui2001.dfn(fold))
    } else if(cls == 'nestlogit'){
        obj <- new('nestlogit', par=par, nfact=nfact, ncat=K, correctcat=1L)
    } else {
        obj <- new(cls, par=par, nfact=nfact, ncat=K)
    }
    if(cls %in% c('gpcm', 'nominal')) obj@mat <- use_mat && cls == 'gpcm'
    if(cls == 'lca'){
        item.Q <- matrix(1, K, nfact)
        item.Q[1L, ] <- 0
        obj@item.Q <- item.Q
    }
    if(cls %in% c('partcomp', 'PCgraded')){
        obj@cpow <- as.integer(par[seq_len(nfact)] != 0)
        obj@factor.ind <- as.integer(seq_len(nfact))
        obj@fixed.ind <- integer(0)
    }
    if(cls == 'monopoly') obj@k <- as.integer(monopoly.k)
    if(cls %in% c('sequential', 'gsequential')){
        sargs <- sequential_args(item_args, paste0('Item_', item))
        obj@link <- sargs$link
        obj@direction <- sargs$direction
    } else if(cls == 'ibm'){
        obj@size <- ibm_args(item_args, paste0('Item_', item))$size
    } else if(length(item_args)) err('item_args are only supported for sequential-type and ibm items')
    if(cls == 'spline'){
        sa <- function(nm, default = NULL)
            if(!is.null(spline_args[[nm]])) spline_args[[nm]] else default
        stype <- if(itemtype == 'monospline') 'iSpline' else sa('fun', 'bs')
        sargs <- list(stype=stype, intercept=sa('intercept', TRUE), df=sa('df'),
                      knots=sa('knots'), degree=sa('degree', 3))
        obj@stype <- stype
        obj@sargs <- sargs
        obj@item.Q <- matrix(c(0, 1), K, length(par), byrow=FALSE)
        # place the knots as mirt() does during estimation: on the default quadrature
        # grid (61 points over theta_lim = c(-6, 6)), unless Boundary.knots are given
        bk <- sa('Boundary.knots', c(-6, 6))
        obj <- loadSplineParsItem(obj, matrix(seq(bk[1L], bk[2L], length.out=61L)))
        if(ncol(obj@Theta_prime) != length(par))
            err('par.list element must contain ', ncol(obj@Theta_prime),
                ' spline coefficients for the requested basis')
    }
    obj
}
