#' Extract information from estimated models
#'
#' Extracts a specific piece of information from a fitted model, such as its log-likelihood,
#' fit statistics, estimates, or the data that were used. Give the name of the element of
#' interest in the \code{what} argument.
#'
#' The elements which can be extracted include:
#'
#' \describe{
#'   \item{logLik}{observed log-likelihood}
#'   \item{logPrior}{log term contributed by prior parameter distributions}
#'   \item{logPost}{log-posterior of the estimates (the sum of \code{logLik} and \code{logPrior})}
#'   \item{SElogLik}{Monte Carlo standard error of \code{logLik}. This is 0 when the log-likelihood was
#'     not approximated by simulation}
#'   \item{G2}{goodness of fit statistic}
#'   \item{df}{degrees of freedom}
#'   \item{p}{p-value for G2 statistic}
#'   \item{RMSEA}{root mean-square error of approximation based on G2}
#'   \item{CFI}{comparative fit index}
#'   \item{TLI}{Tucker-Lewis index}
#'   \item{AIC}{Akaike information criterion}
#'   \item{BIC}{Bayesian information criterion}
#'   \item{SABIC}{sample size adjusted BIC}
#'   \item{HQ}{Hannan-Quinn information criterion}
#'   \item{LLhistory}{log-likelihood at each EM iteration}
#'   \item{tabdata}{a tabular version of the raw response data input. Frequencies are stored
#'     in \code{freq}}
#'   \item{freq}{frequencies associated with \code{tabdata}}
#'   \item{N}{number of rows of the response data used in the estimation (see \code{rowID})}
#'   \item{K}{an integer vector indicating the number of response categories for each item}
#'   \item{mins}{an integer vector indicating the lowest category of each item in the input \code{data}}
#'   \item{model}{input model syntax}
#'   \item{Call}{the function call used to fit the model}
#'   \item{method}{estimation method used}
#'   \item{optimizer}{name of the optimizer used in the M-step}
#'   \item{accelerate}{type of acceleration used with the EM algorithm}
#'   \item{TOL}{convergence tolerance used}
#'   \item{NCYCLES}{maximum number of iterations allowed (see \code{iterations} for the number used)}
#'   \item{SE.type}{method used to compute the parameter covariance matrix, or \code{NULL} when
#'     standard errors were not requested}
#'   \item{technical}{list of the \code{technical} settings used}
#'   \item{itemtype}{a vector of item types for each respective item (e.g., 'graded', '2PL', etc)}
#'   \item{itemnames}{a vector of item names from the input data}
#'   \item{factorNames}{a vector of factor names from the model definition}
#'   \item{rowID}{an integer vector indicating all valid row numbers used in the model estimation
#'    (when all cases are used this will be \code{1:nrow(data)})}
#'   \item{data}{raw input data of item responses}
#'   \item{covdata}{the input data used as covariates}
#'   \item{tabdatalong}{similar to \code{tabdata}, however the responses have been transformed into
#'     dummy coded variables}
#'   \item{fulldatalong}{analogous to \code{tabdatalong}, but for the raw input data instead of the
#'     tabulated frequencies}
#'   \item{EMhistory}{if saved, extract the EM iteration history}
#'   \item{F}{unrotated factor loadings matrix}
#'   \item{Frot}{rotated factor loadings matrix}
#'   \item{exp_resp}{expected probability of the unique response patterns}
#'   \item{survey.weights}{if supplied, the vector of survey weights used during estimation (NULL if missing).
#'     Sampling weights are returned after rescaling them to sum to the number of cases}
#'   \item{survey.weights.type}{how the survey weights were used, either 'frequency' or 'sampling'}
#'   \item{survey.strata}{if supplied, the strata of the survey design}
#'   \item{survey.clusters}{if supplied, the clusters of the survey design}
#'   \item{converged}{a logical value indicating whether the estimation converged}
#'   \item{iterations}{number of iterations used in the estimation}
#'   \item{nestpars}{number of freely estimated parameters}
#'   \item{HYPER}{named vector of the hyperparameter values of hierarchical priors
#'     (\code{HYPER} in \code{\link{mirt.model}}), or \code{NULL} when none were used}
#'   \item{parvec}{vector containing the freely estimated parameters}
#'   \item{vcov}{covariance matrix of the parameter estimates (associated with \code{parvec})}
#'   \item{condnum}{the condition number of the Hessian (if computed), where very large values can
#'     indicate an unstable solution. Otherwise NA}
#'   \item{means}{latent trait means. For models with latent regression effects these do not include
#'     the regression effects (see \code{lr.betas}). As with \code{cov}, models with several groups
#'     return a list with one element per group, exploratory models return the unrotated solution, and
#'     \code{NULL} is returned when the latent density has no such parameters (e.g., latent class
#'     models and densities from \code{\link{createGroup}})}
#'   \item{cov}{latent trait covariance matrix (see \code{means})}
#'   \item{lr.betas}{matrix of latent regression coefficients, or \code{NULL} if there are none}
#'   \item{constrain}{a list of item parameter constraints to indicate which item parameters were equal
#'     during estimation}
#'   \item{Prior}{prior density distribution for the latent traits}
#'   \item{thetaPosterior}{posterior distribution for latent traits when using EM algorithm}
#'   \item{Theta}{matrix of quadrature nodes, where each row matches the respective element
#'     of \code{Prior}. \code{NULL} for methods without fixed nodes (e.g., \code{'MHRM'} and
#'     \code{'MCEM'}). For \code{method = 'AQEM'} the nodes differ between response patterns}
#'   \item{quadpts}{number of quadrature nodes per dimension (\code{NaN} if not applicable)}
#'   \item{theta_lim}{range of the quadrature nodes}
#'   \item{key}{if supplied, the data scoring key}
#'   \item{nfact}{number of latent traits/factors}
#'   \item{nitems}{number of items}
#'   \item{ngroups}{number of groups}
#'   \item{groupNames}{character vector of unique group names}
#'   \item{group}{a character vector indicating the group membership}
#'   \item{invariance}{a character vector indicating \code{invariance} input from \code{\link{multipleGroup}}}
#'   \item{secondordertest}{a logical indicating whether the model passed the second-order test,
#'     which checks that the estimates are at a (possibly local) maximum of the likelihood
#'     (see \code{\link{secondOrderTest}})}
#'   \item{SEMconv}{logical; did the supplemented EM information matrix converge? Will be \code{NA}
#'     if not applicable}
#'   \item{time}{estimation time, broken into different sections}
#'   \item{DIF_coefficients}{model coefficients stored by \code{\link{DIF}}, if available}
#' }
#'
#' The following elements are mainly useful when writing functions or packages that build on
#' \code{mirt}. They reflect how the models are stored, and so are more likely to change
#' between versions. Elements that do not apply to a model are generally \code{NULL} or empty.
#'
#' \describe{
#'   \item{pars}{list of the S4 item objects, followed by the object of the latent trait distribution.
#'     With several groups this is a list of single-group models, one per group
#'     (see also \code{\link{extract.item}} and \code{\link{extract.group}})}
#'   \item{itemloc}{integer vector locating the first column of each item in \code{tabdatalong} and
#'     \code{fulldatalong}, followed by the total number of columns plus 1}
#'   \item{Etable}{list with the results of the final E-step for each group. The element \code{r1}
#'     has the expected number of responses at each quadrature node (rows) in each category of the
#'     items (columns, in the order of \code{tabdatalong})}
#'   \item{dentype}{type of density used for the latent traits}
#'   \item{exploratory}{logical; is the model exploratory?}
#'   \item{pis}{estimated class proportions of mixture models}
#'   \item{prodlist}{list of the factors that form each product term (e.g., \code{(F1*F2)})}
#'   \item{bfactor}{list with the quantities used by the dimension reduction algorithm of
#'     \code{\link{bfactor}}}
#'   \item{nconstrain}{list of the negative equality constraints}
#'   \item{parprior}{list of the prior distributions of the parameters}
#'   \item{item_args}{the \code{item_args} input}
#'   \item{customItems, customGroup}{user-defined item types and latent density}
#'   \item{CUSTOM.IND}{integer vector indicating the items whose response functions are evaluated in R}
#'   \item{completely_missing}{row numbers of the input data that were removed because all
#'     responses were missing}
#'   \item{itemdesign}{the \code{itemdesign} input}
#'   \item{formulas}{list of the formulas for the fixed, random, and item effects}
#'   \item{nfixedeffects, fixed.design}{number of fixed effects, and their design matrix, for the
#'     item selected with \code{item}}
#'   \item{random, lr.random}{lists of the S4 random effect objects for the items and for the latent
#'     traits, respectively (see \code{\link{mixedmirt}})}
#'   \item{lrPars, lrformulas}{S4 object of the latent regression model, and its formulas}
#'   \item{MHcand}{tuning variance of the Metropolis-Hastings candidate distribution for the latent
#'     traits (see \code{MHcand} in the \code{technical} argument of \code{\link{mirt}})}
#'   \item{MHaccept}{average Metropolis-Hastings acceptance ratio(s)}
#' }
#'
#' @param ... additional arguments to pass to \code{summary()} (e.g., for different factor rotations)
#' @aliases extract.mirt
#' @export extract.mirt
#' @param x mirt model of class 'SingleGroupClass', 'MultipleGroupClass', 'MixedClass',
#'   'DiscreteClass', or 'MixtureClass'
#' @param what a character string indicating what to extract (see above)
#' @param item if necessary, which item to extract information from.
#'   Defaults to 1 if not specified
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords extract
#' @seealso \code{\link{extract.group}}, \code{\link{extract.item}}, \code{\link{mod2values}}
#' @export extract.item
#' @examples
#'
#' \donttest{
#' mod <- mirt(Science, 1)
#'
#' extract.mirt(mod, 'logLik')
#' extract.mirt(mod, 'K')  # unique categories for each item
#'
#' # quadrature nodes and their weights
#' head(data.frame(extract.mirt(mod, 'Theta'), prior=extract.mirt(mod, 'Prior')[[1]]))
#'
#' # multiple group model
#' grp <- rep(c('G1', 'G2'), each = nrow(Science)/2)
#' mod2 <- multipleGroup(Science, 1, grp)
#'
#' grp1 <- extract.group(mod2, 1) #extract single group model
#' extract.mirt(mod2, 'parvec')
#' extract.mirt(grp1, 'parvec')
#' extract.mirt(mod2, 'means')  # one element per group
#'
#' }
extract.mirt <- function(x, what, item = 1, ...){
    if(what == 'DIF_coefficients')
        return(attr(x, 'DIF_coefficients'))
    if(what %in% c('F', 'Frot')){
        so <- if(what == 'F') summary(x, rotate = 'none', verbose=FALSE, ...)
        else summary(x, verbose=FALSE, ...)
        F <- if(is(x, 'MultipleGroupClass') || is(x, 'MixtureClass'))
            lapply(so, \(y) y$rotF) else so$rotF
    }
    ret <- switch(what,
                  G2 = x@Fit$G2,
                  logLik = x@Fit$logLik,
                  p = x@Fit$p,
                  TLI = x@Fit$TLI,
                  CFI = x@Fit$CFI,
                  RMSEA = x@Fit$RMSEA,
                  df = x@Fit$df,
                  AIC = , HQ = , BIC = , SABIC = information_criteria(x)[[what]],
                  method = x@Options$method,
                  logPrior = x@Fit$logPrior,
                  logPost = x@Fit$logLik + x@Fit$logPrior,
                  SElogLik = x@Fit$SElogLik,
                  N = nrow(x@Data$data),
                  Call = x@Call,
                  optimizer = x@Options$Moptim,
                  accelerate = x@Options$accelerate,
                  TOL = x@Options$TOL,
                  NCYCLES = x@Options$NCYCLES,
                  SE.type = if(isTRUE(x@Options$SE)) x@Options$SE.type,
                  technical = x@Options$technical,
                  Theta = extract_nodes(x),
                  quadpts = x@Options$quadpts,
                  theta_lim = x@Options$theta_lim,
                  means = extract_latent_moments(x)$gmeans,
                  cov = extract_latent_moments(x)$gcov,
                  lr.betas = if(length(x@ParObjects$lrPars)) x@ParObjects$lrPars@beta,
                  K = x@Data$K,
                  mins = x@Data$mins,
                  itemtype =  x@Model$itemtype,
                  itemnames = colnames(x@Data$data),
                  parvec = x@Internals$shortpars,
                  vcov = x@vcov,
                  constrain = x@Model$constrain,
                  nconstrain = x@Model$nconstrain,
                  iterations = x@OptimInfo$iter,
                  LLhistory = x@Internals$collectLL,
                  exp_resp = x@Internals$Pl,
                  converged = x@OptimInfo$converged,
                  condnum = x@OptimInfo$condnum,
                  key = x@Internals$key,
                  nfact = x@Model$nfact,
                  nitems = ncol(x@Data$data),
                  ngroups = x@Data$ngroups,
                  model = x@Model$model,
                  group = x@Data$group,
                  Prior = x@Internals$Prior,
                  secondordertest = x@OptimInfo$secondordertest,
                  SEMconv = x@OptimInfo$SEMconv,
                  data = if(is.null(x@Data$contdata)) x@Data$data else crm_raw_data(x),
                  covdata = x@Data$covdata,
                  tabdata = x@Data$tabdata,
                  freq = x@Data$Freq,
                  F = F,
                  Frot = F,
                  tabdatalong = x@Data$tabdatalong,
                  fulldatalong = x@Data$fulldata,
                  groupNames = x@Data$groupNames,
                  time = x@time,
                  survey.weights = x@Internals$survey.weights,
                  survey.strata = x@Internals$survey.strata,
                  survey.clusters = x@Internals$survey.clusters,
                  survey.weights.type = if(is.null(x@Internals$survey.weights.type)) 'frequency'
                      else x@Internals$survey.weights.type,
                  rowID = x@Data$rowID,
                  factorNames=x@Model$factorNames,
                  EMhistory=x@Internals$EMhistory,
                  invariance=x@Model$invariance,
                  bfactor=x@Internals$bfactor,
                  thetaPosterior=x@Internals$thetaPosterior,
                  # mainly for developers
                  parprior = x@Model$parprior,
                  pars = x@ParObjects$pars,
                  lrPars = x@ParObjects$lrPars,
                  random = x@ParObjects$random,
                  lr.random = x@ParObjects$lr.random,
                  Etable = extract_Etable(x),
                  MHcand = x@OptimInfo$cand.t.var,
                  MHaccept = x@OptimInfo$aveAR,
                  formulas = x@Model$formulas,
                  lrformulas=if(length(x@ParObjects$lrPars)) x@ParObjects$lrPars@formula,
                  itemdesign = x@Data$itemdesign,
                  nfixedeffects=extract_group_pars(x)[[1L]][[item]]@nfixedeffects,
                  fixed.design=extract_group_pars(x)[[1L]][[item]]@fixed.design,
                  itemloc = x@Model$itemloc,
                  CUSTOM.IND = x@Internals$CUSTOM.IND,
                  dentype = x@Options$dentype,
                  pis = x@Model$pis,
                  nestpars=x@Model$nestpars,
                  HYPER = if(!is.null(x@Model$hyper)) hyper_values(x@Model$hyper),
                  nest=x@Model$nestpars,
                  prodlist=x@Model$prodlist,
                  completely_missing=x@Data$completely_missing,
                  customGroup=x@Internals$customGroup,
                  customItems=x@Internals$customItems,
                  gpcm_mats=x@Internals$gpcm_mats,
                  monopoly.k=x@Internals$monopoly.k,
                  item_args=x@Internals$item_args,
                  grsm.block=x@Data$grsm.block,
                  rsm.block=x@Data$rsm.block,
                  exploratory=x@Options$exploratory,
                  stop(sprintf("Could not extract element \'%s\'", what), call.=FALSE))
        ret
}

# list with the item and group objects of each group
extract_group_pars <- function(x){
    pars <- x@ParObjects$pars
    if(is(pars[[1L]], 'AllModelClass')) lapply(pars, function(y) y@ParObjects$pars)
    else list(pars)
}

# Quadrature nodes. The matrix stored by the stochastic methods contains the starting values of
# the person draws, unless it was supplied by the user (fixedTheta, stored as method = 'none')
extract_nodes <- function(x){
    method <- x@Options$method
    if(method %in% c('MHRM', 'MIXED', 'SEM')) return(NULL)
    if(!(method %in% c('QMCEM', 'MCEM', 'AQEM'))) return(x@Model$Theta)
    Theta <- x@Internals$Theta
    attr(Theta, 'AQ') <- NULL
    Theta
}

extract_Etable <- function(x){
    ret <- x@Internals$Etable
    if(length(ret)) names(ret) <- x@Data$groupNames
    ret
}

# latent means and covariances with the factor names, in a list by group when there are several
extract_latent_moments <- function(x){
    fnames <- x@Model$factorNames
    ret <- lapply(extract_group_pars(x), function(pars){
        gp <- pars[[length(pars)]]
        if(gp@itemclass < 0L) return(NULL) # user-defined or discrete densities
        gp <- ExtractGroupPars(gp)
        nfact <- length(gp$gmeans)
        names(gp$gmeans) <- fnames[seq_len(nfact)]
        dimnames(gp$gcov) <- list(fnames[seq_len(nfact)], fnames[seq_len(nfact)])
        gp
    })
    if(is.null(ret[[1L]])) return(NULL)
    if(length(ret) == 1L) return(ret[[1L]])
    names(ret) <- x@Data$groupNames
    list(gmeans=lapply(ret, function(gp) gp$gmeans), gcov=lapply(ret, function(gp) gp$gcov))
}
