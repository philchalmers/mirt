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
#'   \item{K}{an integer vector indicating the number of response categories for each item}
#'   \item{mins}{an integer vector indicating the lowest category of each item in the input \code{data}}
#'   \item{model}{input model syntax}
#'   \item{method}{estimation method used}
#'   \item{itemtype}{a vector of item types for each respective item (e.g., 'graded', '2PL', etc)}
#'   \item{itemnames}{a vector of item names from the input data}
#'   \item{factorNames}{a vector of factor names from the model definition}
#'   \item{rowID}{an integer vector indicating all valid row numbers used in the model estimation
#'    (when all cases are used this will be \code{1:nrow(data)})}
#'   \item{data}{raw input data of item responses}
#'   \item{covdata}{the input data used as covariates}
#'   \item{tabdatalong}{similar to \code{tabdata}, however the responses have been transformed into
#'     dummy coded variables}
#'   \item{fulldatalong}{analogous to \code{tabdatafull}, but for the raw input data instead of the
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
#'   \item{constrain}{a list of item parameter constraints to indicate which item parameters were equal
#'     during estimation}
#'   \item{Prior}{prior density distribution for the latent traits}
#'   \item{thetaPosterior}{posterior distribution for latent traits when using EM algorithm}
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
#' # multiple group model
#' grp <- rep(c('G1', 'G2'), each = nrow(Science)/2)
#' mod2 <- multipleGroup(Science, 1, grp)
#'
#' grp1 <- extract.group(mod2, 1) #extract single group model
#' extract.mirt(mod2, 'parvec')
#' extract.mirt(grp1, 'parvec')
#'
#' }
extract.mirt <- function(x, what, item = 1, ...){
    if(what == 'DIF_coefficients')
        return(attr(x, 'DIF_coefficients'))
    if(what %in% c('F', 'Frot')){
        so <- if(what == 'F') summary(x, rotate = 'none', verbose=FALSE, ...)
        else summary(x, verbose=FALSE, ...)
        F <- if(is(x, 'MultipleGroupClass'))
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
                  # undocumented
                  factorNames = x@Model$factorNames,
                  parprior = x@Model$parprior,
                  pars = x@ParObjects$pars,
                  lrPars = x@ParObjects$lrPars,
                  random = x@ParObjects$random,
                  formulas = x@Model$formulas,
                  lrformulas=x@ParObjects$lrPars@formula,
                  itemdesign = x@Data$itemdesign,
                  nfixedeffects=x@ParObjects$pars[[item]]@nfixedeffects,
                  fixed.design=x@ParObjects$pars[[item]]@fixed.design,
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
