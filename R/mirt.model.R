#' Specify the structure of a model
#'
#' Defines which items measure which latent traits, along with other features such as
#' correlated factors, equality constraints, prior distributions, and starting values. The model is
#' written as text using a simple syntax. This text can be passed directly to the \code{model} argument
#' in functions such as \code{\link{mirt}}, in which case \code{mirt.model} does not need to be called.
#'
#' Each line in the syntax has a name on the left and a definition on the right. A latent trait
#' (factor) is defined by listing the items that measure it, separated by commas, or by - to
#' indicate a range of items. For example, the following defines a model with three factors:
#'
#' \preformatted{
#' G = 1-10
#' F = 1-5
#' A = 6-10
#' }
#'
#' Slopes are named according to the order in which the factors are defined. Here, the slopes for
#' \code{G} are called \code{a1}, those for \code{F} are \code{a2}, and those for \code{A} are
#' \code{a3}. The same principle applies to the
#' \code{\link{bfactor}} function, where the slopes for the specific factors come
#' after those for the general factors. Items are referred to by their location in the data, or by
#' their names if the \code{itemnames} argument is supplied.
#'
#' Products between factors are specified by enclosing the left hand term within brackets (e.g.,
#' \code{(F1*F1) = 1-5} creates a quadratic effect for \code{F1}). All other features of the model are
#' defined with the keywords below. Of these, \code{COV}, \code{MEAN}, \code{CONSTRAIN}, and
#' \code{PRIOR} are the most commonly used.
#'
#' If \code{input} is omitted then the syntax is read from the console, where a blank line
#' completes the definition.
#'
#' @section Keywords:
#'
#' \describe{
#'   \item{COV}{Specify the relationship between the latent factors.
#'   Estimating a correlation between factors is declared by joining the two
#'   factors with an asterisk (e.g., F1*F2), or with an asterisk between three or more factors
#'   to estimate all the possible correlations (e.g., F1*F2*F3). Specifications with the same factor
#'   (e.g., F1*F1) will free the variance of said factor instead}
#'
#'  \item{MEAN}{A comma separated list specifying which latent factor means to freely estimate.
#'   E.g., \code{MEAN = F1, F2} will free the latent means for factors F1 and F2}
#'
#' \item{CONSTRAIN}{A bracketed, comma separated list specifying equality constraints between items.
#'   The input format is
#'   \code{CONSTRAIN = (items, ..., parameterName(s)),
#'   (items, ..., parameterName)}.
#'
#'   For example, in a single group 10-item dichotomous tests, using the default 2PL model,
#'   the first and last 5 item slopes (a1) can be constrained to be equal by using
#'   \code{CONSTRAIN = (1-5, a1), (6-10, a1)}, or some combination
#'   such as \code{CONSTRAIN = (1-3,4,5,a1), (6,7,8-10,a1)}.
#'
#'   When constraining parameters to be equal across items with different parameter names, a
#'   balanced bracketed vector must be supplied. E.g., setting the first slope for item 1 equal to
#'   the second slope in item 3 would be \code{CONSTRAIN = (1, 3, a1, a2)}
#'   }
#'
#'  \item{CONSTRAINB}{A bracketed, comma separated list specifying equality constraints between groups.
#'   The input format is \code{CONSTRAINB = (items, ..., parameterName),
#'   (items, ..., parameterName)}.
#'
#'   For example, in a two group 10-item dichotomous tests, using the default 2PL model, the first
#'   5 item slopes (a1) can be constrained to be equal across both groups by using
#'   \code{CONSTRAINB = (1-5, a1)}, or some combination such as \code{CONSTRAINB = (1-3,4,5,a1)}}
#'
#' \item{PRIOR}{A bracketed, comma separated list specifying prior parameter distributions.
#'   The input format is
#'   \code{PRIOR = (items, ..., parameterName, priorType, val1, val2),
#'   (items, ..., parameterName, priorType, val1, val2)}, or with named arguments
#'   \code{PRIOR = (items=..., parname=..., prior=norm, mean=..., sd=...)}.
#'   For example, in a single group 10-item dichotomous tests, using the default 2PL model,
#'   defining a normal prior of N(0,2) for the first 5 item intercepts (d) can be defined by
#'   \code{PRIOR = (1-5, d, norm, 0, 2)}
#'
#'   Priors only apply to parameters that are freely estimated. If some of the listed items have the
#'   parameter fixed then these are skipped, and keep their fixed values
#'
#'   Currently supported priors are of the form: \code{(items, norm, mean, sd)}
#'   for the normal/Gaussian, \code{(items, lnorm, log_mean, log_sd)} for log-normal,
#'   \code{(items, beta, alpha, beta)} for beta, and \code{(items, expbeta, alpha, beta)}
#'   for the beta distribution after applying the
#'   function \code{\link{plogis}} to the input value (note, this is specifically for applying a beta
#'   prior to the lower-bound parameters in 3/4PL models). Note that the beta prior
#'   specification focuses on the mode of the beta distribution centered around
#'   the value \eqn{\frac{\alpha}{(\alpha + \beta)}} rather than the mean; for the
#'   mean of the beta distribution specify \code{alpha + 1} and \code{beta + 1} instead
#'
#'   For the \code{norm} and \code{lnorm} priors the mean and SD values may also be names
#'   (beginning with a letter), such as \code{PRIOR = (1-20, a1, lnorm, mu_a, sd_a)}. Each name is a
#'   hyperparameter that is estimated with the model, and must be declared in \code{HYPER} (see
#'   below). The same name used in several entries, items, or groups refers to one shared
#'   hyperparameter}
#'
#' \item{HYPER}{A bracketed, comma separated list declaring the hyperparameters used by
#'   hierarchical priors in \code{PRIOR}, along with their hyperpriors. The input format is
#'   \code{HYPER = (name, priorType, val1, val2)} or, with named arguments,
#'   \code{HYPER = (name=..., prior=..., ...)}. Supported hyperpriors are \code{none}
#'   (flat; no values), \code{norm} with arguments \code{mean, sd} (for hyperparameters used as
#'   prior means), and \code{invgamma} with arguments \code{shape, scale}, an inverse-gamma
#'   distribution on the squared SD (for hyperparameters used as prior SDs).
#'   For example,
#'
#'   \code{PRIOR = (items=1-20, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a)}
#'
#'   \code{HYPER = (name=mu_a, prior=norm, mean=0, sd=1), (name=sd_a, prior=none)}
#'
#'   shrinks the log-slopes toward a common estimated mean, with an estimated spread.
#'   \code{HYPER} applies to all groups, and cannot be given group brackets; group-specific
#'   hyperparameters are obtained by using different names in group-specific
#'   \code{PRIOR [group] = ...} entries. See the section on hierarchical priors below for further
#'   details.
#'
#'   Hierarchical priors can be combined with equality constraints (e.g., \code{CONSTRAIN},
#'   \code{CONSTRAINB}, or \code{invariance} in \code{\link{multipleGroup}}). Parameters that are
#'   constrained to be equal count as one parameter, and so have one prior}
#'
#' \item{LBOUND}{A bracketed, comma separated list specifying lower bounds for estimated
#'   parameters (used in optimizers such as \code{L-BFGS-B} and \code{nlminb}).
#'   The input format is \code{LBOUND = (items, ..., parameterName, value),
#'   (items, ..., parameterName, value)}.
#'
#'   For example, in a single group 10-item dichotomous tests, using the 3PL model and
#'   setting lower bounds for the 'g' parameters for the first 5 items to 0.2 is accomplished with
#'   \code{LBOUND = (1-5, g, 0.2)}}
#'
#' \item{UBOUND}{same as LBOUND, but specifying upper bounds in estimated parameters}
#'
#' \item{START}{A bracketed, comma separated list specifying the starting values for individual parameters.
#'   The input is of the form \code{(items, ..., parameterName, value)}. For instance, setting the 10th and
#'   12th to 15th item slope parameters (a1) to 1.0 is specified with \code{START = (10, 12-15, a1, 1.0)}
#'
#'   For more control of the starting values pass the argument \code{pars = 'values'} through
#'   whatever estimation function is being used}
#'
#' \item{FIXED}{A bracketed, comma separated list specifying which parameters should be fixed at their
#'   starting values (i.e., not freely estimated).
#'   The input is of the form \code{(items, ..., parameterName)}. For instance, fixing the 10th and
#'   12th to 15th item slope parameters (a1) is accomplished with \code{FIXED = (10, 12-15, a1)}
#'
#'   For more control of the estimated values pass the argument \code{pars = 'values'} through
#'   whatever estimation function is being used}
#'
#' \item{FREE}{Equivalent to the \code{FIXED} input, except that parameters are freely estimated instead
#'   of fixed at their starting value}
#'
#' \item{NEXPLORE}{Number of exploratory factors to extract. Usually this is not required
#'   because passing a numeric value to the \code{model} argument in the estimation function
#'   will generate an exploratory factor analysis model, however if different start values,
#'   priors, lower and upper bounds, etc, are desired then this input can be used}
#'
#' }
#'
#' @section Keywords for specific groups:
#'
#' In multiple-group models the keywords
#' \code{CONSTRAIN, CONSTRAINB, PRIOR, FIXED, FREE, START, UBOUND, LBOUND} apply to all groups by
#' default. To apply them to specific groups only, include the group names in square brackets before
#' the = sign, separated by commas. For example, the following constrains the slopes of five items to
#' be equal in the group called "male", and then in both the "male" and "female" groups:
#'
#' \code{CONSTRAIN [male] = (1-5, a1)}
#'
#' \code{CONSTRAIN [male, female] = (1-5, a1)}
#'
#' Groups can also be excluded using the \code{-} operator. For example, this applies
#' between-group constraints to all groups except "Group2" and "Group3":
#'
#' \code{CONSTRAINB [-Group2, -Group3] = (1-5, a1)}
#'
#' Finally, use \code{GROUP} in place of the items to refer to the parameters of the latent trait
#' distribution, such as its means and variances. For example, to set the starting value of the
#' variance parameter (\code{COV_11}) to 1.5:
#'
#' \code{START = (GROUP, COV_11, 1.5)}
#'
#' @section Named arguments:
#'
#' Each entry of the bracketed keywords
#' (\code{CONSTRAIN, CONSTRAINB, START, LBOUND, UBOUND, FIXED, FREE, PRIOR, HYPER})
#' may also be written with named arguments, which are matched the same way R
#' matches the arguments of a function call. For example, the following are equivalent:
#'
#' \code{PRIOR = (1-10, a1, norm, 0, 1)}
#'
#' \code{PRIOR = (items=1-10, parname=a1, prior=norm, mean=0, sd=1)}
#'
#' \code{PRIOR = (prior=norm, sd=1, mean=0, items=1-10, parname=a1)}
#'
#' \code{PRIOR = (1-10, a1, norm, sd=1, mean=0)}
#'
#' The arguments of each keyword, in positional order, are
#'
#' \describe{
#'   \item{\code{CONSTRAIN}, \code{CONSTRAINB}, \code{FIXED}, \code{FREE}}{\code{items, parname}}
#'   \item{\code{START}, \code{LBOUND}, \code{UBOUND}}{\code{items, parname, value}}
#'   \item{\code{PRIOR}}{\code{items, parname, prior}, followed by the arguments of the chosen prior:
#'     \code{mean, sd} for \code{prior=norm}, \code{meanlog, sdlog} for \code{prior=lnorm}, and
#'     \code{alpha, beta} for \code{prior=beta} and \code{prior=expbeta}
#'     (\code{alpha} and \code{beta} are the \code{shape1} and \code{shape2} arguments of
#'     \code{\link{dbeta}})}
#'   \item{\code{HYPER}}{\code{name, prior}, followed by the arguments of the chosen hyperprior:
#'     none for \code{prior=none}, \code{mean, sd} for \code{prior=norm}, and
#'     \code{shape, scale} for \code{prior=invgamma}}
#' }
#'
#' Arguments are matched by exact name first, then by unique partial name (e.g., \code{par=a1} or
#' \code{s=1} for \code{sd}), and any remaining unnamed values fill the unmatched arguments
#' from left to right. An exact name is never treated as a partial match of a different argument
#' (\code{sd} never matches \code{sdlog}), and a partial name that could refer to more than
#' one argument (e.g., \code{p}, which could be \code{parname} or \code{prior}) is an error.
#' Unknown, repeated, missing, or surplus arguments are also errors, which are reported when
#' \code{mirt.model()} is called. A missing or extra bracket at the start or end of a definition, such as
#' \code{CONSTRAIN = (1-5, a1}, is corrected with a warning when the meaning is clear.
#'
#' When an entry contains no named arguments the original positional form is used, in which
#' the leading values form a list of any length of items (e.g., \code{(1-3, 5, 6, a1)}).
#' When names are used, \code{items} is a single value, so several item
#' specifications must be combined with \code{c()}, as in
#' \code{CONSTRAIN = (items=c(1-3, 5, 6), parname=a1)}. Likewise,
#' \code{CONSTRAIN = (items=c(1, 3), parname=c(a1, a2))} constrains the first slope of item 1
#' to equal the second slope of item 3. Item names, ranges, and the \code{GROUP} keyword
#' can be used as item specifications in either form.
#'
#' @section Hierarchical priors:
#'
#' Hierarchical priors, declared with \code{HYPER}, are available with the EM-based estimation methods
#' (\code{method = 'EM', 'QMCEM', 'MCEM', 'AQEM'}).
#' Instead of choosing the mean and SD of a prior yourself, these are estimated from the data, so that
#' the parameters of similar items are pulled toward a common value.
#'
#' The estimated hyperparameters are returned in
#' \code{coef(mod)$HYPER} and \code{extract.mirt(mod, 'HYPER')}. They also
#' appear in \code{pars = 'values'} and \code{\link{mod2values}} as rows
#' with \code{item = 'HYPER'} and \code{class = 'HyperPars'}, where the starting values,
#' \code{est}, and hyperpriors may be edited; the item rows gain the columns
#' \code{prior_1_hyper} and \code{prior_2_hyper} naming the linked hyperparameters (the links
#' themselves are always taken from the model syntax).
#'
#' Standard errors of the item parameters treat the final hyperparameter values as fixed (empirical
#' Bayes plug-in), and are therefore slightly optimistic; standard errors of the hyperparameters are
#' not computed. Estimated hyperparameters count as estimated parameters in the degrees of freedom
#' and information criteria, and the log-density of the hyperpriors is included in the
#' reported log-posterior.
#'
#' Regarding the computations, within each EM cycle the items use the current hyperparameter values as
#' fixed priors. After each M-step the prior means are updated to their conditional posterior mode (the
#' precision-weighted average of the linked parameters, on the log scale for \code{lnorm}),
#' and the prior SDs with the marginal (empirical Bayes) EM update
#' \deqn{\hat\sigma^2 = \frac{\sum_k [(z_k - \mu_k)^2 + V_k] + 2\beta}{K + 2\alpha + 2},}
#' where \eqn{z_k} are the \eqn{K} linked parameters, \eqn{V_k} their posterior
#' variances obtained from the item Hessians, and \eqn{\alpha, \beta} the shape and scale
#' of an inverse-gamma hyperprior (\eqn{\alpha = -1, \beta = 0} for \code{none}). The joint
#' posterior mode is not used for the SDs because it is at 0. When the linked parameters vary
#' no more than their sampling error suggests, the marginal estimate of an SD is itself 0;
#' a warning is then given, and fixing the SD or using an \code{invgamma} hyperprior is
#' recommended.
#'
#' Parameters that are constrained to be equal enter these updates once, as a single \eqn{z_k}, where
#' \eqn{V_k} uses the information from all of the items involved. If their priors in
#' \code{PRIOR} differ, such as when groups have their own hyperparameters, then the prior of the first
#' parameter in the constraint that has one is used.
#'
#' @param input the model definition. Can either be a string containing the model
#'   syntax, or a Q-matrix, i.e., a \code{matrix} with one row per item and one column per
#'   factor, containing integer or logical values that indicate which factors each item measures.
#'   When using a Q-matrix the covariance terms can be specified with the \code{COV} input
#' @param itemnames a character vector or factor indicating the item names. If a data.frame or
#'   matrix object is supplied the names will be extracted using \code{colnames(itemnames)}.
#'   Supplying this input allows the syntax to be specified with the raw item names rather than
#'   item locations
#' @param file name of an external file that contains the model syntax
#' @param COV a symmetric, logical matrix used to declare which covariance terms are estimated
#' @param quiet logical argument passed to \code{scan()} to suppress console read message
#' @param ... additional arguments for \code{scan()}
#' @return Returns a model specification object to be used in
#'   \code{\link{mirt}}, \code{\link{bfactor}}, \code{\link{multipleGroup}}, or
#'   \code{\link{mixedmirt}}. The \code{x} element contains the syntax, one row per
#'   declaration, and the \code{entries} element contains, for each bracketed keyword row, a
#'   list with the matched arguments of every entry (\code{NULL} for the other rows)
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com} and Alexander Robitzsch
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @export mirt.model
#' @examples
#'
#' \donttest{
#'
#' # interactively through the console (not run)
#' #model <- mirt.model()
#' #  F1 = 1,2,3,4-10
#' #  F2 = 10-20
#' #  (F1*F2) = 1,2,3,4-10
#' #  COV = F1*F2
#'
#'
#' # Or alternatively with a string input
#' s <- 'F1 = 1,2,3,4-10
#'       F2 = 10-20
#'       (F1*F2) = 1,2,3,4-10
#'       COV = F1*F2'
#' model <- mirt.model(s)
#'
#' # strings can also be passed to the estimation functions directly,
#' #   which silently calls mirt.model(). E.g., using the string above:
#' # mod <- mirt(data, s)
#'
#'
#' # Q-matrix specification
#' Q <- matrix(c(1,1,1,0,0,0,0,0,0,1,1,1), ncol=2, dimnames = list(NULL, c('Factor1', 'Factor2')))
#' COV <- matrix(c(FALSE, TRUE, TRUE, FALSE), 2)
#' model <- mirt.model(Q, COV=COV)
#'
#' ## constrain various items slopes and all intercepts in single group model to be equal,
#' #   and use a log-normal prior for all the slopes
#' s <- 'F = 1-10
#'       CONSTRAIN = (1-3, 5, 6, a1), (1-10, d)
#'       PRIOR = (1-10, a1, lnorm, .2, .2)'
#' model <- mirt.model(s)
#'
#' # equivalent specification using named arguments
#' s <- 'F = 1-10
#'       CONSTRAIN = (items=c(1-3, 5, 6), parname=a1), (items=1-10, parname=d)
#'       PRIOR = (items=1-10, parname=a1, prior=lnorm, meanlog=.2, sdlog=.2)'
#' model <- mirt.model(s)
#' model           # syntax and the matched arguments of each entry
#' model$entries   # matched arguments as a list
#'
#' ## hierarchical priors: slopes shrink toward an estimated mean with an estimated SD,
#' #  and the intercepts likewise
#' s <- 'F = 1-10
#'       PRIOR = (items=1-10, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a),
#'               (items=1-10, parname=d,  prior=norm,  mean=mu_d,    sd=sd_d)
#'       HYPER = (name=mu_a, prior=norm, mean=0, sd=1),
#'               (name=sd_a, prior=none), (name=mu_d, prior=none), (name=sd_d, prior=none)'
#' model <- mirt.model(s)
#' # mod <- mirt(dat, model)
#' # coef(mod)$HYPER
#'
#'
#' ## constrain various items slopes and intercepts across groups for use in multipleGroup(),
#' #  and constrain first two slopes within 'group1' to be equal
#' s <- 'F = 1-10
#'       CONSTRAIN = (1-2, a1)
#'       CONSTRAINB = (1-3, 5, 6, a1), (1-10, d)'
#' model <- mirt.model(s)
#'
#'
#' ## specify model using raw item names
#' data(data.read, package = 'sirt')
#' dat <- data.read
#'
#' # syntax with variable names
#' mirtsyn2 <- "
#'        F1 = A1,B2,B3,C4
#'        F2 = A1-A4,C2,C4
#'        MEAN = F1
#'        COV = F1*F1, F1*F2
#'        CONSTRAIN=(A2-A4,a2),(A3,C2,d)
#'        PRIOR = (C3,A2-A4,a2,lnorm, .2, .2),(B3,d,norm,0,.0001)"
#' # create a mirt model
#' mirtmodel <- mirt.model(mirtsyn2, itemnames=dat)
#' # or equivalently:
#' # mirtmodel <- mirt.model(mirtsyn2, itemnames=colnames(dat))
#'
#' # mod <- mirt(dat , mirtmodel)
#'
#' # using sprintf() to functionally fill in information (useful for long tests
#' # or more complex specifications)
#' nitems <- 100
#' s <- sprintf('F = 1-%i
#'       CONSTRAIN = (%s, a1)
#'       CONSTRAINB = (%s, a1), (1-%i, d)',
#'       nitems, "1,2,4,50,100",
#'       paste0(1:45, collapse=','),
#'       nitems)
#' cat(s)
#' model <- mirt.model(s)
#'
#'     }
mirt.model <- function(input = NULL, itemnames = NULL, file = "", COV = NULL, quiet = TRUE, ...)
{
    # split_syn_string vectorized input
    split_syn_string_vec <- function( syn, vecstr ){
        for (vv in vecstr){
            syn <- split_syn_string( syn , vv  )
        }
        return(syn)
    }

    # cleans syntax in a vector from strings vv
    split_syn_string <- function( syn , vv ){
        syn <- as.list(syn )
        syn.vv <- grep( vv , syn )
        LL <- length(syn.vv)
        if (LL>0){
            for (ii in 1:LL){
                ll <- syn.vv[ii]
                syn.ll <- syn[[ll]]
                syn[[ll]] <- split_conc( syn.ll , vv )
            }
        }
        syn <- unlist(syn)
        return(syn)
    }

    # splits a string syn.ll and concatanates it with string vv
    split_conc <- function( syn.ll , vv ){
        g1 <- strsplit( syn.ll , vv , perl=FALSE )[[1]]
        Lg1 <- length(g1)
        vec <- NULL
        if (Lg1 == 1 ){ vec <- c( g1 , vv ) }
        if (Lg1 > 1 ){
            vec <- rep("" , Lg1 + (Lg1-1) )
            vec[ seq( 1 , 2*Lg1 , 2 ) ] <- g1
            vec[ seq( 2 , 2*Lg1 - 1 , 2 ) ] <- vv
            Ls1 <- nchar(syn.ll)
            if ( substring( syn.ll , Ls1 , Ls1 ) == vv ){
                vec <- c( vec , vv )
            }
        }
        return(vec)
    }

    if(!is.null(itemnames)){
        # the following block of code and above functions were largely contributed by Alexander

        # mirt syntax splitted
        inputsyntax <- input
        mirtsyn2 <- gsub( ";" , "\n" , input )
        msyn0 <- strsplit( mirtsyn2 , c(" ") )[[1]]
        syn <- msyn0
        if (is.matrix(itemnames) || is.data.frame(itemnames)){
            items <- colnames(itemnames)
        } else items <- as.character(itemnames)
        tmpmod <- mirt.model(input)
        if(any(tmpmod$x[,1] %in% itemnames))
          stop('Keywords and latent trait/class names must differ from colnames(data)',
               call.=FALSE)

        # admissible strings
        vecstr <- c( "\n" , "\\(" , "=" , "-" , "," , "\\)" )
        # process syntax
        for (vv in vecstr){
            syn <- split_syn_string( syn , vv  )
        }
        # postprocess syntax
        syn <- syn[ syn != "" ]
        syn[ syn == "\\(" ] <- "("
        syn[ syn == "\\)" ] <- ")"

        # substitute variables by numbers
        VV <- length(items)
        useditems <- NULL
        for (vv in 1:VV){
            ind <- which( syn == items[vv] )
            # argument names (followed by '=') and c() calls are not item names
            ind <- ind[!(syn[ind + 1L] %in% c("=", "("))]
            if (length(ind) > 0 ){
                syn[ ind ] <- vv
                useditems <- c( useditems , items[vv] )
            }
        }
        syn <- paste0( syn , collapse="")
        mirtmodel <- mirt.model(syn)
        attr(mirtmodel, 'item_syntax') <- inputsyntax
        return(mirtmodel)
    } else {
        if(is.matrix(input)){
            fnames <- colnames(input)
            if(is.null(fnames)) fnames <- paste0('F', 1:ncol(input))
            string <- c()
            vals <- 1:nrow(input)
            input <- matrix(as.logical(input), nrow(input), ncol(input))
            for(i in seq_len(ncol(input))){
                tmp <- vals[input[,i]]
                if(length(tmp) > 1L){
                    string <- c(string, paste(c(fnames[i], ' = ', paste0(tmp[-length(tmp)], ','),
                                                tmp[length(tmp)], '\n'), collapse=''))
                } else {
                    string <- c(string, paste(c(fnames[i], ' = ', tmp[length(tmp)], '\n'), collapse=''))
                }
            }
            if(!is.null(COV) && any(COV)){
                tmp <- outer(fnames, fnames, FUN=function(x, y) paste0(x, paste0('*', y)))
                sel <- upper.tri(COV,TRUE) & COV
                tmp <- tmp[sel]
                if(length(tmp) > 1L){
                    string <- c(string, paste(c('COV = ', paste0(tmp[-length(tmp)], ','),
                                                          tmp[length(tmp)], '\n'), collapse=''))
                } else {
                    string <- c(string, paste(c('COV = ', tmp[length(tmp)], '\n'), collapse=''))
                }
            }
            input <- paste(string, collapse='')
        }
        if(!is.null(input)){
            lines <- strsplit(input, '\\n')[[1L]]
        } else {
            lines <- scan(file = file, what = "", sep = "\n", strip.white = TRUE,
                          comment.char = "#", quiet = quiet, ...)
        }
        mod <- list(x = mirt.model_statements(lines))
        mod$entries <- mirt.model_entries(mod$x)
      	class(mod) <- 'mirt.model'
      	return(mod)
    }
}

mirt.model_keywords <- function() c('COV', 'MEAN', 'CONSTRAIN', 'CONSTRAINB', 'NEXPLORE',
                                    'PRIOR', 'LBOUND', 'UBOUND', 'START', 'FIXED', 'FREE',
                                    'HYPER')
