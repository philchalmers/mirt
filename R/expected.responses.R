#' Expected item responses given latent trait estimates
#'
#' Computes the response that each person would be expected to give to each item, based on
#' their latent trait estimate (e.g., from \code{\link{fscores}}). Comparing these to the
#' observed responses helps locate which items were answered in an unusual way (e.g., a person with a
#' high trait estimate who selected a very low category on one item). Whereas
#' \code{\link{personfit}} summarizes the fit of a person's whole response pattern, this function
#' describes the individual responses.
#'
#' Use \code{aberrant = TRUE} to list only the unexpected responses. For each observed response this
#' finds the probability of a response at least as extreme, in the same direction, for a person with
#' the given trait estimate. For dichotomous items this is simply the probability of the observed
#' response. More formally, for an observed response \eqn{x} with expected value
#' \eqn{E(X|\theta)} this is \eqn{P(X \le x | \theta)} when \eqn{x < E(X|\theta)}, and
#' \eqn{P(X \ge x | \theta)} otherwise. These probabilities are easier to interpret than
#' standardized residuals, which can look large for single items even when the response is not
#' unusual; for instance, a standardized residual beyond 2 in absolute value for a dichotomous item
#' only requires a response with a probability below .20.
#'
#' The flagged responses are intended for screening rather than as formal tests. Many responses
#' are evaluated at once, so some will be flagged even when the model is correct. Also, because each
#' response contributed to its person's trait estimate, unusual responses can look
#' less unusual than they are, particularly in short tests.
#'
#' Expected values assume that the item categories are ordered, and are therefore not meaningful for
#' unordered items (e.g., \code{itemtype = 'nominal'} applied to unordered categories). For count
#' itemtypes with no upper bound (e.g., \code{'poisson'}) all counts larger than those observed
#' in the data are treated as one category, as in \code{\link{expected.item}}.
#'
#' @aliases expected.responses
#' @param x an estimated model of class \code{SingleGroupClass}, \code{MultipleGroupClass}, or
#'   \code{DiscreteClass}
#' @param Theta a matrix of latent trait estimates with one row per person, typically
#'   from \code{\link{fscores}}. Columns that are not latent traits (e.g., the standard errors
#'   from \code{full.scores.SE = TRUE}) are ignored if the matrix has column names. For
#'   \code{\link{mdirt}} models these are the posterior classification probabilities, and the
#'   expected responses are averaged over the classes. Infinite estimates (e.g., from
#'   \code{method = 'ML'}) are replaced by -20 or 20
#' @param response.pattern an optional matrix or data.frame of observed responses matching the rows
#'   of \code{Theta}, required for \code{aberrant = TRUE} if \code{Theta} was obtained with the
#'   \code{response.pattern} input in \code{\link{fscores}}. By default the
#'   data used to fit the model are used
#' @param aberrant logical; return a \code{data.frame} containing the unexpected
#'   responses instead of the matrix of expected responses?
#' @param cutoff responses with a probability less than or equal to this value are returned when
#'   \code{aberrant = TRUE}. Use 1 to return all observed responses
#' @param rotate,Target rotation used to obtain \code{Theta}; only relevant for exploratory models.
#'   These must match the inputs that were passed to \code{\link{fscores}}, and have the same defaults
#'
#' @return By default, a matrix of expected responses with one row per person and one column per
#'   item, on the same scale as the data (see \code{mins} in \code{\link{extract.mirt}}).
#'   Rows with missing trait estimates are \code{NA}.
#'
#'   If \code{aberrant = TRUE}, a \code{data.frame} with one row per flagged response, sorted from
#'   the least to most probable, containing
#'   \describe{
#'     \item{person}{row number in \code{Theta}}
#'     \item{item}{item name}
#'     \item{observed}{observed response}
#'     \item{expected}{expected response}
#'     \item{std.resid}{standardized residual, where negative values indicate a response
#'       lower than expected}
#'     \item{prob}{probability of a response at least this extreme (see Details)}
#'   }
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords expected value person fit
#' @seealso \code{\link{fscores}}, \code{\link{personfit}}, \code{\link{expected.item}},
#'   \code{\link{expected.test}}
#' @export expected.responses
#' @examples
#'
#' mod <- mirt(Science, 1)
#' Theta <- fscores(mod)
#' head(expected.responses(mod, Theta)) # expected
#' head(Science) # observed
#'
#' # least expected responses given the trait estimates
#' out <- expected.responses(mod, Theta, aberrant = TRUE)
#' head(out)
#'
#' # complete response pattern for the first flagged person
#' Science[out$person[1], ]
#' Theta[out$person[1], ]
#'
#' \donttest{
#'
#' # high ability person who misses the easiest item
#' set.seed(1)
#' a <- matrix(rlnorm(20, .2, .2))
#' d <- matrix(seq(-2, 2, length.out = 20))
#' dat <- simdata(a, d, 1000, itemtype = '2PL')
#' dat[1, ] <- c(rep(1, 19), 0)
#' mod <- mirt(dat, 1)
#' Theta <- fscores(mod)
#' Theta[1, ]
#' out <- expected.responses(mod, Theta, aberrant = TRUE)
#' subset(out, person == 1)
#'
#' # number of unexpected responses for each item
#' table(out$item)
#'
#' # response patterns that were not used to fit the model
#' newdat <- rbind(rep(0:1, each = 10), rep(1:0, each = 10))
#' Theta <- fscores(mod, response.pattern = newdat)
#' expected.responses(mod, Theta)
#' expected.responses(mod, Theta, response.pattern = newdat,
#'                    aberrant = TRUE, cutoff = .15)
#'
#' }
expected.responses <- function(x, Theta, response.pattern = NULL, aberrant = FALSE, cutoff = .05,
                               rotate = 'oblimin', Target = NULL){
    if(missing(x)) missingMsg('x')
    if(missing(Theta)) missingMsg('Theta')
    crm_unsupported(x, 'expected.responses')
    if(!is(x, 'SingleGroupClass') && !is(x, 'MultipleGroupClass') && !is(x, 'DiscreteClass'))
        stop('expected.responses() not supported for supplied class', call.=FALSE)
    if(is.list(Theta) && !is.data.frame(Theta))
        stop('Theta must be a single matrix of trait estimates, not a list', call.=FALSE)
    stopifnot("cutoff must be a single value between 0 and 1" =
                  is.numeric(cutoff) && length(cutoff) == 1L && isTRUE(cutoff >= 0 && cutoff <= 1))
    discrete <- is(x, 'DiscreteClass')
    itemnames <- extract.mirt(x, 'itemnames')
    J <- length(itemnames)
    K <- extract.mirt(x, 'K')
    mins <- extract.mirt(x, 'mins')
    rowID <- extract.mirt(x, 'rowID')
    completely_missing <- extract.mirt(x, 'completely_missing')
    Ndata <- length(rowID) + length(completely_missing)
    Theta <- expected.responses_Theta(x, Theta, discrete=discrete)
    N <- nrow(Theta)
    is_missing <- rowSums(is.na(Theta)) > 0

    # group membership
    ngroups <- extract.mirt(x, 'ngroups')
    group <- rep(1L, N)
    if(ngroups > 1L){
        if(!is.null(response.pattern))
            stop(paste0('response.pattern input cannot be used with multiple-group models. ',
                        'Please use extract.group() and supply this object instead'), call.=FALSE)
        if(N != Ndata)
            stop(paste0('Theta must have one row for each row of the data in multiple-group ',
                        'models. To use other values please use extract.group() and supply ',
                        'this object instead'), call.=FALSE)
        group <- rep(NA_integer_, N)
        group[rowID] <- match(as.character(extract.mirt(x, 'group')),
                              extract.mirt(x, 'groupNames'))
    }

    # observed responses, scored from 0
    if(aberrant){
        if(is.null(response.pattern)){
            if(N != Ndata)
                stop(paste0('Theta does not have the same number of rows as the data. Please ',
                            'supply the observed responses to response.pattern'), call.=FALSE)
            obs <- matrix(NA_real_, N, J)
            obs[rowID, ] <- as.matrix(extract.mirt(x, 'data'))
        } else {
            if(is.data.frame(response.pattern)) response.pattern <- as.matrix(response.pattern)
            if(!is.matrix(response.pattern)) response.pattern <- matrix(response.pattern, 1L)
            if(nrow(response.pattern) != N || ncol(response.pattern) != J)
                stop(paste0('response.pattern must have one row for each row in Theta, and one ',
                            'column for each item'), call.=FALSE)
            obs <- unname(response.pattern)
        }
        obs <- t(t(obs) - mins)
        bad <- colSums(obs < 0 | t(t(obs) > K - 1) | obs != round(obs), na.rm=TRUE) > 0
        if(any(bad))
            stop('response.pattern contains categories not defined by the model for item(s): ',
                 paste(itemnames[bad], collapse=', '), call.=FALSE)
        std.resid <- prob <- matrix(NA_real_, N, J)
    }

    E <- matrix(NA_real_, N, J, dimnames=list(rownames(Theta), itemnames))
    for(g in seq_len(ngroups)){
        pick <- which(group == g & !is_missing)
        if(!length(pick)) next
        pars <- expected.responses_pars(x, g, rotate=rotate, Target=Target)
        for(j in seq_len(J)){
            Thetastar <- if(discrete) x@Model$Theta else Theta[pick, , drop=FALSE]
            if(pars[[j]]@nfixedeffects > 0)
                Thetastar <- cbind(pars[[j]]@fixed.design[rep(1, nrow(Thetastar)), , drop=FALSE],
                                   Thetastar)
            P <- ProbTrace(x=pars[[j]], Theta=Thetastar)
            if(discrete) P <- Theta[pick, , drop=FALSE] %*% P
            score <- matrix(seq_len(ncol(P)) - 1, nrow(P), ncol(P), byrow=TRUE)
            e <- rowSums(P * score)
            E[pick, j] <- e + mins[j]
            if(aberrant){
                y <- obs[pick, j]
                std.resid[pick, j] <- (y - e) / sqrt(rowSums(P * (score - e)^2))
                prob[pick, j] <- pmin(ifelse(y < e, rowSums(P * (score <= y)),
                                             rowSums(P * (score >= y))), 1)
            }
        }
    }
    if(!aberrant) return(E)
    flag <- which(!is.na(prob) & prob <= cutoff, arr.ind=TRUE)
    ret <- data.frame(person=unname(flag[,1L]), item=itemnames[flag[,2L]],
                      observed=(t(t(obs) + mins))[flag], expected=E[flag],
                      std.resid=std.resid[flag], prob=prob[flag])
    ret <- ret[order(ret$prob, ret$person), , drop=FALSE]
    rownames(ret) <- NULL
    ret
}

# keep only the latent trait columns (or class probabilities), replace infinite estimates, and
# add any latent trait product terms
expected.responses_Theta <- function(x, Theta, discrete){
    if(discrete){
        nfact <- nrow(x@Model$Theta)
        nms <- paste0('Class_', seq_len(nfact))
        prodlist <- NULL
    } else {
        nms <- extract.mirt(x, 'factorNames')
        nms <- nms[!grepl('\\(', nms)]
        pars <- x@ParObjects$pars
        if(is(x, 'MultipleGroupClass')) pars <- pars[[1L]]@ParObjects$pars
        prodlist <- attr(pars, 'prodlist')
        nfact <- length(nms)
    }
    Theta <- as.matrix(Theta)
    if(!is.null(colnames(Theta)) && all(nms %in% colnames(Theta)))
        Theta <- Theta[, nms, drop=FALSE]
    if(!is.numeric(Theta) || ncol(Theta) != nfact)
        stop(sprintf('Theta must be a numeric matrix with %i column(s): %s', nfact,
                     paste(nms, collapse=', ')), call.=FALSE)
    if(discrete) return(Theta)
    Theta[is.infinite(Theta)] <- 20 * sign(Theta[is.infinite(Theta)])
    if(length(prodlist)) Theta <- prodterms(Theta, prodlist)
    Theta
}

# item parameters for one group, with the slopes rotated as in fscores() for exploratory models
expected.responses_pars <- function(x, g, rotate, Target){
    pars <- x@ParObjects$pars
    if(!is(x, 'SingleGroupClass')) return(pars[[g]]@ParObjects$pars)
    if(isTRUE(x@Options$exploratory)){
        so <- summary(x, SE = FALSE, rotate=rotate, Target=Target, verbose = FALSE)
        a <- rotateLambdas(so, pars)
        for(i in seq_len(nrow(a)))
            pars[[i]]@par[seq_len(ncol(a))] <- a[i, ]
    }
    pars
}
