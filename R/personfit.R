#' Person fit statistics
#'
#' Identifies people whose response patterns are unusual given the fitted model, such as people who
#' answered difficult items correctly but easy items incorrectly. This may indicate
#' guessing, carelessness, or other problems. See \code{\link{expected.responses}} to find which
#' specific responses were unusual.
#'
#' Computes the Zh statistic (Drasgow, Levine and Williams, 1985), as well as the infit and outfit
#' statistics, for unidimensional and multidimensional models. Large negative values of Zh indicate
#' poor fit, while infit and outfit values close to 1 indicate good fit.
#' A \code{data.frame} is returned containing the responses with the statistics
#' in the rightmost columns.
#'
#' Zh treats the estimated trait scores as if they were the true scores. As a result it varies less
#' than a standard normal variable, and flags fewer people than intended when compared to the usual
#' cutoffs (e.g., -1.645). Use \code{Zh.star = TRUE} to add a version that corrects for this.
#'
#' @section Corrected Zh statistic:
#'
#' \code{Zh.star} is the \eqn{l_z^*} statistic of Snijders (2001), which was extended to polytomous
#' items by Sinharay (2016) and to multidimensional models by Hong, Lin, and Cheng (2021). If \eqn{W}
#' is the log-likelihood of a response pattern minus its expected value, \eqn{S} is the gradient
#' of the log-likelihood with respect to the traits, \eqn{I} is the expected test information,
#' and \eqn{b} contains the covariances between \eqn{W} and \eqn{S}, then
#' \deqn{Zh.star = \frac{W - b'I^{-1}S}{\sqrt{Var(W) - b'I^{-1}b}}}
#' where every term is evaluated at the estimated trait scores. For ML estimates \eqn{S = 0}, while
#' for MAP and WLE estimates this is the same as the \eqn{r_0} term in Snijders (2001). Because
#' \eqn{S} is computed directly, EAP scores and models with items that load on
#' several traits can be used as well.
#'
#' The correction assumes that the item parameters are known and that each trait is measured by
#' a reasonable number of items. In simulations with 10 to 40 items the lower-tail rejection rates
#' were between .04 and .06 at a nominal level of .05, compared to between .004 and .03 for Zh.
#' \code{NA} is returned when the log-likelihood does not vary once the trait has been estimated, such
#' as when a person answered only one item, or when all of the items in a Rasch model are
#' equally difficult.
#'
#' @aliases personfit
#' @param x a computed model object of class \code{SingleGroupClass} or \code{MultipleGroupClass}.
#'   \code{DiscreteClass} and \code{MixtureClass} objects are not currently supported
#' @param method type of factor score estimation method. See \code{\link{fscores}} for more detail
#' @param Theta a matrix of factor scores for each person. If
#'   supplied, arguments typically passed to \code{fscores()} will be ignored and these values will
#'   be used instead
#' @param stats.only logical; return only the person fit statistics without their associated
#'   response pattern?
#' @param return.resids logical; return the residuals for each person and item instead? If \code{TRUE}
#'   will return a named list containing N by J matrices of the standardized and unstandardized
#'   residuals
#' @param Zh.star logical; include the Zh statistic that is corrected for the use of estimated trait
#'   scores (also known as \eqn{l_z^*})? See the section below for details
#' @param ... additional arguments to be passed to \code{fscores()}
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords person fit
#' @export personfit
#'
#' @seealso
#' \code{\link{itemfit}}
#'
#' @references
#'
#' Drasgow, F., Levine, M. V., & Williams, E. A. (1985). Appropriateness measurement with
#' polychotomous item response models and standardized indices.
#' \emph{British Journal of Mathematical and Statistical Psychology, 38}, 67-86.
#'
#' Hong, M., Lin, L., & Cheng, Y. (2021). Asymptotically corrected person fit statistics for
#' multidimensional constructs with simple structure and mixed item types.
#' \emph{Psychometrika, 86}, 464-488. \doi{10.1007/s11336-021-09756-3}
#'
#' Reise, S. P. (1990). A comparison of item- and person-fit methods of assessing model-data fit
#' in IRT. \emph{Applied Psychological Measurement, 14}, 127-137.
#'
#' Sinharay, S. (2016). Asymptotically correct standardization of person-fit statistics beyond
#' dichotomous items. \emph{Psychometrika, 81}, 992-1013. \doi{10.1007/s11336-015-9465-x}
#'
#' Snijders, T. A. B. (2001). Asymptotic null distribution of person fit statistics with estimated
#' person parameter. \emph{Psychometrika, 66}, 331-342. \doi{10.1007/BF02294437}
#'
#' Wright B. D. & Masters, G. N. (1982). \emph{Rating scale analysis}. MESA Press.
#'
#'
#' @examples
#'
#' \donttest{
#'
#' #make some data
#' set.seed(1)
#' a <- matrix(rlnorm(20),ncol=1)
#' d <- matrix(rnorm(20),ncol=1)
#' items <- rep('2PL', 20)
#' data <- simdata(a,d, 2000, items)
#'
#' # first observation responds 1 for most difficult, 0 for easiest
#' data[1,] <- ifelse(d > 0, 0, 1)
#'
#' # second observations answers first half as 1 second half as 0
#' data[2,] <- rep(1:0, each = 10)
#'
#' x <- mirt(data, 1)
#' fit <- personfit(x)
#' head(fit)
#'
#' # Zh corrected for the use of estimated trait scores
#' fit <- personfit(x, Zh.star=TRUE)
#' head(fit)
#' colMeans(fit[ ,c('Zh', 'Zh.star')] < -1.645) # should be close to .05
#'
#' # raw/standardized residuals
#' resid_list <- personfit(x, return.resids=TRUE)
#' head(resid_list$resid) # unstandardized
#' head(resid_list$std.resid) # standardized (approximate z-scores)
#'
#' # with missing data
#' data[3, c(1,3,5,7)] <- NA
#' x.miss <- mirt(data, 1)
#' fit.miss <- personfit(x.miss)
#' head(fit.miss)
#' head(personfit(x.miss, return.resids=TRUE))
#'
#' #using precomputed Theta
#' Theta <- fscores(x, method = 'MAP', full.scores = TRUE)
#' head(personfit(x, Theta=Theta))
#'
#' # multiple group Rasch model example
#' set.seed(12345)
#' a <- matrix(rep(1, 16), ncol=1)
#' d <- matrix(rnorm(16,0,.7),ncol=1)
#' itemtype <- rep('dich', nrow(a))
#' N <- 1000
#' dataset1 <- simdata(a, d, N, itemtype)
#' dataset2 <- simdata(a, d, N, itemtype, sigma = matrix(1.5))
#' dat <- rbind(dataset1, dataset2)
#'
#' # first observation responds 1 for most difficult, 0 for easiest
#' dat[1,] <- ifelse(d > 0, 0, 1)
#'
#' group <- c(rep('D1', N), rep('D2', N))
#' models <- 'F1 = 1-16'
#' mod_Rasch <- multipleGroup(dat, models, itemtype = 'Rasch', group = group)
#' coef(mod_Rasch, simplify=TRUE)
#' pf <- personfit(mod_Rasch, method='MAP')
#' head(pf)
#'
#' # residuals, with the rows in the same order as the data
#' resid_list <- personfit(mod_Rasch, method='MAP', return.resids=TRUE)
#' head(resid_list$std.resid)
#'
#'   }
#'
personfit <- function(x, method = 'EAP', Theta = NULL, stats.only = TRUE, return.resids = FALSE,
                      Zh.star = FALSE, ...){
    crm_unsupported(x, 'personfit')
    if(missing(x)) missingMsg('x')
    if(is(x, 'DiscreteClass') || is(x, 'MixedClass'))
        stop('personfit() not supported for supplied class', call.=FALSE)
    if(is(x, 'DiscreteClass'))
        stop('Discrete latent structures not yet supported', call.=FALSE)
    if(is(x, 'MixtureClass'))
        stop('Mixture latent structures not yet supported', call.=FALSE)
    if(is(x, 'MultipleGroupClass')){
        ret <- vector('list', x@Data$ngroups)
        if(is.null(Theta))
            Theta <- fscores(x, method=method, full.scores=TRUE, rotate = 'none', ...)
        # rows without any responses are not in the data
        completely_missing <- x@Data$completely_missing
        if(length(completely_missing) &&
           nrow(Theta) == nrow(x@Data$data) + length(completely_missing))
            Theta <- Theta[-completely_missing, , drop=FALSE]
        if(return.resids)
            return(personfit_group_resids(x, Theta=Theta))
        for(g in seq_len(x@Data$ngroups)){
            pick <- x@Data$groupNames[g] == x@Data$group
            tmp_obj <- MGC2SC(x, g)
            ret[[g]] <- personfit(tmp_obj, method=method, stats.only=stats.only,
                                  Theta=Theta[pick, , drop=FALSE], Zh.star=Zh.star, ...)
        }
        ret2 <- matrix(0, nrow(x@Data$data), ncol(ret[[1L]]))
        for(g in seq_len(x@Data$ngroups)){
            pick <- x@Data$groupNames[g] == x@Data$group
            ret2[pick, ] <- as.matrix(ret[[g]])
        }
        colnames(ret2) <- colnames(ret[[1L]])
        rownames(ret2) <- rownames(x@Data$data)
        ret2 <- add_completely.missing_back(ret2, x@Data$completely_missing)
        return(as.data.frame(ret2))
    }
    if(x@ParObjects$pars[[extract.mirt(x, 'nitems')+1L]]@dentype == 'custom')
        stop('personfit() does not currently support custom group densities', call.=FALSE)
    if(is.null(Theta))
        Theta <- fscores(x, verbose=FALSE, full.scores=TRUE, method=method, rotate = 'none', ...)
    stopifnot("Theta must be a matrix" = is.matrix(Theta))
    J <- ncol(x@Data$data)
    itemloc <- x@Model$itemloc
    pars <- x@ParObjects$pars
    fulldata <- x@Data$fulldata[[1L]]
    if(nrow(fulldata) < nrow(Theta)){
        Theta <- Theta[extract.mirt(x, 'rowID'), , drop=FALSE]
    }
    stopifnot("Theta does not have the correct number of rows" =
                  nrow(fulldata) == nrow(Theta))
    for(i in seq_len(ncol(Theta))){
        tmp <- Theta[,i]
        tmp[tmp %in% c(-Inf, Inf)] <- NA
        Theta[Theta[,i] == Inf, i] <- max(tmp, na.rm=TRUE) + .1
        Theta[Theta[,i] == -Inf, i] <- min(tmp, na.rm=TRUE) - .1
    }
    # Theta contains the columns for the product terms, such as (F1*F2), from here onwards
    ThetaShort <- Theta[ , seq_len(min(ncol(Theta), x@Model$nfact)), drop=FALSE]
    Theta <- simdata_prodterms(Theta, x)
    N <- nrow(Theta)
    itemtrace <- matrix(0, ncol=ncol(fulldata), nrow=N)
    missing_loc <- is.na(extract.mirt(x, 'data'))
    for (i in seq_len(J)){
        Thetastar <- Theta
        if(pars[[i]]@nfixedeffects > 0)
            Thetastar <- cbind(pars[[i]]@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
        itemtrace[ ,itemloc[i]:(itemloc[i+1L] - 1L)] <- ProbTrace(x=pars[[i]], Theta=Thetastar)
        itemtrace[ missing_loc[,i],itemloc[i]:(itemloc[i+1L] - 1L)] <- 1
    }
    LL <- itemtrace * fulldata
    LL[LL < .Machine$double.eps] <- 1
    LL <- rowSums(log(LL))
    Zh <- rep(0, length(LL))
    mu <- sigma2 <- numeric(N)
    log_itemtrace <- log(itemtrace)
    for(item in seq_len(J)){
        P <- itemtrace[ ,itemloc[item]:(itemloc[item+1L]-1L)]
        log_P <- log_itemtrace[ ,itemloc[item]:(itemloc[item+1L]-1L)]
        mu <- mu + rowSums(P * log_P)
        for(i in seq_len(ncol(P)))
            for(j in seq_len(ncol(P)))
                if(i != j)
                    sigma2 <- sigma2 + P[,i] * P[,j] * log_P[,i] * log(P[,i]/P[,j])
    }
    Zh <- (LL - mu) / sqrt(sigma2)
    W <- resid <- std.resid <- C <- matrix(0, ncol=J, nrow=N)
    K <- x@Data$K
    mins <- extract.mirt(x, 'mins')
    for (i in seq_len(J)){
        dat <- fulldata[ ,itemloc[i]:(itemloc[i+1] - 1)]
        item <- extract.item(x, i)
        Thetastar <- Theta
        if(pars[[i]]@nfixedeffects > 0)
            Thetastar <- cbind(pars[[i]]@fixed.design[rep(1, nrow(Theta)), , drop=FALSE], Theta)
        EV <- expected.item(item, Theta=Thetastar, min=mins[i], include.var=TRUE)
        P <- ProbTrace(x=pars[[i]], Theta=Thetastar)
        Emat <- matrix(0:(K[i]-1), nrow(P), ncol(P), byrow = TRUE)
        resid[, i] <- rowSums(dat*Emat) - rowSums(Emat * P)
        std.resid[, i] <- resid[, i] / sqrt(EV$VAR)
        W[ ,i] <- rowSums((Emat - rowSums(Emat * P))^2 * P)
        C[ ,i] <- rowSums((Emat - rowSums(Emat * P))^4 * P)
    }
    resid[missing_loc] <- std.resid[missing_loc] <- W[missing_loc] <- C[missing_loc] <- NA
    if(return.resids){
        colnames(resid) <- colnames(std.resid) <- extract.mirt(x, 'itemnames')
        completely_missing <- extract.mirt(x, 'completely_missing')
        return(lapply(list(resid=resid, std.resid=std.resid), add_completely.missing_back,
                      completely_missing=completely_missing))
    }
    W[W^2 < 1e-5] <- sqrt(1e-5)
    if(!is.null(attr(x, 'inoutfitreturn'))) return(list(resid=resid, W=W, C=C))
    iJ <- rowSums(!missing_loc)
    outfit <- rowSums(resid^2/W, na.rm = TRUE) / iJ
    q.outfit <- sqrt(abs(rowSums(C / W^2, na.rm=TRUE) / iJ^2 - 1 / iJ))
    q.outfit[q.outfit > 1.4142] <- 1.4142
    z.outfit <- (outfit^(1/3) - 1) * (3/q.outfit) + (q.outfit/3)
    infit <- rowSums(resid^2, na.rm = TRUE) / rowSums(W, na.rm=TRUE)
    q.infit <- sqrt(rowSums(C - W^2, na.rm=TRUE) / rowSums(W, na.rm=TRUE)^2)
    q.infit[q.infit > 1.4142] <- 1.4142
    z.infit <- (infit^(1/3) - 1) * (3/q.infit) + (q.infit/3)
    ret <- data.frame(x@Data$data, outfit=outfit, z.outfit=z.outfit,
                      infit=infit, z.infit=z.infit, Zh=Zh)
    if(Zh.star)
        ret$Zh.star <- personfit_Zh_star(pars[seq_len(J)], Theta=ThetaShort, itemtrace=itemtrace,
                                         fulldata=fulldata, itemloc=itemloc,
                                         missing_loc=missing_loc, W=LL - mu, sigma2=sigma2,
                                         prodlist=x@Model$prodlist)
    rownames(ret) <- NULL
    if(stats.only)
        ret <- ret[, !(colnames(ret) %in% colnames(x@Data$data)), drop=FALSE]
    completely_missing <- extract.mirt(x, 'completely_missing')
    if(length(completely_missing))
        ret <- as.data.frame(add_completely.missing_back(as.matrix(ret), completely_missing))
    return(ret)
}

# residuals of personfit() for multiple-group models, with the rows in their original order. Theta
# has one row for each row in x@Data$data
personfit_group_resids <- function(x, Theta){
    resid <- matrix(NA_real_, nrow(x@Data$data), ncol(x@Data$data),
                    dimnames=list(NULL, extract.mirt(x, 'itemnames')))
    ret <- list(resid=resid, std.resid=resid)
    for(g in seq_len(x@Data$ngroups)){
        pick <- x@Data$groupNames[g] == x@Data$group
        tmp <- personfit(MGC2SC(x, g), Theta=Theta[pick, , drop=FALSE], return.resids=TRUE)
        for(type in names(ret))
            ret[[type]][pick, ] <- tmp[[type]]
    }
    lapply(ret, add_completely.missing_back, completely_missing=x@Data$completely_missing)
}

