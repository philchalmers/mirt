#' Fill in missing responses with plausible values
#'
#' Replaces missing responses with values randomly drawn from the fitted model, given each person's
#' latent trait estimate. Returns the original data with no \code{NA} values. This is useful for
#' functions that require complete data. If a list of \code{Theta} values is supplied then a
#' list of complete datasets is returned instead, which can be used for multiple imputation (see
#' \code{\link{averageMI}}).
#'
#' @aliases imputeMissing
#' @param x an estimated model from the mirt package
#' @param Theta a matrix containing the estimates of the latent trait scores
#'   (e.g., via \code{\link{fscores}})
#' @param warn logical; print warning messages?
#' @param ... additional arguments to pass
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords impute data
#' @export imputeMissing
#' @examples
#' \donttest{
#' dat <- expand.table(LSAT7)
#' (original <- mirt(dat, 1))
#' NAperson <- sample(1:nrow(dat), 20, replace = TRUE)
#' NAitem <- sample(1:ncol(dat), 20, replace = TRUE)
#' for(i in 1:20)
#'     dat[NAperson[i], NAitem[i]] <- NA
#' (mod <- mirt(dat, 1))
#' scores <- fscores(mod, method = 'MAP')
#'
#' # re-estimate imputed dataset (good to do this multiple times and average over)
#' fulldata <- imputeMissing(mod, scores)
#' (fullmod <- mirt(fulldata, 1))
#'
#' # with multipleGroup
#' set.seed(1)
#' group <- sample(c('group1', 'group2'), 1000, TRUE)
#' mod2 <- multipleGroup(dat, 1, group, TOL=1e-2)
#' fs <- fscores(mod2)
#' fulldata2 <- imputeMissing(mod2, fs)
#'
#' }
imputeMissing <- function(x, Theta, warn = TRUE, ...){
    if(missing(x)) missingMsg('x')
    if(missing(Theta)) missingMsg('Theta')
    if(is(x, 'MixedClass'))
        stop('MixedClass objects are not yet supported.', call.=FALSE)
    data <- extract.mirt(x, 'data')
    completely_missing <- extract.mirt(x, 'completely_missing')
    data <- add_completely.missing_back(data, completely_missing)
    if(warn && sum(is.na(data))/length(data) > .1)
        warning('Imputing too much data can lead to very conservative results. Use with caution.',
                call.=FALSE)
    mixture <- is(x, 'MixtureClass')
    if(is(x, 'MultipleGroupClass') || is(x, 'DiscreteClass') || mixture){
        pars <- extract.mirt(x, 'pars')
        group <- if(mixture){
            # draw a latent class for each person from the posterior class probabilities
            probs <- fscores(x, method='classify', full.scores=TRUE, leave_missing=TRUE)
            extract.mirt(x, 'groupNames')[
                apply(probs, 1L, function(p) sample(seq_along(p), 1L, prob=p))]
        } else as.character(extract.mirt(x, 'group'))
        if(length(completely_missing) && length(group) < nrow(data)){
            # empty response patterns do not belong to a group, and are not imputed
            tmp <- rep(NA_character_, nrow(data))
            tmp[-completely_missing] <- group
            group <- tmp
        }
        groupNames <- extract.mirt(x, 'groupNames')
        uniq_rows <- apply(data, 2L, function(x) list(sort(na.omit(unique(x)))))
        for(g in seq_len(length(pars))){
            sel <- which(group == groupNames[g])
            Thetatmp <- Theta[sel, , drop = FALSE]
            pars[[g]]@Data$data <- data[sel, ]
            pars[[g]]@Data$mins <- extract.mirt(x, 'mins')
            data[sel, ] <- imputeMissing(pars[[g]], Thetatmp, warn=FALSE, uniq_rows=uniq_rows)
        }
        return(data)
    }
    pars <- extract.mirt(x, 'pars')
    nfact <- pars[[1L]]@nfact
    if(isTRUE(pars[[1L]]@nfixedeffects > 0)) nfact <- nfact - pars[[1L]]@nfixedeffects
    if(!is(Theta, 'matrix') || nrow(Theta) != nrow(data) ||
       !(ncol(Theta) %in% c(nfact, extract.mirt(x, 'nfact'))))
        stop('Theta must be a matrix of size N x nfact', call.=FALSE)
    if(!is.list(Theta)){
        if(any(Theta %in% c(Inf, -Inf))){
            for(i in seq_len(ncol(Theta))){
                tmp <- Theta[,i]
                tmp[tmp %in% c(-Inf, Inf)] <- NA
                Theta[Theta[,i] == Inf, i] <- max(tmp, na.rm=TRUE) + .1
                Theta[Theta[,i] == -Inf, i] <- min(tmp, na.rm=TRUE) - .1
            }
        }
    }
    Theta <- simdata_prodterms(Theta, x)
    K <- extract.mirt(x, 'K')
    J <- length(K)
    N <- nrow(data)
    Nind <- 1L:N
    mins <- extract.mirt(x, 'mins')
    for (i in seq_len(J)){
        if(!any(is.na(data[,i,drop=FALSE]))) next
        NAind <- Nind[is.na(data[,i])]
        NAind <- NAind[!(NAind %in% completely_missing)]
        if(is(pars[[i]], 'crm')){
            # continuous responses are drawn from the model given theta
            if(length(NAind))
                data[NAind, i] <- crm_draw(pars[[i]], Theta[NAind, , drop=FALSE])
            next
        }
        P <- ProbTrace(x=pars[[i]], Theta=add_item_design(pars[[i]], Theta))
        for(j in seq_len(length(NAind))){
            data[NAind[j], i] <- sample(1L:K[i]-1L+mins[i], 1L,
                                        prob = P[NAind[j], , drop = FALSE])
        }
    }
    return(data)
}
