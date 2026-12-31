#' Test for differential item functioning (DIF)
#'
#' Tests whether items behave differently across two or more groups, after accounting for
#' differences between the groups on the latent trait(s). Starting from a fitted
#' \code{\link{multipleGroup}} (or \code{\link{bfactor}}) model, this function repeatedly frees or
#' constrains the item parameters across groups and compares the resulting models using
#' likelihood-ratio or Wald tests, so that the models do not need to be specified by hand.
#'
#' For the groups to be comparable they must be on the same scale. The starting model should
#' therefore usually have 1) a set of 'anchor' items, whose parameters are constrained to be equal
#' across the groups, and 2) freely estimated latent means and variances in all groups except
#' the first (the 'reference' group). Otherwise, genuine group
#' differences on the latent trait may be mistaken for DIF.
#'
#' As many models may need to be fitted, consider defining a \code{\link{mirtCluster}} beforehand to
#' fit them in parallel.
#'
#' @aliases DIF
#' @param MGmodel an object returned from \code{\link{multipleGroup}} to be used as the starting
#'   (baseline) model
#' @param which.par a character vector containing the names of the parameters to test for
#'   DIF (e.g., \code{c('a1', 'd')})
#' @param Wald logical; perform Wald tests for DIF instead of likelihood ratio tests? For
#'   projective IRT models from \code{\link{pirt}} Wald tests are always used (with
#'   \code{scheme = 'add'}), as these models are fitted to projected expected counts rather than by
#'   maximizing the likelihood of the observed data, and therefore likelihood-based comparisons
#'   are not meaningful
#' @param items2test a numeric vector, or character vector containing the item names, indicating
#'   which items will be tested for DIF. In models where anchor items are known, omit them from
#'   this vector. For example, if items 1 and 2 are anchors in a 10 item test, then
#'   \code{items2test = 3:10} would work for testing the remaining items (important to remember
#'   when using sequential schemes)
#' @param groups2test a character vector indicating which groups to compare. Default is
#'   \code{'all'}, which tests all of the groups jointly.
#'   For example, if the group names were 'g1', 'g2' and 'g3', and DIF was only to be investigated
#'   between group 'g1' and 'g3' then pass \code{groups2test = c('g1', 'g3')}. The parameters of the
#'   tested item are then freely estimated in the remaining groups (for the dropping schemes, in both
#'   of the models that are compared), so that DIF in these groups does not affect the test
#' @param return_models logical; return estimated model objects for further analysis?
#'   Default is FALSE
#' @param return_seq_model logical; for the sequential schemes, return
#'   the final multiple-group model, in which the parameters of the items displaying DIF are freely
#'   estimated? This is generally only useful when \code{scheme = 'add_sequential'}. Default is FALSE
#' @param simplify logical; simplify the output by returning a data.frame object with
#'   the differences between AIC, BIC, etc, as well as the chi-squared test (X2) and associated
#'   df and p-values
#' @param pairwise logical; perform pairwise tests between groups when the number of groups
#'   is greater than 2? Useful as quickly specified post-hoc tests
#' @param scheme type of DIF analysis to perform, either by adding or dropping equality constraints
#'   across groups. These can be:
#' \describe{
#'   \item{'add'}{constrain the parameters in \code{which.par} to be equal across groups, one item
#'     at a time. Use this when the item parameters are freely estimated across groups in
#'     the starting model, and when using Wald tests}
#'   \item{'drop'}{freely estimate the parameters in \code{which.par} across groups, one item at a
#'     time. Use this when the item parameters are constrained to be equal across groups
#'     in the starting model}
#'   \item{'add_sequential'}{repeat the \code{'add'} scheme several times. After each pass, items that
#'     do not show DIF according to the \code{seq_stat} criteria are constrained to be equal, and the
#'     tests are repeated. The search stops when no more items without DIF are found, and the
#'     items that displayed DIF are returned. Note that the DIF statistics are relative to the final
#'     model, which includes the DIF effects}
#'   \item{'drop_sequential'}{repeat the \code{'drop'} scheme several times. After each pass, items that
#'     show DIF according to the \code{seq_stat} criteria are freely estimated across groups, and the
#'     remaining items are tested again. The search stops when no more items showing DIF are found,
#'     and the items that displayed DIF are returned. Note that the DIF statistics are relative to
#'     the final model, which includes the DIF effects}
#' }
#' @param seq_stat the statistic used to decide whether an item shows DIF in the sequential schemes.
#'   Potential values are
#'   (in descending order of power) \code{'AIC'}, \code{'SABIC'}, \code{'HQ'}, and \code{'BIC'}.
#'   If a numeric value is input that ranges between 0 and 1, the 'p' value will be tested
#'   (e.g., \code{seq_stat = .05} will test for the difference of p < .05 in the add scheme,
#'   or p > .05 in the drop scheme), along with the specified \code{p.adjust} input
#' @param max_run a number indicating the maximum number of passes to perform in sequential
#'   searches. The default is to perform search until no further DIF is found
#' @param plotdif logical; create item plots for items that are displaying DIF according to the
#'   \code{seq_stat} criteria? Only available for 'add' type schemes. For Wald tests items are
#'   flagged by their adjusted p-values, using a cut-off of .05 unless \code{seq_stat} is numeric
#' @param type the \code{type} of plot argument passed to \code{plot()}. Default is 'trace', though
#'   another good option is 'infotrace'. For ease of viewing, the \code{facet_item} argument to
#'   mirt's \code{plot()} function is set to \code{TRUE}
#' @param p.adjust how to adjust the p-values for multiple testing, passed to the
#'   \code{\link{p.adjust}} function. Default uses the Holm-sequential Bonferroni adjustment. Adjusted
#'   values are located in the \code{adj_p} element of the output
#' @param verbose logical; print extra information to the console?
#' @param ... additional arguments to be passed to \code{\link{multipleGroup}} and \code{plot}
#'
#' @return a \code{mirt_df} object with the DIF statistics for each item, or a
#'   list when \code{return_models} or \code{simplify} are modified. The object also contains a
#'   \code{'DIF_coefficients'} attribute with the item parameter estimates in each group, which
#'   can be viewed with \code{extract.mirt(x, 'DIF_coefficients')}
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Chalmers, R. P., Counsell, A., and Flora, D. B. (2016). It might not
#'   make a big DIF: Improved Differential Test Functioning statistics that account for
#'   sampling variability. \emph{Educational and Psychological Measurement, 76}, 114-140.
#'   \doi{10.1177/0013164415584576}
#' @keywords differential item functioning
#' @seealso \code{\link{multipleGroup}}, \code{\link{DRF}}
#, \code{\link{DTF}}
#' @export DIF
#' @examples
#' \donttest{
#'
#' # simulate data where group 2 has a smaller slopes and more extreme intercepts
#' set.seed(12345)
#' a1 <- a2 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
#' d1 <- d2 <- matrix(rnorm(15,0,.7),ncol=1)
#' a2[1:2, ] <- a1[1:2, ]/3
#' d1[c(1,3), ] <- d2[c(1,3), ]/4
#' head(data.frame(a.group1 = a1, a.group2 = a2, d.group1 = d1, d.group2 = d2))
#' itemtype <- rep('2PL', nrow(a1))
#' N <- 1000
#' dataset1 <- simdata(a1, d1, N, itemtype)
#' dataset2 <- simdata(a2, d2, N, itemtype, mu = .1, sigma = matrix(1.5))
#' dat <- rbind(dataset1, dataset2)
#' group <- c(rep('D1', N), rep('D2', N))
#'
#' #### no anchors, all items tested for DIF by adding item constrains one item at a time.
#' # define a parallel cluster (optional) to help speed up internal functions
#' if(interactive()) mirtCluster()
#'
#' # Information matrix with Oakes' identity (not controlling for latent group differences)
#' # NOTE: Without properly equating the groups the following example code is not testing for DIF,
#'      # but instead reflects a combination of DIF + latent-trait distribution effects
#' model <- multipleGroup(dat, 1, group, SE = TRUE)
#'
#' # Likelihood-ratio test for DIF (as well as model information)
#' dif <- DIF(model, c('a1', 'd'))
#' dif
#'
#' # function silently includes "DIF_coefficients" attribute to view
#' # the IRT parameters post-completion
#' extract.mirt(dif, "DIF_coefficients")
#'
#' # same as above, but using Wald tests with Benjamini & Hochberg adjustment
#' DIF(model, c('a1', 'd'), Wald = TRUE, p.adjust = 'fdr')
#'
#' # equate the groups by assuming the last 5 items have no DIF
#' itemnames <- colnames(dat)
#' model <- multipleGroup(dat, 1, group, SE = TRUE,
#'    invariance = c(itemnames[11:ncol(dat)], 'free_means', 'free_var'))
#'
#' # test whether adding slopes and intercepts constraints results in DIF. Plot items showing DIF
#' resulta1d <- DIF(model, c('a1', 'd'), plotdif = TRUE, items2test=1:10)
#' resulta1d
#'
#' # test whether adding only slope constraints results in DIF for all items
#' DIF(model, 'a1', items2test=1:10)
#'
#' # Determine whether it's a1 or d parameter causing DIF (could be joint, however)
#' (a1s <- DIF(model, 'a1', items2test = 1:3))
#' (ds <- DIF(model, 'd', items2test = 1:3))
#'
#' ### drop down approach (freely estimating parameters across groups) when
#' ### specifying a highly constrained model with estimated latent parameters
#' model_constrained <- multipleGroup(dat, 1, group,
#'   invariance = c(colnames(dat), 'free_means', 'free_var'))
#' dropdown <- DIF(model_constrained, c('a1', 'd'), scheme = 'drop')
#' dropdown
#'
#' # View silent "DIF_coefficients" attribute
#' extract.mirt(dropdown, "DIF_coefficients")
#'
#' }
#'
#' \dontrun{
#' ### sequential schemes (add constraints)
#'
#' ### sequential searches using SABIC as the selection criteria
#' # starting from completely different models
#' stepup <- DIF(model, c('a1', 'd'), scheme = 'add_sequential',
#'               items2test=1:10)
#' stepup
#'
#' # step down procedure for highly constrained model
#' stepdown <- DIF(model_constrained, c('a1', 'd'), scheme = 'drop_sequential')
#' stepdown
#'
#' # view final MG model (only useful when scheme is 'add_sequential')
#' updated_mod <- DIF(model, c('a1', 'd'), scheme = 'add_sequential',
#'                return_seq_model=TRUE)
#' plot(updated_mod, type='trace')
#' }
#'
#' \donttest{
#'
#'
#' }
#'
#' \dontrun{
#' ###################################
#' # Multi-group example
#'
#' a1 <- a2 <- a3 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
#' d1 <- d2 <- d3 <- matrix(rnorm(15,0,.7),ncol=1)
#' a2[1:2, ] <- a1[1:2, ]/3
#' d3[c(1,3), ] <- d2[c(1,3), ]/4
#' head(data.frame(a.group1 = a1, a.group2 = a2, a.group3 = a3,
#'                 d.group1 = d1, d.group2 = d2, d.group3 = d3))
#' itemtype <- rep('2PL', nrow(a1))
#' N <- 1000
#' dataset1 <- simdata(a1, d1, N, itemtype)
#' dataset2 <- simdata(a2, d2, N, itemtype, mu = .1, sigma = matrix(1.5))
#' dataset3 <- simdata(a3, d3, N, itemtype, mu = .2)
#' dat <- rbind(dataset1, dataset2, dataset3)
#' group <- gl(3, N, labels = c('g1', 'g2', 'g3'))
#'
#' # equate the groups by assuming the last 5 items have no DIF
#' itemnames <- colnames(dat)
#' model <- multipleGroup(dat, group=group, SE=TRUE,
#'    invariance = c(itemnames[11:ncol(dat)], 'free_means', 'free_var'))
#' coef(model, simplify=TRUE)
#'
#' # omnibus tests
#' dif <- DIF(model, which.par = c('a1', 'd'), items2test=1:9)
#' dif
#'
#' # pairwise post-hoc tests for items flagged via omnibus tests
#' dif.posthoc <- DIF(model, which.par = c('a1', 'd'), items2test=1:2,
#'                    pairwise = TRUE)
#' dif.posthoc
#'
#' # further probing for df = 1 tests, this time with Wald tests
#' DIF(model, which.par = c('a1'), items2test=1:2, pairwise = TRUE,
#'     Wald=TRUE)
#' DIF(model, which.par = c('d'), items2test=1:2, pairwise = TRUE,
#'     Wald=TRUE)
#' }
#'
#' \donttest{
#'
#' #################
#' # Restricted DIF tests when categories missing across groups
#'
#' set.seed(1234)
#' a1 <- a2 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
#' diffs <- t(apply(matrix(runif(15*4, .3, 1), 15), 1, cumsum))
#' diffs <- -(diffs - rowMeans(diffs))
#' d1 <- d2 <- diffs + rnorm(15)
#' d1[1,] <- d2[1,] <- d2[1,] + 3
#' d1[1,1] <- d2[1,1] <- 6.5
#' head(data.frame(a.group1 = a1, a.group2 = a2, d.group1 = d1, d.group2 = d2))
#' itemtype <- rep('graded', nrow(a1))
#' N <- 1000
#' dataset1 <- simdata(a1, d1, N, itemtype=itemtype, mu = -1)
#' dataset2 <- simdata(a2, d2, N, itemtype=itemtype, mu = 1)
#' dat <- rbind(dataset1, dataset2)
#' group <- c(rep('D1', N), rep('D2', N))
#' itemstats(dat, group = group)
#'
#' # notice table of counts for item 1, lowest category missing in D2
#' table(dat[,1], group)
#'
#' # ensure that missing intercept information borrowed from non-missing group
#' mod <- multipleGroup(dat, group=group,
#'                      invariance = c('free_means', 'free_vars', colnames(dat)))
#' coef(mod, simplify=TRUE)
#'
#' if(FALSE)
#'     DIF(mod, which.par = c('a1', 'd1', 'd2', 'd3', 'd4'),
#'         items2test=1, scheme = 'drop') # Not good ... d1 not identified
#'
#' # test item for DIF, however omit d1 as this is not identified
#' DIF(mod, which.par = c('a1', 'd2', 'd3', 'd4'),
#'     items2test=1, scheme = 'drop')
#'
#' # plot resulting DIF test
#' difmod <- DIF(mod, which.par = c('a1', 'd2', 'd3', 'd4'),
#'               items2test=1, scheme = 'drop', return_models = TRUE)
#' itemplot(difmod[[1]], 1)
#' subset(DRF(difmod[[1]], DIF=TRUE, DIF.cats=TRUE), item == 'Item_1')
#'
#' itemplot(difmod[[1]], 1, type = 'score')
#' subset(DRF(difmod[[1]], DIF=TRUE), item == 'Item_1')
#'
#' }
DIF <- function(MGmodel, which.par, scheme = 'add',
                items2test = 1:extract.mirt(MGmodel, 'nitems'),
                groups2test = 'all', seq_stat = 'SABIC', Wald = FALSE,
                p.adjust = 'holm', pairwise = FALSE, return_models = FALSE,
                return_seq_model = FALSE, max_run = Inf, plotdif = FALSE, type = 'trace',
                simplify = TRUE, verbose = interactive(), ...){

    loop_test <- function(item, model, which.par, values, Wald, itemnames, invariance, drop,
                          return_models, groups2test, large, ISBIFACTOR, refit_args = list(),
                          technical = list(), ...)
    {
        constrain <- model@Model$constrain
        mirt_model <- model@Model$model
        if(is(mirt_model, 'mirt.model'))
            mirt_model$x <- mirt_model$x[mirt_model$x[,"Type"] != 'CONSTRAINB',
                                         , drop=FALSE]
        technical$omp <- FALSE
        technical <- refit_technical(model, technical)
        whcgroup <- which(extract.mirt(model, 'groupNames') %in% groups2test)
        parnum <- list()
        for(i in seq_len(length(which.par))){
            tmp <- values$parnum[values$parname == which.par[i] &
                                             values$item == itemnames[item]]
            if(all(is.na(tmp))) next
            parnum[[i]] <- tmp[whcgroup]
        }
        for(i in length(parnum):1L)
            if(!length(parnum[[i]])) parnum[[i]] <- NULL
        if(!length(parnum))
            stop('Item ', item, ' does not contain any of the parameters defined in which.par.
                 Consider removing it from the item2test input or adding relevant parameters
                 to which.par', call.=FALSE)
        if(Wald){
            wv <- wald(model)
            infoname <- names(wv)
            each_set <- sapply(parnum, length) - 1L
            L <- matrix(0, sum(each_set), length(infoname))
            ind <- 1L
            for(i in seq_len(length(parnum))){
                for(j in 2L:length(parnum[[i]])){
                    # FIXME this won't work with more complex constraints (e.g., a1.15.51)
                    L[ind, infoname %in% paste0(which.par, '.', parnum[[i]][1L])] <- 1
                    L[ind, infoname %in% paste0(which.par, '.', parnum[[i]][j])] <- -1
                    ind <- ind + 1L
                }
            }
            res <- try(wald(model, L), silent = TRUE)
            if(is(res, 'try-error')){
                warning(sprintf('Wald test for \'%s\' failed.', itemnames[item]), call.=FALSE)
                res <- data.frame(W=NA, df=NA, p=NA)
            }
            return(res)
        }
        # equality constraints for the comparison model, if it differs from the fitted model
        reference <- NULL
        if(drop){
            sv <- DIF_drop_values(values, parnum, constrain)
            for(j in seq_len(length(parnum))){
                for(i in length(constrain):1L){
                    if(all(parnum[[j]] %in% sort(constrain[[i]]))){
                        if(length(whcgroup) < extract.mirt(model, 'ngroups')){
                            # only compare the groups in groups2test: free the item in the other
                            # groups in both models
                            others <- setdiff(values$parnum[values$parname %in% which.par &
                                                                values$item == itemnames[item]],
                                              unlist(parnum))
                            if(any(constrain[[i]] %in% others))
                                reference <- c(reference, list(setdiff(constrain[[i]], others)))
                        }
                        constrain[[i]] <- NULL
                    }
                }
            }
            if(length(reference)) reference <- c(constrain, reference)
        } else {
            sv <- DIF_add_values(model, parnum)
            for(i in seq_len(length(parnum)))
                constrain[[length(constrain) + 1L]] <- parnum[[i]]
        }
        if(ISBIFACTOR){
            specific <- attr(mirt_model, 'specific')
        }
        # refit with the original estimation settings (dentype, quadpts, ...). Objects are
        # passed as symbols so that the stored @Call stays compact
        data_ <- model@Data$data
        group_ <- model@Data$group
        itemtype_ <- model@Model$itemtype
        customItems_ <- extract.mirt(model, 'customItems')
        customGroup_ <- extract.mirt(model, 'customGroup')
        args <- c(list(data=quote(data_)),
                  if(ISBIFACTOR) list(model=quote(specific), model2=quote(mirt_model))
                  else list(model=quote(mirt_model)),
                  list(group=quote(group_), invariance=quote(invariance),
                       constrain=quote(constrain), pars=quote(sv),
                       customItems=quote(customItems_), customGroup=quote(customGroup_),
                       large=quote(large), itemtype=quote(itemtype_), verbose=FALSE,
                       technical=quote(technical)),
                  refit_args, known_dots(list(...)))
        newmodel <- do.call(if(ISBIFACTOR) 'bfactor' else 'multipleGroup', args,
                            envir=environment())
        if(length(reference)){
            constrain <- reference
            model <- do.call(if(ISBIFACTOR) 'bfactor' else 'multipleGroup', args,
                             envir=environment())
        }
        aov <- if(drop) anova(model, newmodel) else anova(newmodel, model)
        attr(aov, 'parnum') <- parnum
        attr(aov, 'converged') <- extract.mirt(newmodel, 'converged')
        cfs <- coef(newmodel)[extract.mirt(newmodel, 'groupNames')] # omits HYPER
        cfs <- lapply(cfs, \(grp) # in case SE=TRUE
                      lapply(grp, \(x) x[1, , drop=FALSE]))
        attr(aov, 'coefs') <- do.call(rbind, lapply(cfs, function(x) x[[item]]))
        rownames(attr(aov, 'coefs')) <- names(cfs)
        if(return_models) aov <- newmodel
        return(aov)
    }

    if(missing(MGmodel)) missingMsg('MGmodel')
    if(is_pirt(MGmodel)){
        # likelihood-based comparisons (including the information criteria) are not
        # meaningful for models fitted to a projected E-table
        if(!missing(Wald) && !Wald)
            stop('Likelihood ratio tests are not appropriate for pirt() models. Use Wald = TRUE',
                 call.=FALSE)
        if(!identical(scheme, 'add'))
            stop('Only scheme = \'add\' (with Wald tests) is supported for pirt() models',
                 call.=FALSE)
        if(missing(Wald) && verbose) message('NOTE: Using Wald tests for pirt() model')
        Wald <- TRUE
    }
    if(pairwise){
        if(length(groups2test) == 1L && groups2test == 'all')
            groups2test <- extract.mirt(MGmodel, 'groupNames')
        ngroups <- length(groups2test)
        compare <- vector('list', ngroups*(ngroups-1L)/2L)
        ind <- 1L
        for(i in 1L:ngroups){
            for(j in 1L:ngroups){
                if(i < j){
                    compare[[ind]] <- DIF(MGmodel=MGmodel, which.par=which.par,
                                          groups2test = groups2test[c(i,j)],
                                          scheme=scheme, items2test=items2test,
                                          seq_stat=seq_stat, Wald=Wald, p.adjust=p.adjust,
                                          pairwise=FALSE, return_models=return_models,
                                          return_seq_model=return_seq_model, max_run=max_run,
                                          plotdif=FALSE, type=type, simplify=simplify,
                                          verbose=verbose, ...)
                    ind <- ind + 1L
                }
            }
        }
        if(simplify && is(compare[[1L]], 'mirt_df')){
            row_names <- rownames(compare[[1L]])
            compare <- data.frame(item=row_names, do.call(rbind, compare))
            rownames(compare) <- NULL
            compare <- as.mirt_df(compare)
        }
        else names(compare) <- sapply(compare, function(x) x$groups[1L])
        return(compare)
    }
    cfs <- coef(MGmodel, simplify=TRUE)[[1]]$items
    oparnames <- colnames(cfs)
    if(!all(which.par %in% oparnames))
        stop('which.par contains parameter names that were not in the fitted model',
             call.=FALSE)
    if(Wald) verbose <- FALSE
    if(length(groups2test) == 1L && groups2test == 'all')
        groups2test <- extract.mirt(MGmodel, 'groupNames')
    stopifnot(all(groups2test %in% extract.mirt(MGmodel, 'groupNames')))
    if(missing(which.par)) missingMsg('which.par')
    stopifnot(length(p.adjust) == 1L)
    if(!is(MGmodel, 'MultipleGroupClass'))
        stop('Input model must be fitted by multipleGroup()', call.=FALSE)
    has_priors <- MGmodel@Fit$logPrior != 0
    if(has_priors && is.numeric(seq_stat))
        stop(c('p-value seq_stat for models fitted with Bayesian priors',
               ' is not meaningful. Please select alternative'), call.=FALSE)

    if(!any(sapply(MGmodel@ParObjects$pars, function(x, pick) x@ParObjects$pars[[pick]]@est,
                   pick = MGmodel@Data$nitems + 1L)))
        message(paste('NOTE: No hyper-parameters were estimated in the DIF model. \n      For effective',
                'DIF testing, freeing the focal group hyper-parameters is recommended.'))
    bfactorlist <- MGmodel@Internals$bfactor
    ISBIFACTOR <- extract.mirt(MGmodel, 'dentype') == 'bfactor'
    itemnames <- colnames(MGmodel@Data$data)
    if(!any(scheme %in% c('add', 'drop', 'add_sequential', 'drop_sequential')))
        stop('scheme input is not valid', call.=FALSE)
    if(return_models){
        if(Wald)
            stop('return_models argument only valid for likelihood ratio tests', call.=FALSE)
    }
    if(Wald){
        if(scheme != 'add')
            stop('Wald tests are only appropriate when add scheme is used', call.=FALSE)
        if(!MGmodel@Options$SE)
            stop('Information matrix was not calculated', call.=FALSE)
    }
    if(plotdif && any(scheme %in% c('drop', 'drop_sequential')))
        stop('plotdif not supported for dropping schemes', call.=FALSE)
    pval <- 0
    if(is.numeric(seq_stat)){
        pval <- seq_stat
        seq_stat <- 'p'
    } else if(!any(seq_stat %in% c('p', 'AIC', 'SABIC', 'BIC', 'DIC', 'HQ'))){
        stop('Invalid seq_stat input', call.=FALSE)
    }
    if(is.character(items2test))
        items2test <- which(itemnames %in% items2test)
    invariance <- MGmodel@Model$invariance
    values <- mod2values(MGmodel)
    values$const <- 'none'
    drop <- scheme == 'drop' || scheme == 'drop_sequential'
    invariance <- MGmodel@Model$invariance[MGmodel@Model$invariance %in%
                                         c('free_means','free_mean', 'free_var', 'free_vars')]
    if(!length(invariance)) invariance <- ''
    large <- multipleGroup(extract.mirt(MGmodel, 'data'), 1,
                           group=extract.mirt(MGmodel, 'group'), large='return',
                           technical=list(customK=extract.mirt(MGmodel, 'K')),
                           survey.weights=extract.mirt(MGmodel, 'survey.weights'))
    # estimation settings of MGmodel to reuse in the refitted models; arguments
    # supplied to DIF() through ... take precedence
    refit_args <- refit_settings(MGmodel)
    refit_args <- refit_args[!(names(refit_args) %in%
                                   c('itemtype', 'customItems', 'customGroup', 'BFACTOR',
                                     names(list(...))))]
    if(ISBIFACTOR) # not accepted by bfactor()
        refit_args <- refit_args[!(names(refit_args) %in% c('dentype', 'method'))]
    res <- myLapply(X=items2test, FUN=loop_test, progress=verbose, groups2test=groups2test,
                    model=MGmodel, which.par=which.par, values=values,
                    Wald=Wald, drop=drop, itemnames=itemnames, invariance=invariance,
                    return_models=return_models && !(scheme %in% c('add_sequential', 'drop_sequential')),
                    large=large, ISBIFACTOR=ISBIFACTOR, refit_args=refit_args, ...)
    names(res) <- itemnames[items2test]
    if(scheme %in% c('add_sequential', 'drop_sequential')){
        lastkeep <- rep(TRUE, length(res))
        updatedModel <- MGmodel
        run_number <- 2L
        if(run_number > max_run)
            stop('max_run number must be greater than 1 for sequential searches', call.=FALSE)
        while(TRUE){
            statdiff <- do.call(c, lapply(res, function(x, stat){
                if(stat == 'p') return(x[2L, 'p'])
                return(x[1L, stat] - x[2L, stat])
                }, stat = seq_stat))
            if(seq_stat == 'p'){
                statdiff <- p.adjust(statdiff, p.adjust)
                keep <- statdiff >= pval
            } else {
                keep <- statdiff <= 0
            }
            if(run_number == 2L && (all(!keep) || all(keep))){
                if(verbose)
                    message('sequential scheme not required; all/no items display DIF on first iteration')
                if(return_seq_model) return(MGmodel)
                if(scheme == 'add_sequential'){
                    scheme <- 'add'
                    if(all(!keep)) break
                }
                if(scheme == 'drop_sequential'){
                    scheme <- 'drop'
                    if(all(!keep)) break
                }
                ret <- data.frame()
                ret <- as.mirt_df(ret)
                return(ret)
            }
            if(all(keep == lastkeep)) break
            lastkeep <- keep
            if(verbose)
                printf('\rChecking for DIF in %d more items', if(drop) sum(keep) else sum(!keep))
            constrain <- updatedModel@Model$constrain
            for(j in seq_len(length(keep))){
                parnum <- list()
                for(i in seq_len(length(which.par)))
                    parnum[[i]] <- values$parnum[values$parname == which.par[i] &
                                                     values$item == itemnames[items2test[j]]]
                for(i in length(parnum):1L)
                    if(!length(parnum[[i]])) parnum[[i]] <- NULL
                if(!length(parnum)) break
                if(keep[j] && !drop){
                    for(i in 1L:length(parnum))
                        constrain[[length(constrain) + 1L]] <- parnum[[i]]
                } else if(!keep[j] && drop){
                    for(j in seq_len(length(parnum))){
                        for(i in length(constrain):1L){
                            if(all(parnum[[j]] == sort(constrain[[i]])))
                                constrain[[i]] <- NULL
                        }
                    }
                }
            }
            data_ <- MGmodel@Data$data
            group_ <- MGmodel@Data$group
            itemtype_ <- MGmodel@Model$itemtype
            customItems_ <- extract.mirt(MGmodel, 'customItems')
            customGroup_ <- extract.mirt(MGmodel, 'customGroup')
            model_ <- MGmodel@Model$model
            updatedModel <- do.call('multipleGroup',
                                    c(list(data=quote(data_), model=quote(model_),
                                           group=quote(group_), itemtype=quote(itemtype_),
                                           invariance=quote(invariance), constrain=quote(constrain),
                                           customItems=quote(customItems_),
                                           customGroup=quote(customGroup_), verbose=FALSE),
                                      refit_args, known_dots(list(...))), envir=environment())
            pick <- !keep
            if(drop) pick <- !pick
            if(!any(pick)) break
            tmp <- myLapply(X=items2test[pick], FUN=loop_test, progress=verbose, model=updatedModel,
                            which.par=which.par, values=values, Wald=Wald, drop=drop,
                            itemnames=itemnames, invariance=invariance, return_models=FALSE,
                            groups2test=groups2test, large=large, ISBIFACTOR=ISBIFACTOR,
                            refit_args=refit_args, ...)
            names(tmp) <- itemnames[items2test][pick]
            for(i in names(tmp))
                res[[i]] <- tmp[[i]]
            if(run_number == max_run) break
            run_number <- run_number + 1L
        }

        if(verbose && !(scheme %in% c('add', 'drop')))
            cat('\nComputing final DIF estimates...\n')
        pick <- !lastkeep
        if(return_seq_model) return(updatedModel)
        if(!any(pick)) return(as.mirt_df(data.frame())) # no items display DIF
        if(!(scheme %in% c('add', 'drop'))){ # will equal 'add/drop' if all items on first loop have DIF
            res <- myLapply(X=items2test[pick], FUN=loop_test, progress=verbose, model=updatedModel,
                            which.par=which.par, values=values, Wald=Wald, drop=FALSE,
                            itemnames=itemnames, invariance=invariance, return_models=return_models,
                            groups2test=groups2test, large=large, ISBIFACTOR=ISBIFACTOR,
                            refit_args=refit_args, ...)
            names(res) <- itemnames[items2test][pick]
        }
    }
    if(return_models) return(res)
    converged <- logical(length(res))
    for(i in seq_len(length(res))){
        if(!Wald) converged[i] <- attr(res[[i]], 'converged')
        attr(res[[i]], 'converged') <- attr(res[[i]], 'parnum') <- NULL
    }

    if(p.adjust != 'none'){
        if(Wald){
            ps <- do.call(c, lapply(res, function(x) x$p))
        } else {
            ps <- do.call(c, lapply(res, function(x, stat){
                if(stat == 'p') return(x[2L, 'p'])
                return(x[1L, stat] - x[2L, stat])
            }, stat = 'p'))
        }
        ps <- p.adjust(ps, p.adjust)
        attr(res, 'adj_p') <- ps
    }
    if(plotdif && any(scheme %in% c('add', 'add_sequential'))){
        # Wald tests have no information criteria, so flag items by their (adjusted) p-values
        if(Wald && seq_stat != 'p') pval <- .05
        if(seq_stat != 'p' && !Wald){
            statdiff <- do.call(c, lapply(res, function(x, stat){
                if(stat == 'p') return(x[2L, 'p'])
                return(x[1L, stat] - x[2L, stat])
            }, stat = seq_stat))
            keep <- statdiff <= 0
        } else {
            statdiff <- res$adj_p
            if(is.null(statdiff)){
                if(Wald){
                    statdiff <- do.call(c, lapply(res, function(x) x$p))
                } else {
                    statdiff <- do.call(c, lapply(res, function(x, stat){
                        if(stat == 'p') return(x[2L, 'p'])
                        return(x[1L, stat] - x[2L, stat])
                    }, stat = seq_stat))
                }
            }
            if(seq_stat == 'p' || Wald){
                statdiff <- p.adjust(statdiff, p.adjust)
                keep <- statdiff >= pval
            } else {
                keep <- !(statdiff <= 0 & !sapply(statdiff, closeEnough, low=-1e-4, up=1e-4))
            }
        }
        which.item <- match(names(res)[!keep], itemnames)
        if(length(which.item)){
            print(plot(MGmodel, type = type, which.items=which.item, facet_items=TRUE, ...))
        } else {
            message('No DIF items were detected for plotting.')
        }
    }
    adj_p <- attr(res, "adj_p")
    if(Wald && !return_models){
        res <- do.call(rbind, res)
        res$adj_p <- adj_p
        res <- data.frame(groups=paste0(groups2test,collapse=','), res)
        res <- as.mirt_df(res)
        return(res)
    }
    if(simplify && !return_models){
        DIF_coefs <- lapply(res, function(x) attr(x, 'coefs'))
        out <- lapply(res, function(x){
             r <- x[2L, ] - x[1L, ]
             if(!has_priors)
                r[,c("X2", 'df', 'p')] <- x[2L, c("X2", 'df', 'p')]
             else r[,c('df')] <- x[2L, c('df')]
             r$logLik <- NULL
             r
         })
         res <- data.frame(groups=paste0(groups2test,collapse=','),
                           converged, do.call(rbind, out))
         if(!has_priors) res$adj_p <- adj_p
         res <- as.mirt_df(res)
         attr(res, 'DIF_coefficients') <- DIF_coefs
    }
    return(res)
}

# was the model fitted to a projected E-table by pirt()?
is_pirt <- function(mod) isTRUE(mod@Options$technical$PIRT)

# likelihood-based statistics are not meaningful for models fitted to a projected E-table
stop_if_pirt <- function(what, mods, instead = 'wald()'){
    if(any(sapply(mods, is_pirt)))
        stop(what, ' not appropriate for pirt() models. Use ', instead, ' instead', call.=FALSE)
    invisible(NULL)
}

# starting values when the parameters in each element of parnum are no longer equal across groups.
# Only one member of an equality set carries the prior of the set, so the released parameters that
# were given a prior in the model get it back
DIF_drop_values <- function(values, parnum, constrain){
    for(pn in unlist(parnum)){
        set <- constrain[vapply(constrain, function(x) pn %in% x, logical(1L))]
        if(!length(set)) next
        from <- match(set[[1L]][1L], values$parnum)
        to <- match(pn, values$parnum)
        if(values$prior.type[to] == 'none' && values$prior.type[from] != 'none' &&
           !is.nan(values$prior_1[to]))
            values$prior.type[to] <- values$prior.type[from]
    }
    values
}

# starting values when the parameters in each element of parnum become equal across groups:
# the estimates from the fitted model, using the average of the newly constrained parameters.
# Returns NULL (default starting values) if these are not suitable: the model did not converge
# (its refits would start with a head start), the latent density is not Gaussian (no faster),
# or lower/upper asymptotes are estimated (local maxima)
DIF_add_values <- function(model, parnum){
    values <- mod2values(model)
    if(!extract.mirt(model, 'converged') || model@Options$dentype != 'Gaussian' ||
       any(values$est & values$parname %in% c('g', 'u'))) return(NULL)
    values$const <- 'none'
    for(pn in parnum){
        pick <- values$parnum %in% pn
        if(!all(values$est[pick]) || !all(is.finite(values$value[pick]))) return(NULL)
        values$value[pick] <- mean(values$value[pick])
    }
    # graded intercepts must be ordered, which can fail if only some of them are averaged
    pick <- values$class == 'graded' & grepl('^d[0-9]*$', values$parname)
    ordered <- tapply(values$value[pick], paste(values$group, values$item)[pick],
                      function(d) all(diff(d) < 0))
    if(!all(ordered)) return(NULL)
    values
}
