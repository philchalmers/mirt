#' Plot item and test scores without fitting a model
#'
#' Draws a variety of plots for exploring item response data before fitting an IRT model, such as the
#' distribution of the total scores, item difficulties, and how the responses to each
#' item relate to the total score. When individual items are plotted, the total score is computed
#' without the item of interest.
#'
#' Several of these plots assume that all items measure the same trait, and that
#' people with higher trait levels obtain higher scores. If this is true for most of the items,
#' the plots are also useful for spotting the items for which it is not.
#'
#' @aliases empirical_plot
#' @param data a \code{data.frame} or \code{matrix} of item responses (see \code{\link{mirt}}
#'   for typical input)
#' @param group (optional) grouping variable, of the same length as the rows in \code{data}, used to
#'   compare groups
#' @param org.data identical to \code{data}, but containing the original responses before they were
#'   scored (e.g., the options chosen in a multiple-choice test). Used in various item-level plots to
#'   inspect the incorrect options (distractors). The scored categories are highlighted
#'   using different sizes and line types
#' @param which.items a numeric vector indicating which items to plot.
#'   If NULL then plots for the whole test will be constructed instead
#' @param smooth logical; include a GAM smoother instead of the raw proportions? Default is FALSE
#' @param type character vector specifying type of plot to draw, some of which change as a function of
#'   the \code{which.items} input.
#'   \describe{
#'    \item{'prop' (default)}{cumulative total-score proportions. If \code{which.items} is
#'      specified then the proportion of people selecting each category is plotted
#'      against the total scores instead}
#'    \item{'hist'}{histogram of total scores}
#'    \item{'cor'}{heatmap of correlations. \code{...} arguments are passed to \code{\link{plot_cors}}}
#'    \item{'cordiff'}{heatmap of the difference between the correlations in two groups (requires that
#'      \code{group} has exactly two levels). \code{...} arguments are passed to \code{\link{plot_cors}}}
#'    \item{'bar'}{barplot of total scores}
#'    \item{'freq'}{item response frequencies (supports \code{which.items})}
#'    \item{'discrim'}{correlation between each item and the total score (without the item), to
#'      show how well the items discriminate}
#'    \item{'difficulty'}{mean/proportion of each item}
#'    \item{'discrim_diff'}{item-total correlations plotted against item difficulty}
#'    \item{'alpha_rm'}{coefficient alpha if each item were removed}
#'    \item{'boxplot'}{boxplots of the total scores for each response category
#'      (supports \code{which.items})}
#'    \item{'bubble'}{bubble plot of the response frequencies for a pair of items (requires that
#'      \code{which.items} has a length of two)}
#'   }
#'
#' @param sort logical; when applicable, sort the items first (e.g., in discrimination plot)?
#' @param formula formula used for the GAM smoother
#' @param main the main title for the plot. If NULL an internal default will be used
#' @param auto.key plotting argument passed to \code{\link[lattice]{lattice}}
#' @param par.strip.text plotting argument passed to \code{\link[lattice]{lattice}}
#' @param par.settings plotting argument passed to \code{\link[lattice]{lattice}}
#' @param discrim.cut horizontal cut-off line to use when \code{type = 'discrim'}. Default
#'   is .2 (to omit, use \code{NA})
#' @param ts_fun function used to compute the total scores (see \code{\link{itemstats}})
#' @param devAskNewPage for plots that return multiple graphics, should there be user prompts?
#' @param ... additional arguments to be passed to \code{\link[lattice]{lattice}} and \code{coef()}
#' @keywords empirical plots
#' @export empirical_plot
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @seealso \code{\link{itemstats}}, \code{\link{itemplot}}, \code{\link{itemGAM}}, \code{\link{plot_cors}}
#' @examples
#'
#' \donttest{
#'
#' SAT12[SAT12 == 8] <- NA
#' data <- key2binary(SAT12,
#'    key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#'
#' # test plot
#' empirical_plot(data)
#'
#' # alias shorthand
#' eplot(data, type = 'cor')
#'
#' eplot(data, type = 'cor')
#' eplot(data, type = 'hist')
#' eplot(data, type = 'hist', ts_fun=rowMeans)
#' eplot(data, type = 'hist', breaks=20)
#' eplot(data, type = 'bar')
#' eplot(data, type = 'discrim')
#' eplot(data, type = 'discrim', sort=TRUE)
#' eplot(data, type = 'difficulty')
#' eplot(data, type = 'difficulty', sort=TRUE)
#' eplot(data, type = 'discrim_diff')
#' eplot(data, type = 'alpha_rm')
#' eplot(data, type = 'freq')
#'
#'
#' # items 1, 2 and 5
#' eplot(data, c(1, 2, 5), type = 'freq')
#' eplot(data, c(1, 2, 5))
#' eplot(data, c(1, 2, 5), smooth = TRUE)
#' eplot(data, c(1, 2, 5), type = 'boxplot')
#' eplot(data, c(1, 2), type = 'bubble')
#' eplot(data, c(1, 5), type = 'bubble')
#'
#' # replace weird looking items with unscored versions for diagnostics
#' eplot(data, 32)
#' data2 <- data
#' data2[,32] <- SAT12[,32]
#' eplot(data2, 32)
#' eplot(data2, 32, smooth = TRUE)
#'
#' # alternatively, distractor analyses using original dataset
#' eplot(data, which.items=32, org.data=SAT12)
#' eplot(data, which.items=32, org.data=SAT12, smooth=TRUE)
#' eplot(data, which.items=1:12, org.data=SAT12, smooth=TRUE)
#' eplot(data, which.items=13:32, org.data=SAT12, smooth=TRUE)
#'
#' # example where item 32 has two correct scoring keys, and item 31
#' # is incorrectly scored (perhaps miskeyed)
#' key <- cbind(c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,1,5),
#'              c(rep(NA, 31), 3))
#' data2 <- key2binary(SAT12, key=key)
#'
#' # item 30 is correct, but 31 proportions do not climb. Item 32 has two
#' # highlighted correct answers
#' eplot(data2, which.items=30:32, org.data=SAT12)
#' eplot(data2, which.items=30:32, org.data=SAT12, smooth=TRUE)
#'
#'
#' #################
#' # polytomous response data
#' eplot(Science)
#' eplot(Science, type = 'cor')
#' eplot(cbind(Science,
#'    Science + sample(-1:1, prod(dim(Science)), replace=TRUE)), type = 'cor')
#' eplot(Science, type = 'hist', breaks=20)
#' eplot(Science, type = 'freq')
#' eplot(Science, type = 'difficulty')
#' eplot(Science, type = 'discrim_diff')
#' eplot(Science, type = 'boxplot')
#'
#' # item-level
#' eplot(Science, c(1, 2), type = 'bubble')
#' eplot(Science, c(1, 3), type = 'bubble')
#' eplot(Science, which.items = 1:4, type = 'prop')
#' eplot(Science, which.items = 1:4, type = 'prop', smooth=TRUE)
#'
#' # last plot very similar to model-based approach (though conditioned
#' #   on reduced total scores rather than scaled latent trait)
#' mod <- mirt(Science)
#' plot(mod, type='trace')
#'
#' # when missing values present
#' Science[1:3, 1] <- NA
#' Science[6:8, 2] <- NA
#' eplot(Science, type = 'freq')
#'
#'
#' #####################
#' # Using the group input
#'
#' # single factor
#' set.seed(12345)
#' a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
#' d <- matrix(rnorm(15,0,.7),ncol=1)
#' itemtype <- rep('2PL', nrow(a))
#' N <- 1000
#' dataset1 <- simdata(a, d, N, itemtype)
#' dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
#' data <- rbind(dataset1, dataset2)
#' group <- c(rep('D1', N), rep('D2', N))
#'
#' # test plot
#' eplot(data, group=group)
#' eplot(data, type = 'cor', group=group)
#'
#' # this is likely more useful
#' eplot(data, type = 'cordiff', group=group)
#'
#' eplot(data, type = 'hist', group=group)
#' eplot(data, type = 'hist', ts_fun=rowMeans, group=group)
#' eplot(data, type = 'hist', breaks=20, group=group)
#' eplot(data, type = 'bar', group=group)
#' eplot(data, type = 'discrim', group=group)
#' eplot(data, type = 'discrim', sort=TRUE, group=group)
#' eplot(data, type = 'difficulty', group=group)
#' eplot(data, type = 'difficulty', sort=TRUE, group=group)
#' eplot(data, type = 'discrim_diff', group=group)
#' eplot(data, type = 'alpha_rm', group=group)
#' eplot(data, type = 'freq', group=group)
#'
#' }
empirical_plot <- function(data, which.items = NULL, type = 'prop', group=NULL,
                           smooth = FALSE, sort=FALSE, formula = resp ~ s(TS, k = 5),
                           org.data = NULL, ts_fun = rowSums,
                           discrim.cut = .2, main = NULL, par.strip.text = list(cex = 0.7),
                           devAskNewPage = interactive(),
                           par.settings = list(strip.background = list(col = '#9ECAE1'),
                                               strip.border = list(col = "black")),
                           auto.key = list(space = 'right', points=FALSE, lines=TRUE), ...){
    stopifnot(is.matrix(data) || is.data.frame(data))
    if(is.null(which.items) && type %in% c("freq", 'boxplot', 'cor', 'cordiff'))
        which.items <- 1:ncol(data)
    stopifnot(type %in% c('prop', 'hist', 'boxplot', 'bubble', 'alpha_rm', 'bar', 'cor', 'cordiff',
                          'discrim', 'difficulty', 'discrim_diff', 'freq'))
    if(is.null(which.items))
        stopifnot("Must specify which.items"=type %in%
                      c('prop', 'hist', 'alpha_rm', 'discrim', 'difficulty', 'discrim_diff', 'bar'))
    if(type == 'cor' || type == 'cordiff'){
        # index directly: subset() fails for classed matrices (e.g., 'loadings')
        if(is.matrix(data)) data <- unclass(data)
        if(!is.null(group)){
            if(!is.factor(group)) group <- factor(group)
            ugroups <- unique(group)
            ngroups <- length(unique(group))
            ret <- vector('list', ngroups)
            names(ret) <- ugroups
            if(type == 'cordiff'){
                stopifnot("cordiff only supported when there are two groups in group"=ngroups == 2)
                R1 <- cor(data[group == ugroups[1], which.items, drop=FALSE], use = 'pairwise.complete')
                R2 <- cor(data[group == ugroups[2], which.items, drop=FALSE], use = 'pairwise.complete')
                ret <- plot_cors(R1 - R2,
                                 main = sprintf('Difference between %s and %s',
                                                ugroups[1], ugroups[2]), ...)
                return(ret)
            } else {
                on.exit(devAskNewPage(options("device.ask.default")[[1]]), add=TRUE)
                devAskNewPage(devAskNewPage)
                for(i in 1:ngroups){
                    ret[[i]] <- plot_cors(data[group == ugroups[i], which.items, drop=FALSE],
                                          main = paste0('group: ', ugroups[i]), ...)
                    print(ret[[i]])
                }
            }
            return(invisible(ret))
        }
        return(plot_cors(data[, which.items, drop=FALSE], ...))
    }
    if(type %in% c('boxplot', 'bubble')) smooth <- FALSE
    if(!(type %in% c('freq')))
        data <- na.omit(as.matrix(data))
    if(is.null(org.data))
        org.data <- data
    if(!(type %in% c('freq')))
        org.data <- na.omit(as.matrix(org.data))
    stopifnot("dimensions of org.data do not match data" =
                  all(dim(data) == dim(org.data)))
    K <- apply(org.data, 2, function(x) length(unique(x)))
    if(all(K == 2L)) auto.key <- FALSE
    key <- NULL
    if(!identical(data, org.data)){
        key <- lapply(1:ncol(data), \(i){
            na.omit(unique(org.data[data[,i] == 1, i]))
        })
        names(key) <- colnames(data)
        key <- key[which.items]
    }
    TS <- ts_fun(data)
    if(is.null(group)){
        ord <- order(TS)
        data <- data[ord,]
        org.data <- org.data[ord,]
        TS <- TS[ord]
    }
    tab <- table(TS)
    if(type %in% c('discrim', 'difficulty', 'discrim_diff', 'freq', 'alpha_rm')){
        isummary <- itemstats(data, ts_fun=ts_fun, itemfreq = 'proportions', group=group)
        if(is.null(group)){
            is <- isummary$itemstats
            is$item <- factor(rownames(is), levels=colnames(data))
            if(type == 'discrim'){
                if(sort){
                    is <- is[order(is$cor_if_rm),]
                    is$item <- factor(as.character(is$item), levels=as.character(is$item))
                }
                plt <- lattice::xyplot(cor_if_rm ~ item, is,
                                       pch = 16,
                                       panel = function(x, y, ...) {
                                           panel.xyplot(x, y, type = 'b', lty = 'dashed', ...)
                                           panel.abline(h = discrim.cut, col='red', lty=2)
                                           panel.abline(h = 0, col='black', lty=1)
                                       },
                                       main = if(is.null(main)) "Reduced Item-Total Correlation" else main,
                                       xlab = 'Item', ylab='Correlation',
                                       scales = list(x = list(rot = 90)), ...)
                return(plt)
            }
            if(type == 'difficulty'){
                if(sort){
                    is <- is[order(is$mean),]
                    is$item <- factor(as.character(is$item), levels=as.character(is$item))
                }
                plt <- lattice::xyplot(mean ~ item, is, type = 'b', lty = 'dashed',
                                       pch = 16,
                                       main = if(is.null(main)) "Item Difficulty" else main,
                                       xlab = 'Item', ylab='Mean',
                                       scales = list(x = list(rot = 90)), ...)
                return(plt)
            }
            if(type == 'discrim_diff'){
                plt <- lattice::xyplot(cor_if_rm ~ mean, is,
                                       pch = 16,
                                       panel = function(x, y, subscripts, ...) {
                                           panel.xyplot(x, y, ...)
                                           panel.text(x, y, labels = is$item[subscripts],
                                                      pos = 3, offset = 0.8, cex = 0.75, col = "black")
                                           panel.abline(h = discrim.cut, col='red', lty=2)
                                           panel.abline(h = 0, col='black', lty=1)
                                       },
                                       main = if(is.null(main)) "Difficulty by Discrimination" else main,
                                       xlab = 'Mean', ylab='Reduced item-total correlation', ...)
                return(plt)
            }
            if(type == 'freq'){
                Freq <- cbind(item=is$item, isummary$proportions * isummary$overall$N)[which.items,]
                mlt <- reshape(Freq, varying=list(which(colnames(Freq) != 'item')),
                               direction='long', v.names='freq', timevar = 'cat',
                               times=colnames(isummary$proportions))
                mlt$cat[is.na(mlt$cat)] <- '<NA>'
                mlt$cat <- factor(mlt$cat)
                col <- rep('#9ECAE1', length(levels(mlt$cat)))
                if(any(mlt$cat == '<NA>')) col[length(col)] <- 'red'
                plt <- lattice::barchart(freq ~ cat|item, mlt, horizontal = FALSE,
                                         ylab = 'Frequency', xlab = 'Category', col = col,
                                  main = if(is.null(main)) "Item Response Frequency" else main, ...)
                return(plt)
            }
            if(type == 'alpha_rm'){
                if(sort){
                    is <- is[order(is$alpha_if_rm),]
                    is$item <- factor(as.character(is$item), levels=as.character(is$item))
                }
                plt <- lattice::xyplot(alpha_if_rm ~ item, is,
                                       pch = 16,
                                       panel = function(x, y, ...) {
                                           panel.xyplot(x, y, type = 'b', lty = 'dashed', ...)
                                           panel.abline(h = isummary$overall$alpha, lty=2)
                                       },
                                       main = if(is.null(main)) "Alpha if Item Removed" else main,
                                       xlab = 'Item', ylab=expression(alpha),
                                       ylim = c(min(is$alpha_if_rm) - .05, max(is$alpha_if_rm) + .05),
                                       scales = list(x = list(rot = 90)), ...)
                return(plt)
            }
        } else { # multiple-group
            is <- lapply(isummary, \(x) x$itemstats)
            is <- lapply(is, \(x){
                x$item <- factor(rownames(x), levels=colnames(data))
                x
            })
            if(type == 'discrim'){
                if(sort){
                    ord <- order(is[[1]]$cor_if_rm)
                    lvls <- as.character(is[[1]]$item[ord])
                    is <- lapply(is, \(x){
                        x <- x[ord, ]
                        x$item <- factor(as.character(x$item), levels=lvls)
                        x
                    })
                }
                grouplvl <- rep(names(is), each=nrow(is[[1]]))
                isbind <- do.call(rbind, is)
                isbind$group <- grouplvl
                plt <- lattice::xyplot(cor_if_rm ~ item, isbind, group=group,
                                       pch = 16,
                                       panel = function(x, y, ...) {
                                           panel.xyplot(x, y, type = 'b', lty = 'dashed', ...)
                                           panel.abline(h = discrim.cut, col='red', lty=2)
                                           panel.abline(h = 0, col='black', lty=1)
                                       },
                                       main = if(is.null(main)) "Reduced Item-Total Correlation" else main,
                                       xlab = 'Item', ylab='Correlation',
                                       scales = list(x = list(rot = 90)),
                                       auto.key=TRUE, ...)
                return(plt)
            }
            if(type == 'difficulty'){
                if(sort){
                    ord <- order(is[[1]]$mean)
                    lvls <- as.character(is[[1]]$item[ord])
                    is <- lapply(is, \(x){
                        x <- x[ord, ]
                        x$item <- factor(as.character(x$item), levels=lvls)
                        x
                    })
                }
                grouplvl <- rep(names(is), each=nrow(is[[1]]))
                isbind <- do.call(rbind, is)
                isbind$group <- grouplvl
                plt <- lattice::xyplot(mean ~ item, isbind, type = 'b', lty = 'dashed',
                                       pch = 16, group=group,
                                       main = if(is.null(main)) "Item Difficulty" else main,
                                       xlab = 'Item', ylab='Mean',
                                       scales = list(x = list(rot = 90)),
                                       auto.key=TRUE, ...)
                return(plt)
            }
            if(type == 'discrim_diff'){
                grouplvl <- rep(names(is), each=nrow(is[[1]]))
                isbind <- do.call(rbind, is)
                isbind$group <- grouplvl
                plt <- lattice::xyplot(cor_if_rm ~ mean|group, isbind,
                                       pch = 16, groups=isbind$group,
                                       panel = function(x, y, subscripts, groups, ...) {
                                           panel.xyplot(x, y, subscripts=subscripts, groups=groups, ...)
                                           panel.text(x, y, labels = isbind$item[subscripts],
                                                      pos = 3, offset = 0.8, cex = 0.75, col = "black")
                                           panel.abline(h = discrim.cut, col='red', lty=2)
                                           panel.abline(h = 0, col='black', lty=1)
                                       },
                                       main = if(is.null(main)) "Difficulty by Discrimination" else main,
                                       xlab = 'Mean', ylab='Reduced item-total correlation',
                                       auto.key=TRUE, ...)
                return(plt)
            }
            if(type == 'alpha_rm'){
                if(sort){
                    ord <- order(is[[1]]$alpha_if_rm)
                    lvls <- as.character(is[[1]]$item[ord])
                    is <- lapply(is, \(x){
                        x <- x[ord, ]
                        x$item <- factor(as.character(x$item), levels=lvls)
                        x
                    })
                }
                grouplvl <- rep(names(is), each=nrow(is[[1]]))
                isbind <- do.call(rbind, is)
                isbind$group <- grouplvl
                tpar <- trellis.par.get()
                plt <- lattice::xyplot(alpha_if_rm ~ item, isbind, groups=group,
                                       pch = 16,
                                       panel = function(x, y, groups, ...) {
                                           panel.xyplot(x, y, type = 'b', lty = 'dashed', groups=groups, ...)
                                           alphas <- sapply(isummary, \(x) x$overall$alpha)
                                           panel.abline(h = alphas,
                                                        col=tpar$superpose.symbol$col[1:length(unique(group))], lty=2)
                                       },
                                       main = if(is.null(main)) "Alpha if Item Removed" else main,
                                       xlab = 'Item', ylab=expression(alpha),
                                       ylim = c(min(isbind$alpha_if_rm) - .05, max(isbind$alpha_if_rm) + .05),
                                       scales = list(x = list(rot = 90)), ...)
                return(plt)
            }
            if(type == 'freq'){
                ngroups <- length(unique(group))
                Freq <- do.call(rbind, lapply(1:ngroups, \(i){
                    cbind(item=is[[i]]$item,
                                  isummary[[i]]$proportions * isummary[[i]]$overall$N,
                          group=names(is)[i])[which.items,]
                }))
                mlt <- reshape(Freq, varying=list(which(colnames(Freq) != c('item', 'group'))),
                               direction='long', v.names='freq', timevar = 'cat',
                               times=colnames(isummary[[1]]$proportions))
                mlt$cat[is.na(mlt$cat)] <- '<NA>'
                mlt$cat <- factor(mlt$cat)
                plt <- lattice::barchart(freq ~ cat|item, mlt, horizontal = FALSE, group=group,
                                         ylab = 'Frequency', xlab = 'Category',
                                         main = if(is.null(main)) "Item Response Frequency" else main,
                                         auto.key=TRUE, ...)
                return(plt)
            }

        }
    }
    if(type == 'bubble'){
        if(!is.null(group))
            stop('type = \'bubble\' not supported for multiple group inputs', call.=FALSE)
        stopifnot("which.items must be of length two"=length(which.items) == 2)
        dat.sub <- as.data.frame(data[,which.items, drop=FALSE])
        colnames(dat.sub) <- c('x', 'y')
        tab <- as.data.frame(table(dat.sub))
        cfs <- coef(lm(y ~ x, dat.sub))
        if(min(dat.sub$y) == 0) cfs[1] <- cfs[1] + 1
        plt <- lattice::xyplot(y ~ x, tab,
                               panel = function(x, y, subscripts, cex, cfs, ...) {
                                   panel.xyplot(x, y, cex = cex[subscripts], ...)
                                   panel.abline(coef=cfs, col='red', lty=2, lwd=2)
                               },
                               pch = 16, cfs=cfs,
                               cex=sqrt(tab$Freq) / max(sqrt(tab$Freq)) * 3,
                               main = if(is.null(main))
                                   paste0('Correlation = ', round(cor(dat.sub)[1,2], 2)) else main,
                               xlab = colnames(data)[which.items[1]],
                               ylab = colnames(data)[which.items[2]])
        return(plt)
    }
    if(is.null(which.items)){
        if(is.null(group)){
            if(type == 'prop'){
                prop <- cumsum(tab) / nrow(data)
                df <- data.frame(TS=as.integer(names(tab)), P=prop)
                plt <- lattice::xyplot(P ~ TS, df, type = 'b',
                                       main = if(is.null(main)) 'Cumulative Composite Score' else main,
                                       xlab = 'Composite Score', ylab = 'Cumulative Proportion',
                                       ylim = c(-.1, 1.1), ...)
            } else if(type == 'hist'){
                plt <- lattice::histogram(TS,
                                          main = if(is.null(main)) 'Composite Scores' else main,
                                          xlab = 'Composite Score', ylab = 'Frequency', type = 'count', ...)
            } else if(type == 'bar'){
                plt <- lattice::barchart(table(TS), horizontal = FALSE,
                                         main = if(is.null(main)) 'Composite Scores' else main,
                                         xlab = 'Composite Score', ylab = 'Frequency', ...)
            }
        } else { # multiple-group
            lvls <- levels(factor(group))
            if(type == 'prop'){
                df <- lapply(lvls, \(x){
                    pick <- group == x
                    tab <- table(TS[pick])
                    prop <- cumsum(tab) / sum(pick)
                    data.frame(TS=as.integer(names(tab)), P=prop, group=x)
                })
                df <- do.call(rbind, df)
                plt <- lattice::xyplot(P ~ TS, df, type = 'b', group=group,
                                       main = if(is.null(main)) 'Cumulative Composite Score' else main,
                                       xlab = 'Composite Score', ylab = 'Cumulative Proportion',
                                       ylim = c(-.1, 1.1), auto.key=TRUE, ...)
            } else if(type == 'hist'){
                df <- data.frame(TS, group)
                plt <- lattice::histogram( ~ TS|group, df,
                                          main = if(is.null(main)) 'Composite Scores' else main,
                                          xlab = 'Composite Score', ylab = 'Frequency', type = 'count', ...)
            } else if(type == 'bar'){
                tabs <- lapply(lvls, \(x){
                    pick <- group == x
                    data.frame(table(TS[pick]), group=x)
                })
                df <- do.call(rbind, tabs)
                plt <- lattice::barchart(Freq ~ Var1 | group, df, horizontal = FALSE,
                                         main = if(is.null(main)) 'Composite Scores' else main,
                                         xlab = 'Composite Score', ylab = 'Frequency', ...)
            }

        }
    } else {
        stopifnot(all(which.items >= 1L & which.items <= ncol(data)))
        if(!is.null(group)){
            on.exit(devAskNewPage(options("device.ask.default")[[1]]), add=TRUE)
            devAskNewPage(devAskNewPage)
            ugroups <- unique(group)
            ngroups <- length(unique(group))
            ret <- vector('list', ngroups)
            names(ret) <- ugroups
            for(i in 1:ngroups){
                pick <- group == ugroups[i]
                ret[[i]] <- empirical_plot(subset(data, pick),
                                      main = paste0('group: ', ugroups[i]),
                                      which.items=which.items, type=type, group=NULL,
                                      smooth=smooth, sort=sort, formula=formula,
                                      org.data=subset(org.data, pick), ts_fun=ts_fun, discrim.cut=discrim.cut,
                                      par.strip.text =par.strip.text, devAskNewPage=FALSE,
                                      par.settings=par.settings, auto.key=auto.key, ...)
                print(ret[[i]])
            }
            return(invisible(ret))
        }
        pltdat <- vector('list', length(which.items))
        nms <- colnames(data)
        for(i in 1:length(which.items)){
            item <- org.data[, which.items[i]]
            TS <- ts_fun(data[ ,-which.items[i]])
            ord <- order(TS)
            item <- item[ord]
            TS <- TS[ord]
            if(smooth){
                uniq <- sort(unique(item))
                if(length(uniq) == 2L) uniq <- uniq[2L]
                splt <- as.list(uniq)
                for(j in 1:length(uniq)){
                    df <- data.frame(resp = item==uniq[j], TS=TS)
                    props <- fitted(gam(formula, df, family = binomial()))
                    splt[[j]] <- data.frame(item=nms[which.items[i]], TS=TS,
                                            props=as.numeric(props), cat=uniq[j])
                }
                pltdat[[i]] <- do.call(rbind, splt)
            } else {
                tab <- table(TS)
                tmptab <- tab
                splt <- split(TS, item)
                if(type != "boxplot")
                    if(length(splt) == 2L) splt[[1L]] <- NULL
                for(j in 1:length(splt)){
                    tmptab[] <- NA
                    tab2 <- table(splt[[j]])
                    tmptab[names(tab) %in% names(tab2)] <- unname(tab2)
                    props <- tmptab / tab
                    names(props) <- names(tab)
                    splt[[j]] <- data.frame(item=nms[which.items[i]], TS=as.integer(names(tab)),
                                            props=as.numeric(props), freq=as.numeric(tab),
                                            cat=names(splt)[j])
                }
                pltdat[[i]] <- do.call(rbind, splt)
            }
        }
        df <- na.omit(do.call(rbind, pltdat))
        df$cat <- factor(df$cat)
        df$item <- factor(df$item, levels=colnames(data)[which.items])
        if(type == "boxplot"){
            plt <- lattice::bwplot(TS ~ cat | item, df,
                                   main = if(is.null(main)) "Item Category by Composite" else main,
                                   xlab = 'Item Category', ylab = 'Reduced Composite Score',
                                   par.strip.text=par.strip.text, par.settings=par.settings,
                                   auto.key=auto.key, ...)
        } else if(type == 'prop'){
            plt <- lattice::xyplot(props ~ TS|item, df, groups = cat,
                                   type = ifelse(smooth, 'l', 'b'),
                                   panel = function(x, y, groups, ...) {
                                       current_panel <- panel.number()
                                       lwd <- lty <- rep(1, length(unique(groups)))
                                       if(is.list(key)){
                                           lty[] <- 2
                                           item <- levels(df$item)[current_panel]
                                           pick <- levels(groups) %in% key[[item]]
                                           lwd[pick] <- 2
                                           lty[pick] <- 1
                                       }
                                       panel.xyplot(x, y, groups=groups, lwd=lwd, lty=lty, ...)
                                   },
                                   main = if(is.null(main)) "Item-Total Plot" else main,
                                   xlab = 'Reduced Composite Score', ylab = 'Proportion',
                                   par.strip.text=par.strip.text, par.settings=par.settings,
                                   auto.key=auto.key, ylim = c(-.1, 1.1), ...)
        }
    }
    plt
}


#' Plot a correlation matrix
#'
#' Draws a correlation matrix as a heatmap, making it easier to spot patterns among many variables.
#' Other matrices, such as factor loadings, can be plotted as well (see \code{symmetric}).
#'
#' @param r square matrix (correlations, or any matrix with values on a common
#'              scale), or a data.frame/non-square matrix of raw data, in which
#'              case \code{cor(r, use = "pairwise.complete.obs")} is computed.
#'              When \code{symmetric = FALSE} any J x K matrix (e.g., a matrix
#'              of factor loadings) is plotted as given
#' @param numbers    print the (rounded) values in the cells
#' @param colors     if FALSE, a grey scale is used
#' @param n          number of colour bins
#' @param main       title
#' @param zlim       range of the colour scale (values are clamped to it)
#' @param show.legend draw the colour key
#' @param labels     variable names (default: dimnames of r)
#' @param select     indices/names of the variables to show
#' @param pval       optional matrix of p-values (same dim as r). If supplied, the
#'              upper triangle shows the p-values as plain text with no colour
#'              fill, and the lower triangle/diagonal show the coloured
#'              correlations
#' @param cuts       p-value cutpoints for stars, e.g. c(.001, .01) -> *** / ** / *
#'              (a final single * is used for p < .05)
#' @param stars      optionally draw significance stars after the lower-triangle
#'             correlations (requires pval; FALSE by default, since the
#'              p-values themselves are shown in the upper triangle)
#' @param pdigits    decimals for printed p-values (smaller values print as <.001)
#' @param scale      if TRUE, text is drawn at size cex for every cell (diagonal
#'              included) whose |r| >= thresh, and shrinks linearly with |r|
#'              below thresh
#' @param thresh     \code{|r|} below which the text starts to shrink
#' @param min.cex    smallest relative text size (reached as |r| -> 0)
#' @param fit        if \code{TRUE}, text is shrunk (never enlarged) to fit the drawn cells;
#'              the size is measured at draw time, so it adapts to the device.
#' @param cex   A common shrink factor is set from the bulk of the labels (not the
#'              single widest one), then any label that still overflows its own
#'              cell is capped individually
#' @param fill       proportion of a cell width/height the typical label may fill
#' @param drop.zero  drop the leading zero of the printed values (.45, -.45)
#' @param upper      draw the upper triangle?
#' @param diag       draw the diagonal?
#' @param symmetric  if \code{TRUE} (default), \code{r} is treated as a symmetric
#'              correlation-type matrix (raw data are converted with \code{cor()}),
#'              and the \code{upper}, \code{diag}, and \code{pval} triangle options apply.
#'              If \code{FALSE}, \code{r} is plotted cell-by-cell as a general
#'              J x K matrix (rows on the y-axis, columns on the x-axis), such as
#'              a matrix of (standardized) factor loadings. In this case \code{upper}
#'              and \code{diag} are ignored, \code{labels} names the columns,
#'              \code{select} subsets the rows, and \code{pval} (also J x K) is
#'              only used to draw significance stars on every cell
#' @param  xaxis       1 = x labels at the bottom, 3 = at the top
#' @param  xlas       rotation (degrees) of x labels
#' @param  gr         colour-ramp function, e.g., \code{colorRampPalette(c("red","white","blue"))}
#' @param  digits     digits shown in cells
#' @param  alpha      transparency of the cell colours
#' @param  border     colour of cell borders (NA/"transparent" for none)
#' @param  ...        passed on to \code{lattice::levelplot()}
#' @export
#'
plot_cors <- function(r, numbers = TRUE, colors = TRUE, n = 51,
                            main = NULL, zlim = c(-1, 1), show.legend = TRUE,
                            labels = NULL, select = NULL, pval = NULL,
                            cuts = c(.001, .01), stars = FALSE, pdigits = 3, scale = TRUE,
                            cex = 1, thresh = .2, min.cex = .6, drop.zero = TRUE,
                            fit = TRUE, fill = .9,
                            upper = TRUE, diag = TRUE,
                            symmetric = TRUE, xaxis = 1, xlas = 90,
                            gr = NULL, digits = 2, alpha = .75,
                            border = "white", ...) {
    stopifnot(requireNamespace("lattice", quietly = TRUE))
    if (is.data.frame(r)) r <- as.matrix(r)
    if (!is.matrix(r)) stop("'r' must be a matrix or data.frame")
    r <- unclass(r)                     # drop classes such as 'loadings'
    if (symmetric && nrow(r) != ncol(r))
        r <- stats::cor(r, use = "pairwise.complete.obs")
    if (!is.null(pval)) {
        pval <- as.matrix(pval)
        if (!all(dim(pval) == dim(r))) stop("'pval' must have the same dimensions as 'r'")
    }

    ## names
    if (is.null(labels)) labels <- colnames(r)
    if (is.null(labels))
        labels <- paste0(if (symmetric) "V" else "F", seq_len(ncol(r)))
    if (is.null(rownames(r)))
        rownames(r) <- if (symmetric) labels else paste0("V", seq_len(nrow(r)))
    colnames(r) <- labels
    if (!is.null(pval)) { dimnames(pval) <- dimnames(r) }

    ## subset
    if (!is.null(select)) {
        csel <- if (symmetric) select else seq_len(ncol(r))
        r <- r[select, csel, drop = FALSE]
        if (!is.null(pval)) pval <- pval[select, csel, drop = FALSE]
    }
    pr <- nrow(r)
    p <- ncol(r)
    nms <- colnames(r)

    ## mask triangles (symmetric matrices only)
    keep <- matrix(TRUE, pr, p)
    if (symmetric) {
        if (!upper) keep[upper.tri(keep)] <- FALSE
        if (!diag)  diag(keep) <- FALSE
    }

    ## long format; row 1 plotted at the top
    df <- expand.grid(row = seq_len(pr), col = seq_len(p))
    df$z <- as.vector(r)               # row varies fastest = column-major, matching as.vector()
    df$z[!as.vector(keep)] <- NA
    ## when p-values are supplied the upper triangle holds p-values: those
    ## cells get no fill, so they are excluded from the colour variable
    has.p <- !is.null(pval)
    if (symmetric) {
        is.up <- df$row < df$col
        is.lo <- df$row > df$col
    } else {                            # no triangles: stars on every cell
        is.up <- rep(FALSE, nrow(df))
        is.lo <- rep(TRUE, nrow(df))
    }
    if (has.p) df$z[is.up] <- NA
    df$zc <- pmin(pmax(df$z, zlim[1]), zlim[2])   # clamp to colour range

    ## p-value matrix, symmetrised (use the other triangle if one is missing)
    if (has.p) {
        pm <- pval
        if (symmetric) pm[is.na(pm)] <- t(pm)[is.na(pm)]
        pv <- as.vector(pm)
    }
    if (stars && !has.p) stop("'stars = TRUE' requires 'pval'")

    ## cell text
    txt <- rep("", nrow(df))
    if (numbers) {
        txt <- formatC(df$z, digits = digits, format = "f")
        ## unit diagonal printed as "1" rather than "1.00" to save space
        is.unit <- symmetric & df$row == df$col & !is.na(df$z) & abs(df$z - 1) < 1e-8
        txt[is.unit] <- "1"
        ## drop the leading zero (0.45 -> .45, -0.45 -> -.45) to save space
        if (drop.zero) txt <- sub("^(-?)0\\.", "\\1.", txt)
    }
    txt[is.na(df$z)] <- ""
    if (stars) {                        # stars go on the lower-triangle correlations
        cuts <- sort(cuts)
        st <- ifelse(pv < cuts[1], "***",
                     ifelse(pv < cuts[2], "**",
                            ifelse(pv < .05,     "*", "")))
        st[!is.lo | is.na(st)] <- ""
        txt <- paste0(txt, st)
    }
    if (has.p && symmetric) {           # p-values in the upper triangle
        up <- is.up & keep[cbind(df$row, df$col)] & !is.na(pv)
        ptxt <- ifelse(pv < 10^-pdigits, paste0("<.", strrep("0", pdigits - 1), "1"),
                       formatC(pv, digits = pdigits, format = "f"))
        if (drop.zero) ptxt <- sub("^0\\.", ".", ptxt)
        txt[up] <- ptxt[up]
    }
    df$txt <- txt
    df$cex <- cex
    if (scale) {
        ok <- !is.na(df$zc)
        df$cex[ok] <- cex * pmax(min.cex, pmin(1, abs(df$zc[ok]) / thresh))
    }

    ## colours
    if (colors) {
        if (is.null(gr)) gr <- grDevices::colorRampPalette(c("red", "white", "blue"))
        cols <- gr(n)
    } else {
        cols <- grDevices::gray(seq(0, 1, length.out = n))
    }
    cols <- grDevices::adjustcolor(cols, alpha.f = alpha)
    brks <- seq(zlim[1], zlim[2], length.out = n + 1)

    ## legend
    ck <- if (show.legend) list(space = "right", width = 1.2, tck = .6) else FALSE

    ## axes: y runs top-to-bottom, so reverse ylim
    sc <- list(x = list(at = seq_len(p), labels = nms, rot = xlas, tck = 0,
                        alternating = if (xaxis == 3) 2 else 1),
               y = list(at = seq_len(pr), labels = rownames(r), rot = 0, tck = 0,
                        alternating = 1))

    lattice::levelplot(
        zc ~ col * row, data = df,
        main = main, xlab = NULL, ylab = NULL,
        at = brks, col.regions = cols, colorkey = ck,
        scales = sc, xlim = c(.5, p + .5), ylim = c(pr + .5, .5),
        aspect = "iso", border = border,
        panel = function(x, y, z, subscripts, ...) {
            lattice::panel.levelplot(x, y, z, subscripts, ...)
            if (numbers || stars || has.p) {
                s  <- subscripts[nzchar(df$txt[subscripts])]
                cx <- df$cex[s]
                if (fit && length(s)) {
                    fs <- lattice::trellis.par.get("fontsize")$text
                    wi <- grid::convertWidth(grid::unit(1, "npc"), "inches", valueOnly = TRUE) / p
                    hi <- grid::convertHeight(grid::unit(1, "npc"), "inches", valueOnly = TRUE) / pr
                    str <- df$txt[s]
                    u   <- unique(str)
                    gp  <- grid::gpar(fontsize = fs)
                    tw1 <- vapply(u, function(z)
                        grid::convertWidth(grid::grobWidth(grid::textGrob(z, gp = gp)),
                                           "inches", valueOnly = TRUE), numeric(1))
                    th1 <- grid::convertHeight(grid::grobHeight(grid::textGrob("0", gp = gp)),
                                               "inches", valueOnly = TRUE)
                    tw  <- tw1[match(str, u)]
                    ratio <- pmin(fill * wi / tw, fill * hi / th1) / cx
                    f   <- min(1, stats::quantile(ratio, .1, names = FALSE))
                    cx  <- pmin(cx * f, 0.98 * wi / tw)
                }
                lattice::panel.text(df$col[s], df$row[s], df$txt[s],
                                    cex = cx, col = "black")
            }
        },
        ...
    )
}

#' @rdname empirical_plot
#' @export
eplot <- empirical_plot