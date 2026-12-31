#' Descriptive item and test statistics
#'
#' Computes classical descriptive statistics for a set of items, without fitting an IRT model. This
#' is a good first step for checking the data and spotting unusual items before fitting a model.
#'
#' The output includes the sample size (\code{N}), number of observed categories (\code{K}),
#' the mean and standard deviation of each item and of the total scores, the correlation between
#' each item and the total score with that item removed (\code{cor_if_rm}),
#' the average and standard deviation of the correlations between items,
#' squared multiple correlations (\code{smc}), coefficient alpha (including its standardized
#' version, and its value if an item were removed; \code{alpha_if_rm}), the response frequencies, and
#' the mean and standard deviation of the total scores for the people who selected each category.
#'
#' Statistics involving the total scores only use people with no missing responses, so that all
#' total scores are comparable. Other statistics (e.g., correlations) use
#' all of the available responses.
#'
#' @param data An object of class \code{data.frame} or \code{matrix}
#'   with the response patterns
#' @param group optional grouping variable, used to compute the
#'   statistics separately for each group
#' @param itemfreq character vector indicating whether to
#'   include item response \code{"proportions"} or \code{"counts"}
#'   for each item. If set to \code{'none'} (default) then this will be omitted
#' @param ts_fun function used to compute the total scores.
#'   Recommended inputs are \code{\link{rowSums}} (default) and
#'   \code{\link{rowMeans}}, though users may define their own as well. The function
#'   must include an argument \code{na.rm}
#' @param use_ts logical; include the statistics that depend on a
#'   meaningful total score?
#' @param ts.tables logical; include the mean and standard deviation of the
#'   total scores for each response category?
#' @return a list containing the summary statistics
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords data
#' @seealso \code{\link{empirical_plot}}
#' @export
#' @examples
#'
#' # dichotomous data example
#' LSAT7full <- expand.table(LSAT7)
#' head(LSAT7full)
#' itemstats(LSAT7full)
#' itemstats(LSAT7full, itemfreq='proportions')
#' itemstats(LSAT7full, itemfreq='counts')
#'
#' # composite score expressed as a mean
#' itemstats(LSAT7full)$overall
#' itemstats(LSAT7full, ts_fun=rowMeans)$overall
#'
#' # behaviour with missing data
#' LSAT7full[1:5,1] <- NA
#' itemstats(LSAT7full)
#'
#' # data with no meaningful total score
#' head(SAT12)
#' itemstats(SAT12, use_ts=FALSE)
#'
#' # extra total scores tables
#' dat <- key2binary(SAT12,
#'                    key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,
#'                            5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#' itemstats(dat, ts.tables=TRUE)
#'
#' # grouping information
#' group <- gl(2, 300, labels=c('G1', 'G2'))
#' itemstats(dat, group=group)
#'
#'
#' #####
#' # polytomous data example
#' itemstats(Science)
#'
#' # polytomous data with missing
#' newScience <- Science
#' newScience[1:5,1] <- NA
#' itemstats(newScience)
#'
#' # unequal categories
#' newScience[,1] <- ifelse(Science[,1] == 1, NA, Science[,1])
#' itemstats(newScience)
#'
#' merged <- data.frame(LSAT7full[1:392,], Science)
#' itemstats(merged)
#'
itemstats <- function(data, group = NULL,
                      ts_fun = rowSums,
                      use_ts=TRUE,
                      itemfreq="none",
                      ts.tables=FALSE){
    data <- as.matrix(numeric_responses(data))
    if(!is.null(group) && !is.factor(group)) group <- factor(group)
    if(!is.null(group) && !is.null(group)){
        groups <- levels(group)
        out <- lapply(groups, function(g){
            itemstats(data=data[group == g, , drop=FALSE], group=NULL,
                      ts_fun=ts_fun, use_ts=use_ts, itemfreq=itemfreq,
                      ts.tables=ts.tables)
        })
        names(out) <- groups
        return(out)
    }
    odata <- data
    all_NA <- apply(is.na(data), 2, all)
    removed <- colnames(data)[all_NA]
    data <- data[ ,!all_NA, drop=FALSE]
    TS <- ts_fun(data, na.rm = TRUE)
    TS_miss <- ts_fun(data, na.rm=FALSE)
    rs <- suppressWarnings(try(cor(data, use = "pairwise.complete.obs"),
                               silent = TRUE))
    if(is(rs, 'try-error')) rs <- NaN
    if(use_ts){
        itemcor_drop <- apply(data, 2, function(x, drop){
            tsx <- if(drop) TS-x else TS
            ret <- suppressWarnings(cor(x, tsx, use = 'pairwise.complete.obs'))
            ret
        }, drop=TRUE)
        # itemcor <- apply(data, 2, function(x, drop){
        #     tsx <- if(drop) TS-x else TS
        #     suppressWarnings(cor(x, tsx, use = 'pairwise.complete.obs'))
        # }, drop=FALSE)
        itemalpha <- sapply(1:ncol(data), function(x){
            tmpdat <- na.omit(data[,-x, drop=FALSE])
            CA(tmpdat)
        })
        no.omit_data <- na.omit(data)
        smc <- sapply(1:ncol(data), function(x){
            tmpdat <- no.omit_data[,-x, drop=FALSE]
            mod <- lm(no.omit_data[,x] ~ ., as.data.frame(tmpdat))
            summary(mod)$r.squared
        })
        overall <- data.frame(N.complete=sum(!is.na(TS_miss)), N=nrow(data),
                              mean.total=mean(TS_miss, na.rm=TRUE),
                              sd.total=sd(TS_miss, na.rm=TRUE),
                              std.alpha = NA,
                              alpha = CA(na.omit(data)),
                              SEM.alpha = NA,
                              mean.r=mean(rs[lower.tri(rs)]),
                              sd.r=sd(rs[lower.tri(rs)]))
        overall$SEM.alpha <- with(overall, sd.total * sqrt(1-alpha))
        overall$std.alpha <- CA(scale(na.omit(data)))
        rownames(overall) <- ""
        df <- data.frame(N=apply(data, 2, function(x) sum(!is.na(x))),
                         K=apply(data, 2, \(x) length(unique(na.omit(x)))),
                         mean=colMeans(data, na.rm = TRUE),
                         sd=apply(data, 2, sd, na.rm = TRUE),
                         cor_if_rm=itemcor_drop,
                         smc=smc,
                         alpha_if_rm=itemalpha)
    } else {
        overall <- data.frame(N.complete=sum(!is.na(TS_miss)), N=nrow(data))
        df <- data.frame(N=apply(data, 2, function(x) sum(!is.na(x))),
                         K=apply(data, 2, \(x) length(unique(na.omit(x)))),
                         mean=colMeans(data, na.rm = TRUE),
                         sd=apply(data, 2, sd, na.rm = TRUE))
    }

    if(overall$N == overall$N.complete) overall$N.complete <- NULL

    ret <- list(overall=as.mirt_df(overall),
                itemstats=as.mirt_df(df))
    if(itemfreq == "proportions" || itemfreq == 'counts'){
        useNA <- ifelse(any(is.na(data)), 'always', 'ifany')
        props <- lapply(seq_len(ncol(data)), function(i){
            x <- data[ ,i]
            out <- table(x, useNA=useNA)
            if(itemfreq == 'proportions')
                out <- prop.table(out)
            if(useNA == 'always' && out[length(out)] == 0)
                out[length(out)] <- NA
            out
        })
        vals <- sort(unique(as.numeric(data)), na.last=TRUE)
        proportions <- matrix(NA, ncol(data), length(vals))
        colnames(proportions) <- vals
        rownames(proportions) <- colnames(data)
        for(i in 1:ncol(data)){
            pick <- names(props[[i]])
            proportions[i,colnames(proportions) %in% pick] <- props[[i]]
        }
        ret[[itemfreq]] <- as.mirt_df(as.data.frame(proportions))
    }
    if(ts.tables){
        ret$total.score_frequency <- as.data.frame(t(as.matrix(table(TS_miss))))
        rownames(ret$total.score_frequency) <- "Freq"
        # one column per category used by any of the items
        vals <- sort(unique(as.vector(data)))
        by_category <- function(fun) t(apply(data, 2, function(x)
            tapply(TS_miss, factor(x, levels=vals), fun, na.rm=TRUE)))
        ret$total.score_means <- by_category(mean)
        ret$total.score_sds <- by_category(sd)
    }
    if(length(removed)){
        tmp <- data.frame(matrix(NA, nrow=ncol(odata), ncol=ncol(ret$itemstats)))
        rownames(tmp) <- colnames(odata)
        colnames(tmp) <- colnames(ret$itemstats)
        tmp[,"N"] <- 0
        tmp[rownames(ret$itemstats), ] <- ret$itemstats
        ret$itemstats <- tmp

        if(itemfreq != 'none'){
            tmp <- data.frame(matrix(NA, nrow=ncol(odata), ncol=ncol(ret[[itemfreq]])))
            rownames(tmp) <- colnames(odata)
            colnames(tmp) <- colnames(ret[[itemfreq]])
            tmp[rownames(ret[[itemfreq]]), ] <- ret[[itemfreq]]
            ret[[itemfreq]] <- tmp
        }
    }

    ret
}

