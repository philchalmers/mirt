# input checks for the strata and clusters
check_survey_design <- function(strata, clusters, N, method, frequency){
    for(x in list(strata, clusters))
        if(!is.null(x) && (length(x) != N || anyNA(x)))
            stop('survey.strata and survey.clusters must have one non-missing value for each row in ',
                 'the data', call.=FALSE)
    if(!(method %in% c('EM', 'QMCEM', 'MCEM', 'AQEM')))
        stop('survey.strata and survey.clusters are only supported for EM estimation', call.=FALSE)
    if(frequency)
        stop('survey.strata and survey.clusters require survey.weights.type = \'sampling\'',
             call.=FALSE)
    invisible(NULL)
}

# Internal representation of the design, or NULL when persons were sampled independently.
# 'psu' has the primary sampling unit of each person, and 'stratum' the stratum of each unit.
# Clusters are nested within strata, so labels may be reused in different strata
survey_design <- function(strata, clusters, N, message = FALSE){
    if(is.null(strata) && is.null(clusters)) return(NULL)
    strata <- if(is.null(strata)) rep(1L, N) else as.integer(factor(strata))
    clusters <- if(is.null(clusters)) seq_len(N) else as.integer(factor(clusters))
    psu <- as.integer(factor(paste(strata, clusters)))
    stratum <- strata[match(seq_len(max(psu)), psu)]
    if(length(stratum) < 2L)
        stop('survey.clusters must contain at least two clusters', call.=FALSE)
    single <- sum(table(stratum) == 1L)
    if(message && single > 0L)
        message(single, if(single > 1L) ' strata have' else ' stratum has', ' only one cluster (or ',
                'person). Their contribution to the variance is based\non the deviation from the ',
                'mean of all clusters')
    list(psu=psu, stratum=stratum)
}

# Convert the weighted contributions of the persons (rows of x) to centred totals of the primary
# sampling units, scaled such that crossprod() of the result is the with-replacement
# ('ultimate cluster') estimate of the covariance of colSums(x)
design_totals <- function(x, design){
    if(is.null(design)) return(x)
    total <- rowsum(x, design$psu, reorder=TRUE)
    n <- tabulate(design$stratum)[design$stratum]
    centre <- rowsum(total, design$stratum, reorder=TRUE)[as.character(design$stratum), , drop=FALSE] / n
    if(any(n == 1L))
        centre[n == 1L, ] <- rep(colMeans(total), each=sum(n == 1L))
    ret <- (total - centre) * ifelse(n == 1L, 1, sqrt(n / pmax(n - 1L, 1L)))
    dimnames(ret) <- NULL
    ret
}

# Information criteria. With sampling weights the number of parameters is replaced by
# the effective number tr(A^-1 B), as in the design-based AIC of Lumley and Scott (2015), and the
# sample size by the effective sample size
information_criteria <- function(mod, info = sampling_info(mod), message = TRUE){
    if(!isTRUE(mod@Data$sampling_weights))
        return(mod@Fit[c('AIC', 'SABIC', 'HQ', 'BIC')])
    w <- unlist(mod@Data$sw)
    deff <- design_effect(w)
    npars <- extract.mirt(mod, 'nestpars')
    if(is.null(info)){
        if(message)
            message('The information criteria could not be fully adjusted for the sampling weights,\n',
                    'so the design effect of the weights was used instead. Fitting the model with\n',
                    'SE = TRUE may avoid this')
        p <- npars * deff
    } else {
        # parameters without case-wise scores (e.g., empirical histograms) use the design effect
        p <- sum(info$bread * crossprod(info$scores)) + max(npars - ncol(info$scores), 0) * deff
    }
    n <- nrow(mod@Data$data) / deff
    dev <- -2 * mod@Fit$logLik
    list(AIC=dev + 2*p, SABIC=dev + p*log((n + 2)/24), HQ=dev + 2*p*log(log(n)), BIC=dev + p*log(n))
}

# AIC and BIC lines for print(). These are omitted when they would require new computations
print_information_criteria <- function(x){
    if(isTRUE(x@Data$sampling_weights) && is.null(x@Internals$sampling_info)){
        cat('AIC and BIC: see anova() (adjusted for the sampling weights)\n')
        return(invisible(NULL))
    }
    IC <- information_criteria(x)
    cat("AIC = ", IC$AIC, "\n", sep='')
    cat("BIC = ", IC$BIC, "; SABIC = ", IC$SABIC, "\n", sep='')
}
