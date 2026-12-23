# case weights to use when tabulating observed responses for the fit statistics, or NULL
# when the responses are unweighted. As in estimation, survey.weights are treated as
# frequencies. Sampling weights are rescaled to sum to the effective sample size,
# sum(w)^2 / sum(w^2), which divides the statistics by the design effect. Weights that are all 0 or 1 (e.g., technical = list(zeroExtreme = TRUE)) only
# drop patterns from the estimation and do not change the observed tables
fit_weights <- function(obj, g = 1L){
    sw <- obj@Data$sw
    w <- if(length(sw) >= g) sw[[g]] else NULL
    if(is.null(w) || all(w %in% c(0, 1))) return(NULL)
    stopifnot("survey.weights do not match the number of rows in the data" =
                  length(w) == nrow(obj@Data$data))
    if(isTRUE(obj@Data$sampling_weights)) w <- w / design_effect(w)
    w
}

# Kish's design effect for weights on their current scale
design_effect <- function(w) sum(w^2) / sum(w)

# two-way (weighted) frequency table that omits missing values
weighted_table <- function(x, y, w = NULL){
    if(is.null(w)) return(table(x, y, useNA = 'no'))
    pick <- !is.na(x) & !is.na(y)
    ret <- stats::xtabs(w[pick] ~ x[pick] + y[pick])
    dn <- dimnames(ret)
    ret <- matrix(as.vector(ret), nrow(ret), ncol(ret))
    dimnames(ret) <- unname(dn)
    as.table(ret)
}

# non-integer weights cannot be frequencies, so the reference distributions are approximate
message_fit_weights <- function(obj, fun){
    if(!is.null(obj@Data$survey_design))
        message(fun, '() is adjusted for the sampling weights, but not for survey.strata and ',
                'survey.clusters')
    if(isTRUE(obj@Data$sampling_weights)) return(invisible(NULL))
    w <- unlist(obj@Data$sw)
    if(length(w) && any(abs(w - round(w)) > 1e-8))
        message(fun, '() treats the survey.weights as frequency weights. If they are sampling ',
                'weights the\nstatistics will be too large on average, and the p-values too small; see ',
                'survey.weights.type in mirt()')
    invisible(NULL)
}
