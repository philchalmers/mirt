# case weights to use when tabulating observed responses for the fit statistics, or NULL
# when the responses are unweighted. As in estimation, survey.weights are treated as
# frequencies. Weights that are all 0 or 1 (e.g., technical = list(zeroExtreme = TRUE)) only
# drop patterns from the estimation and do not change the observed tables
fit_weights <- function(obj, g = 1L){
    sw <- obj@Data$sw
    w <- if(length(sw) >= g) sw[[g]] else NULL
    if(is.null(w) || all(w %in% c(0, 1))) return(NULL)
    stopifnot("survey.weights do not match the number of rows in the data" =
                  length(w) == nrow(obj@Data$data))
    w
}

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
    w <- unlist(obj@Data$sw)
    if(length(w) && any(abs(w - round(w)) > 1e-8))
        message(fun, '() treats the survey.weights as frequency weights. If they are sampling ',
                'weights the\nstatistics will be too large on average, and the p-values too small')
    invisible(NULL)
}
