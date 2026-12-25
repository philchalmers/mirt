# names of the options accepted by the technical = list() input
technical_args <- function()
    c('MAXQUAD', 'NCYCLES', 'BURNIN', 'SEMCYCLES', 'set.seed', 'SEtol', 'symmetric',
      'gain', 'warn', 'message', 'customK', 'customPriorFun', 'customTheta', 'MHcand',
      'parallel', 'NULL.MODEL', 'theta_lim', 'RANDSTART', 'MHDRAWS', 'removeEmptyRows',
      'internal_constraints', 'SEM_window', 'delta', 'MHRM_SE_draws', 'Etable', 'infoAsVcov',
      'PLCI', 'plausible.draws', 'storeEtable', 'keep_vcov_PD', 'Norder', 'MCEM_draws',
      "zeroExtreme", 'mins', 'info_if_converged', 'logLik_if_converged', 'omp', 'nconstrain',
      'standardize_ref', "storeEMhistory", 'fixedEtable', 'fixedTheta', "IGNOREWARNINGS",
      "QMC.type", 'PIRT', 'AQ_type', 'AQ_tol', 'AQ_maxit', 'AQ_prune',
      'AQ_freeze', 'AQ_refresh')

# names that the estimation functions accept through '...'
estimation_args <- function(){
    ret <- c(names(formals(ESTIMATION)), names(formals(makeopts)),
             'theta_lim', 'structure', 'PrepList', 'Return_PrepList', 'Return_EMargs',
             'ignore_invariance_warn')
    unique(ret[ret != '...'])
}

# which names in '...' are not used by the estimation functions? Unique partial names are
# matched by R, so they count as known
unknown_dots <- function(nms){
    nms <- unique(nms[!is.na(nms) & nzchar(nms)])
    nms[is.na(pmatch(nms, estimation_args(), duplicates.ok=TRUE))]
}

# drop the elements of a list(...) that the estimation functions do not use
known_dots <- function(dots) dots[!(names(dots) %in% unknown_dots(names(dots)))]

# warn about inputs in '...' that would otherwise be silently ignored
check_dots <- function(nms, fun, technical = list()){
    if(isFALSE(technical$warn)) return(invisible(NULL))
    unknown <- unknown_dots(nms)
    if(!length(unknown)) return(invisible(NULL))
    internal <- c('hasCustomGroup', 'BFACTOR', 'mixed.design', 'latent.regression', 'item.Q',
                  'structure', 'PrepList', 'Return_PrepList', 'Return_EMargs',
                  'ignore_invariance_warn')
    candidates <- setdiff(c(names(formals(get(fun, envir=environment(ESTIMATION)))),
                            estimation_args()), c(internal, '...'))
    hints <- vapply(unknown, function(nm){
        if(nm %in% technical_args())
            return(sprintf("'%s' (pass via technical = list(%s = ...))", nm, nm))
        dist <- drop(utils::adist(nm, candidates, ignore.case=TRUE))
        if(min(dist) <= min(2, nchar(nm) / 3))
            return(sprintf("'%s' (did you mean '%s'?)", nm, candidates[which.min(dist)]))
        sprintf("'%s'", nm)
    }, character(1L))
    warning('The following arguments are not used by ', fun, '() and were ignored: ',
            paste0(hints, collapse=', '), call.=FALSE)
    invisible(NULL)
}
