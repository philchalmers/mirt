# Steps used by ESTIMATION() to check the inputs and organize the data and model

est_check_inputs <- function(data, model, itemtype, constrain, parprior, customItems,
                             customItemsData, customGroup, invariance, GenRandomPars, large){
    if(is.null(nrow(data)))
        stop('data argument is required', call.=FALSE)
    if(!is(model, 'numeric') && !is(model, 'mirt.model') && !is(model, 'character'))
        stop('model argument (numeric, character, or from mirt.model() function) is required',
             call.=FALSE)
    if(!is.null(itemtype))
        stopifnot(is(itemtype, 'character'))
    if(!is.null(constrain))
        stopifnot(is(constrain, 'list'))
    if(!is.null(parprior))
        stopifnot(is(parprior, 'list'))
    if(!is.null(customItems))
        stopifnot(is(customItems, 'list'))
    if(!is.null(customItemsData))
        stopifnot(is(customItemsData, 'list') || length(customItemsData) == ncol(data))
    if(!is.null(customGroup))
        stopifnot(is(customGroup, 'GroupPars') || is.list(customGroup))
    stopifnot(is(invariance, 'character'))
    stopifnot(is(GenRandomPars, 'logical'))
    stopifnot(is(large, 'logical') || is(large, 'list') || is(large, 'character'))
    invisible(NULL)
}

# mirt(..., large = 'return'): the table of response patterns, without fitting a model
est_large_return <- function(data, group, survey.weights, technical){
    Data <- list()
    data <- as.matrix(data)
    if(is.numeric(data))
        data <- matrix(as.integer(data), nrow(data), dimnames=list(rownames(data), colnames(data)))
    rownames(data) <- 1L:nrow(data)
    if(is.null(colnames(data)))
        colnames(data) <- paste0('Item.', 1L:ncol(data))
    Data$data <- data
    Data$group <- factor(group)
    Data$groupNames <- levels(Data$group)
    Data$ngroups <- length(Data$groupNames)
    Data$nitems <- ncol(data)
    K <- apply(Data$data, 2L, function(x) length(unique(na.omit(x))))
    if(!is.null(technical$customK)) K <- technical$customK
    itemloc <- c(1L, cumsum(K) + 1L)
    Names <- NULL
    for(i in 1L:length(K))
        Names <- c(Names, paste("Item.",i,"_",1L:K[i],sep=""))
    PrepListFull <- list(K=K, itemloc=itemloc,
                         Names=Names, itemnames=colnames(Data$data))
    est_response_patterns(FALSE, Data=Data, PrepListFull=PrepListFull,
                          survey.weights=survey.weights, dentype='default')
}

# opts from makeopts(), adjusted for the itemtypes; TOL is the value supplied by the user
est_options <- function(opts, control, itemtype, large, TOL){
    if(any(itemtype %in% continuous_itemtypes())){
        if(!(opts$method %in% c('EM', 'MHRM', 'MIXED')))
            stop('Continuous itemtypes (e.g., \'crm\') are currently only supported with method = \'EM\' or \'MHRM\'',
                 call.=FALSE)
        if(opts$dentype != 'Gaussian')
            stop('Continuous itemtypes (e.g., \'crm\') currently require a Gaussian latent density',
                 call.=FALSE)
        if(opts$SE && opts$method == 'EM' &&
           !(opts$SE.type %in% c('Oakes', 'Richardson', 'forward', 'central')))
            stop(paste0('SE.type = \'', opts$SE.type, '\' is not supported for continuous ',
                        'itemtypes. Use SE.type = \'Oakes\' (default) or a numerical method'),
                 call.=FALSE)
        if(is.list(large) || isTRUE(large))
            stop('large input not supported for continuous itemtypes', call.=FALSE)
        opts$calcNull <- FALSE
    }
    if(is.null(TOL) && any(itemtype %in% c(count_itemtypes(), continuous_itemtypes())) &&
       opts$method %in% c('EM', 'QMCEM'))
        opts$TOL <- 1e-5
    if(opts$Moptim == 'NR'){
        if(is.null(control$tol)) control$tol <- opts$TOL/1000
        if(is.null(control$maxit)) control$maxit <- 50L
    }
    if(opts$Moptim == 'nlminb')
        if(is.null(control$rel.tol)) control$rel.tol <- opts$TOL/100
    list(opts=opts, control=control)
}

# latent densities that are defined internally as custom groups
est_custom_density <- function(opts, customGroup, itemtype, model, structure){
    if(opts$dentype == "discrete" && is.null(customGroup)){
        den <- Theta_discrete_den
        par <- if(!is.null(structure)){
            if(is.null(opts$technical$customTheta))
                stop('customTheta must be defined when using structure input', call.=FALSE)
            opts$structure <- if(is.matrix(structure)) structure
                else model.matrix(structure, as.data.frame(opts$technical$customTheta))
            tmpnfact <- ncol(opts$technical$customTheta)
            numeric(ncol(opts$structure))
        } else if(is.null(opts$technical$customTheta)){
            tmpnfact <- model
            numeric(model-1L)
        } else {
            tmpnfact <- ncol(opts$technical$customTheta)
            numeric(nrow(opts$technical$customTheta) - 1L)
        }
        if(length(par)){
            names(par) <- paste0('c', 1:length(par))
            est <- rep(TRUE, length(par))
        } else {
            par <- c(c = 0)
            est <- FALSE
        }
        customGroup <- createGroup(par=par, est=est, den=den, nfact=tmpnfact,
                                   gen=function(object) rnorm(length(object@par), 0, 1/2))
        customGroup@itemclass <- -1L
        rm(tmpnfact)
    }
    if(any(itemtype == 'ULL')){
        opts$dentype <- 'custom'
        den <- unipolar_den
        # the limits are for log(theta), which is normally distributed
        opts$theta_lim <- exp(opts$theta_lim)
        par <- c(meanlog=0, sdlog=1)
        est <- c(FALSE, FALSE)
        customGroup <- createGroup(par=par, est=est, den=den, nfact=1L,
                                   gen=function(object) rnorm(length(object@par), 0, 1/2))
    }
    list(opts=opts, customGroup=customGroup)
}

# survey: list with elements weights, type, strata, and clusters. Also removes the rows where
# the group is missing
est_survey <- function(data, group, survey, latent.regression, opts){
    if(!is.null(survey$strata) || !is.null(survey$clusters)){
        check_survey_design(survey$strata, survey$clusters, N=nrow(data), method=opts$method,
                            frequency=!is.null(survey$weights) &&
                                !identical(survey$type, 'sampling'))
        # without weights every case represents the same number of people
        if(is.null(survey$weights)) survey$weights <- rep(1, nrow(data))
        survey$type <- 'sampling'
    }
    if(!is.null(survey$weights)){
        stopifnot(opts$method %in% c('EM', 'QMCEM', 'MCEM', 'AQEM'))
        stopifnot(length(survey$weights) == nrow(data))
    }
    if(any(is.na(group))){
        if(opts$message)
            message('NA values in group removed, along with associated rows in data')
        keep_grp <- !is.na(group)
        data <- data[keep_grp, , drop=FALSE]
        group <- group[keep_grp]
        if(!is.null(survey$weights))
            survey$weights <- survey$weights[keep_grp]
        survey$strata <- survey$strata[keep_grp]
        survey$clusters <- survey$clusters[keep_grp]
        if(!is.null(latent.regression))
            latent.regression$df <- latent.regression$df[keep_grp, , drop=FALSE]
    }
    if(!is.null(survey$weights)){
        stopifnot("survey.weights must be non-negative with a positive sum" =
                      all(survey$weights >= 0) && sum(survey$weights) > 0)
        survey$type <- match.arg(survey$type, c('frequency', 'sampling'))
        if(survey$type == 'sampling' && opts$SE){
            # the robust covariance uses the Oakes information as the bread
            if(opts$SE.type %in% c('Oakes', 'sandwich')) opts$SE.type <- 'Oakes'
            else if(opts$warn)
                warning('SE.type = \'', opts$SE.type, '\' does not account for sampling weights. Use ',
                        'SE.type = \'Oakes\' or \'sandwich\' for robust standard errors', call.=FALSE)
        }
        # frequency weights are counts, so the log-likelihood and SEs depend on their scale
        if(survey$type == 'frequency' && opts$message && abs(sum(survey$weights) - length(survey$weights)) >
           sqrt(.Machine$double.eps) * length(survey$weights))
            message("survey.weights sum to ", format(sum(survey$weights), digits=6),
                    " rather than the number of cases (", length(survey$weights), "). They are\n",
                    "treated as frequency weights, so the log-likelihood and standard errors\n",
                    "reflect a sample size of sum(survey.weights). See survey.weights.type for\n",
                    "sampling weights")
    }
    list(data=data, group=group, survey=survey, latent.regression=latent.regression, opts=opts)
}

est_null_itemtype <- function(itemtype){
    if(is.null(itemtype)) return(NULL)
    itemtype[itemtype == 'grsm'] <- 'graded'
    itemtype[itemtype == 'rsm'] <- 'gpcm'
    itemtype[itemtype == '3PL' | itemtype == '3PLu' | itemtype == '4PL'] <- '2PL'
    itemtype[itemtype == '3PLNRM' | itemtype == '3PLuNRM' | itemtype == '4PLNRM'] <- '2PLNRM'
    itemtype[itemtype %in% c('spline', 'monospline')] <- '2PL'
    itemtype
}

est_data_matrix <- function(data){
    data <- as.matrix(data)
    if(!all(apply(data, 2L, class) %in% c('integer', 'numeric')))
        stop('Input data must be integer or numeric values only', call.=FALSE)
    if(is.null(colnames(data)))
        colnames(data) <- paste0('Item.', 1L:ncol(data))
    data
}

# Data list used throughout the estimation functions, and the inputs that change with it
# (rows without any responses are removed, and the key is recoded with the data)
est_data <- function(data, group, itemtype, itemtypefull, key, items, shared, survey,
                     latent.regression, mixed.design, opts, large){
    Data <- list()
    # continuous responses are held separately; their columns become 0 (observed) or NA
    tmp <- crm_split_data(data, itemtype)
    data <- tmp$data
    contdata <- tmp$contdata
    if(is.numeric(data))
        data <- matrix(as.integer(data), nrow(data),
                       dimnames=list(rownames(data), colnames(data)))
    rownames(data) <- 1L:nrow(data)
    if(nrow(data) > 1L && is.null(opts$technical$customK)){
        if(!is.null(key)){
            key <- sapply(1L:length(key), function(ind, data, key){
                if(is.na(key[ind])) return(NA)
                s <- sort(unique(data[,ind]))
                se <- min(s, na.rm = TRUE):(length(s) + min(s) - 1L)
                ret <- se[s == key[ind]]
                if(!length(ret)) ret <- NA
                ret
            }, data=data, key=key)
        }
        # binomial trials items keep their raw success counts
        isbtm <- rep_len(if(is.null(itemtype)) '' else itemtype, ncol(data)) %in%
            raw_count_itemtypes()
        if(any(!isbtm))
            data[ , !isbtm] <- remap.distance(data[ , !isbtm, drop=FALSE], message = opts$verbose)
    }
    Data$rowID <- 1L:nrow(data)
    Data$completely_missing <- which(rowSums(is.na(data)) == ncol(data))
    if(length(Data$completely_missing)){
        if(opts$warn)
            warning('data contains response patterns with only NAs', call.=FALSE)
        pick <- rowSums(is.na(data)) != ncol(data)
        Data$rowID <- unname(which(pick))
        data <- subset(data, pick)
        if(!is.null(contdata)) contdata <- contdata[pick, , drop=FALSE]
        group <- subset(group, pick)
        if(!is.null(survey$weights))
            survey$weights <- survey$weights[pick]
        survey$strata <- survey$strata[pick]
        survey$clusters <- survey$clusters[pick]
        if(!is.null(latent.regression) && nrow(latent.regression$df) == length(pick))
            latent.regression$df <- latent.regression$df[pick, , drop=FALSE]
        if(!is.null(mixed.design) && !is.null(attr(mixed.design, 'covdata')) &&
           nrow(attr(mixed.design, 'covdata')) == length(pick))
            attr(mixed.design, 'covdata') <- attr(mixed.design, 'covdata')[pick, , drop=FALSE]
    }
    # inverse binomial counts above the item's cap are censored at the cap
    data <- ibm_cap_data(data, itemtype, items)
    Data$data <- data
    Data$contdata <- contdata

    Data$grsm.block <- rep_len(if(is.null(shared$grsm.block)) 1L else shared$grsm.block, ncol(data))
    Data$rsm.block <- rep_len(if(is.null(shared$rsm.block)) 1L else shared$rsm.block, ncol(data))
    Data$group <- factor(group)
    Data$groupNames <- levels(Data$group)
    if(any(grepl('-', Data$groupNames)))
        stop('Group names cannot contain a dash (-) character', call.=FALSE)
    Data$ngroups <- if(!is.null(opts$ngroups)) opts$ngroups else length(Data$groupNames)
    if(!is.null(itemtypefull))
        if(Data$ngroups != nrow(itemtypefull))
            stop("number of groups does not match number of rows in itemtype", call.=FALSE)
    Data$nitems <- ncol(Data$data)
    Data$N <- nrow(Data$data)
    Data$mins <- suppressWarnings(apply(data, 2L, min, na.rm=TRUE))
    Data$mins[!is.finite(Data$mins)] <- 0L
    # binomial trials items always start at 0 successes
    Data$mins[rep_len(if(is.null(itemtype)) '' else itemtype, ncol(data)) %in%
                  raw_count_itemtypes()] <- 0L
    if(!is.null(opts$technical$mins)) Data$mins <- opts$technical$mins
    if(opts$zeroExtreme && !is.list(large)){
        n_is_na <- rowSums(is.na(Data$data))
        sums <- colSums(t(Data$data) - Data$mins, na.rm=TRUE)
        maxs <- apply(Data$data, 2L, function(x) length(unique(na.omit(x)))) - 1L
        if(is.null(survey$weights)) survey$weights <- rep(1, nrow(Data$data))
        survey$weights[sums == 0L | (sums + n_is_na) == sum(maxs)] <- 0
    }
    # the scale of sampling weights is arbitrary, so sum to the number of cases
    Data$sampling_weights <- !is.null(survey$weights) && survey$type == 'sampling'
    if(Data$sampling_weights)
        survey$weights <- survey$weights / mean(survey$weights)
    Data$survey_design <- survey_design(survey$strata, survey$clusters, N=nrow(Data$data),
                                        message=opts$message && !opts$NULL.MODEL)
    list(Data=Data, group=group, key=key, survey=survey, latent.regression=latent.regression,
         mixed.design=mixed.design)
}

# item and group parameter objects for every group, numbered consecutively
est_PrepList <- function(Data, opts, itemtype, itemtypefull, shared, parprior, key, mixed.design,
                         customItems, customItemsData, customGroup, spline_args,
                         PrepList_input = NULL, return_first = FALSE){
    prep <- function(itemtype, group)
        PrepData(data=Data$data, model=Data$model, itemtype=itemtype, guess=shared$guess,
                 upper=shared$upper, parprior=parprior, verbose=opts$verbose,
                 technical=opts$technical, parnumber=1L, BFACTOR=opts$dentype == 'bfactor',
                 grsm.block=Data$grsm.block, rsm.block=Data$rsm.block,
                 mixed.design=mixed.design, customItems=customItems,
                 customItemsData=customItemsData,
                 customGroup=customGroup[[1L]], spline_args=spline_args,
                 monopoly.k=shared$monopoly.k, fulldata=NULL, key=key, opts=opts,
                 gpcm_mats=shared$gpcm_mats, internal_constraints=opts$internal_constraints,
                 dcIRT_nphi=opts$dcIRT_nphi, dentype=opts$dentype, item.Q=opts$item.Q,
                 groupName=Data$groupNames[group])
    PrepList <- vector('list', Data$ngroups)
    names(PrepList) <- Data$groupNames
    if(!is.null(customGroup)){
        if(Data$ngroups == 1L) customGroup <- list(customGroup)
        else if(Data$ngroups != length(customGroup) && length(customGroup) == 1L)
            customGroup <- rep(list(customGroup), Data$ngroups)
    }
    if(!is.null(mixed.design)){
        if(mixed.design$from == 'mirt' && opts$SE &&
           !(opts$SE.type  %in% c('Oakes', 'complete')))
                stop('SE.type with itemdesign argument currently only supports \'Oakes\' or \'complete\'')
    }
    multiple_models <- length(unique(Data$model$x[,'OptionalGroups'])) > 1
    if(!is.null(PrepList_input)){
        PrepListFull <- PrepList[[1L]] <- PrepList_input
    } else {
        PrepListFull <- PrepList[[1L]] <- prep(itemtype, 1L)
        if(multiple_models)
            for(g in 2:Data$ngroups)
                PrepList[[g]] <- prep(itemtype, g)
        if(return_first) return(list(PrepListFull=PrepListFull))
        if(!is.null(itemtypefull))
            for(g in 2L:nrow(itemtypefull))
                PrepList[[g]] <- prep(itemtypefull[g,], g)
    }
    if(!is.null(opts$structure)){
        PrepList[[1L]]$pars[[Data$nitems+1L]]@structure <- opts$structure
        PrepList[[1L]]$pars[[Data$nitems+1L]]@parnames <-
            names(PrepList[[1L]]$pars[[Data$nitems+1L]]@est) <- colnames(opts$structure)
        PrepList[[1L]]$pars[[Data$nitems+1L]]@itemclass <- -999L
    }
    parnumber <- max(PrepList[[1L]]$pars[[Data$nitems+1L]]@parnum) + 1L
    attr(PrepListFull$pars, 'nclasspars') <- attr(PrepList[[1L]]$pars, 'nclasspars') <-
        matrix(sapply(PrepListFull$pars, function(y) length(y@parnum)), nrow=1L)
    for(g in seq_len(Data$ngroups)){
        if(g != 1L){
            if(is.null(itemtypefull) && !multiple_models)
                PrepList[[g]] <- list(pars=PrepList[[1L]]$pars,
                                      constrain=PrepList[[1L]]$constrain)
            else attr(PrepList[[g]]$pars, 'nclasspars') <-
                    sapply(PrepList[[g]]$pars, function(y) length(y@parnum))
            if(length(PrepList[[g]]$constrain))
                PrepList[[g]]$constrain <- lapply(PrepList[[g]]$constrain,
                                                  function(x, parnumber) x + parnumber - 1L,
                                                  parnumber=parnumber)
            for(i in 1L:length(PrepList[[g]]$pars)){
                PrepList[[g]]$pars[[i]]@parnum <- parnumber:(parnumber +
                                                length(PrepList[[g]]$pars[[i]]@parnum) - 1L)
                parnumber <- max(PrepList[[g]]$pars[[i]]@parnum) + 1L
            }
            if(!is.null(customGroup)){
                customGroup[[g]]@parnum <- PrepList[[g]]$pars[[Data$nitems + 1L]]@parnum
                PrepList[[g]]$pars[[Data$nitems + 1L]] <- customGroup[[g]]
            }
        }
    }
    list(PrepList=PrepList, PrepListFull=PrepListFull, customGroup=customGroup,
         parnumber=parnumber)
}

# number the random effects, and set up the latent regression parameters
est_regression <- function(PrepList, PrepListFull, Data, opts, mixed.design, latent.regression,
                           survey.weights, parnumber){
    if(length(mixed.design$random) > 0L){
        for(i in seq_len(length(mixed.design$random))){
            mixed.design$random[[i]]@parnum <- parnumber:(parnumber - 1L +
                                                              length(mixed.design$random[[i]]@par))
            parnumber <- max(mixed.design$random[[i]]@parnum) + 1L
        }
    }
    if(!is.null(latent.regression)){
        if(length(PrepListFull$prodlist))
            stop('Polynomial combinations currently not supported when latent regression effects are used',
                 call.=FALSE)
        if(opts$SE && !(opts$method %in% c('MHRM', 'MIXED', 'SEM')) &&
           !(opts$SE.type %in% c('Oakes', 'Richardson', 'forward', 'central')))
            stop(paste0('SE.type = \'', opts$SE.type, '\' is not supported for latent regression ',
                        'models. Use SE.type = \'Oakes\' (default) or a numerical method ',
                        '(\'Richardson\', \'forward\', \'central\')'), call.=FALSE)
        lrPars <- make.lrdesign(df=latent.regression$df, formula=latent.regression$formula,
                                factorNames=PrepListFull$factorNames, EM=latent.regression$EM,
                                TOL=opts$TOL, survey.weights=survey.weights)
        lrPars@parnum <- parnumber:(parnumber - 1L + length(lrPars@par))
        parnumber <- max(lrPars@parnum) + 1L
        if(opts$dentype == 'discrete'){
            tmp <- opts$technical$customTheta
            if(is.null(tmp)) tmp <- diag(PrepListFull$nfact)
            lrPars@est[] <- lr_discrete_est(lrPars, Theta=tmp)
            if(lr_is_classes(tmp)) # the regression has its own intercepts
                PrepList$all$pars[[Data$nitems + 1L]]@est[] <- FALSE
        }
    } else lrPars <- list()
    if(length(latent.regression$lr.random) > 0L){
        for(i in seq_len(length(latent.regression$lr.random))){
            latent.regression$lr.random[[i]]@parnum <- parnumber:(parnumber - 1L +
                                                              length(latent.regression$lr.random[[i]]@par))
            parnumber <- max(latent.regression$lr.random[[i]]@parnum) + 1L
        }
    }
    list(PrepList=PrepList, mixed.design=mixed.design, latent.regression=latent.regression,
         lrPars=lrPars)
}

# large: TRUE to keep one row per person instead of combining identical response patterns
est_response_patterns <- function(large, Data, PrepListFull, survey.weights, dentype){
    fun <- if(isTRUE(large)) maketabDataLarge else maketabData
    fun(tmpdata=Data$data, group=Data$group,
        groupNames=if(dentype != 'mixture') Data$groupNames else 'full',
        nitem=Data$nitems, K=PrepListFull$K, itemloc=PrepListFull$itemloc,
        Names=PrepListFull$Names, itemnames=PrepListFull$itemnames,
        survey.weights=survey.weights)
}

# add the response patterns and their frequencies to Data
est_tabdata <- function(Data, large, PrepListFull, survey.weights, dentype){
    # rows are never collapsed into response patterns when continuous items are present
    if(!is.list(large))
        large <- est_response_patterns(isTRUE(large) || !is.null(Data$contdata), Data=Data,
                                       PrepListFull=PrepListFull, survey.weights=survey.weights,
                                       dentype=dentype)
    Data$tabdatalong <- large$tabdata
    Data$tabdata <- large$tabdata2
    Data$sw <- vector('list', Data$ngroups)
    for(g in seq_len(Data$ngroups)){
        if(dentype == 'mixture'){
            Data$fulldata[[g]] <- PrepListFull$fulldata
            Data$Freq[[g]] <- large$Freq[[1L]]
            Data$sw[[g]] <- if(!is.null(survey.weights)) as.numeric(survey.weights)
                else rep(1, nrow(Data$fulldata[[g]]))
        } else {
            pick_g <- Data$group == Data$groupNames[g]
            Data$fulldata[[g]] <- PrepListFull$fulldata[pick_g, , drop=FALSE]
            Data$Freq[[g]] <- large$Freq[[g]]
            Data$sw[[g]] <- if(!is.null(survey.weights)) as.numeric(survey.weights[pick_g])
                else rep(1, sum(pick_g))
        }
    }
    Data
}
