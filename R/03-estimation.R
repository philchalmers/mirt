ESTIMATION <- function(data, model, group, itemtype = NULL, guess = NULL, upper = NULL,
                       invariance = '', pars = NULL, constrain = NULL, key = NULL,
                       parprior = NULL, mixed.design = NULL, customItems = NULL,
                       customItemsData = NULL, customGroup = NULL,
                       GenRandomPars = FALSE, large = FALSE,
                       survey.weights = NULL, latent.regression = NULL,
                       gpcm_mats=NULL, spline_args=list(), monopoly.k=NULL,
                       grsm.block = NULL, rsm.block = NULL,
                       item_args=list(), control = list(),
                       survey.weights.type = 'frequency', survey.strata = NULL,
                       survey.clusters = NULL, ...)
{
    start.time <- proc.time()[3L]
    old_seed <- get0('.Random.seed', envir=globalenv(), inherits=FALSE)
    dots <- list(...)
    if(!is.null(itemtype))
        itemtype <- ifelse(itemtype == 'grsm', 'grsmIRT', itemtype)
    if(!is.null(pars))
        if(is(pars, 'data.frame'))
            itemtype <- attr(pars, 'itemtype')
    if(missing(data)) missingMsg('data')
    if(length(unique(colnames(data))) != ncol(data))
        stop('items must have unique names in data input', call.=FALSE)
    if(missing(model)) missingMsg('model')
    if(missing(group)) missingMsg('group')
    if(!(is.factor(group) || is.character(group)) || length(group) != nrow(data))
        stop('group input provided is not valid', call.=FALSE)
    if(is.character(large) && large == 'return'){
        Data <- opts <- list()
        opts$zeroExtreme <- FALSE
        opts$dentype <- 'default'
        if(!is.null(dots$technical$zeroExtreme)) opts$zeroExtreme <- dots$technical$zeroExtreme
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
        tmp <- list(...)
        if(!is.null(tmp$technical$customK)) K <- tmp$technical$customK
        itemloc <- c(1L, cumsum(K) + 1L)
        Names <- NULL
        for(i in 1L:length(K))
            Names <- c(Names, paste("Item.",i,"_",1L:K[i],sep=""))
        PrepListFull <- list(K=K, itemloc=itemloc,
                             Names=Names, itemnames=colnames(Data$data))
    } else {
        if(missing(data) || is.null(nrow(data)))
            stop('data argument is required', call.=FALSE)
        if(missing(model) || !is(model, 'numeric') && !is(model, 'mirt.model') &&
           !is(model, 'character'))
            stop('model argument (numeric, character, or from mirt.model() function) is required',
                 call.=FALSE)
        if(!(is.factor(group) || is.character(group)) || length(group) != nrow(data))
            stop('group input provided is not valid', call.=FALSE)
        if(is.matrix(itemtype)){
            itemtypefull <- itemtype
            itemtype <- itemtypefull[1L,]
        } else itemtypefull <- NULL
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
        opts <- makeopts(GenRandomPars=GenRandomPars,
                         hasCustomGroup=!is.null(customGroup), ...)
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
        if(is.null(dots$TOL) && any(itemtype %in% c(count_itemtypes(), continuous_itemtypes())) &&
           opts$method %in% c('EM', 'QMCEM'))
            opts$TOL <- 1e-5
        if(opts$Moptim == 'NR'){
            if(is.null(control$tol)) control$tol <- opts$TOL/1000
            if(is.null(control$maxit)) control$maxit <- 50L
        }
        if(opts$Moptim == 'nlminb')
            if(is.null(control$rel.tol)) control$rel.tol <- opts$TOL/100

        if(opts$dentype == "discrete" && is.null(customGroup)){
            den <- Theta_discrete_den
            par <- if(!is.null(dots$structure)){
                if(is.null(opts$technical$customTheta))
                    stop('customTheta must be defined when using structure input', call.=FALSE)
                opts$structure <- if(is.matrix(dots$structure)) dots$structure
                    else model.matrix(dots$structure, as.data.frame(opts$technical$customTheta))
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
        if(!is.null(survey.strata) || !is.null(survey.clusters)){
            check_survey_design(survey.strata, survey.clusters, N=nrow(data), method=opts$method,
                                frequency=!is.null(survey.weights) &&
                                    !identical(survey.weights.type, 'sampling'))
            # without weights every case represents the same number of people
            if(is.null(survey.weights)) survey.weights <- rep(1, nrow(data))
            survey.weights.type <- 'sampling'
        }
        if(!is.null(survey.weights)){
            stopifnot(opts$method %in% c('EM', 'QMCEM', 'MCEM', 'AQEM'))
            stopifnot(length(survey.weights) == nrow(data))
        }
        if(any(is.na(group))){
            if(opts$message)
                message('NA values in group removed, along with associated rows in data')
            keep_grp <- !is.na(group)
            data <- data[keep_grp, , drop=FALSE]
            group <- group[keep_grp]
            if(!is.null(survey.weights))
                survey.weights <- survey.weights[keep_grp]
            survey.strata <- survey.strata[keep_grp]
            survey.clusters <- survey.clusters[keep_grp]
            if(!is.null(latent.regression))
                latent.regression$df <- latent.regression$df[keep_grp, , drop=FALSE]
        }
        if(!is.null(survey.weights)){
            stopifnot("survey.weights must be non-negative with a positive sum" =
                          all(survey.weights >= 0) && sum(survey.weights) > 0)
            survey.weights.type <- match.arg(survey.weights.type, c('frequency', 'sampling'))
            if(survey.weights.type == 'sampling' && opts$SE){
                # the robust covariance uses the Oakes information as the bread
                if(opts$SE.type %in% c('Oakes', 'sandwich')) opts$SE.type <- 'Oakes'
                else if(opts$warn)
                    warning('SE.type = \'', opts$SE.type, '\' does not account for sampling weights. Use ',
                            'SE.type = \'Oakes\' or \'sandwich\' for robust standard errors', call.=FALSE)
            }
            # frequency weights are counts, so the log-likelihood and SEs depend on their scale
            if(survey.weights.type == 'frequency' && opts$message && abs(sum(survey.weights) - length(survey.weights)) >
               sqrt(.Machine$double.eps) * length(survey.weights))
                message("survey.weights sum to ", format(sum(survey.weights), digits=6),
                        " rather than the number of cases (", length(survey.weights), "). They are\n",
                        "treated as frequency weights, so the log-likelihood and standard errors\n",
                        "reflect a sample size of sum(survey.weights). See survey.weights.type for\n",
                        "sampling weights")
        }
        if(!is.null(customItems) || any(itemtype %in% Experimental_itemtypes()))
            opts$calcNull <- FALSE
        opts$times <- list(start.time=start.time)
        # makeopts() may set an internal seed for stochastic estimation; restore the
        # caller's RNG state on exit so that their random number stream is unaffected
        if(isTRUE(opts$internal_seed))
            on.exit(restore_rng_state(old_seed), add=TRUE)
        #change itemtypes if NULL.MODEL
        if(opts$NULL.MODEL){
            constrain <- NULL
            if(!is.null(itemtype)){
                itemtype[itemtype == 'grsm'] <- 'graded'
                itemtype[itemtype == 'rsm'] <- 'gpcm'
                itemtype[itemtype == '3PL' | itemtype == '3PLu' | itemtype == '4PL'] <- '2PL'
                itemtype[itemtype == '3PLNRM' | itemtype == '3PLuNRM' | itemtype == '4PLNRM'] <- '2PLNRM'
                itemtype[itemtype %in% c('spline', 'monospline')] <- '2PL'
            }
        }
        if(!is.null(itemtype)){
            if(any(itemtype %in% c('spline', 'monospline', 'btmspline')) && !(opts$method %in% c('EM', 'QMCEM', 'MCEM')))
                stop('spline, monospline, and btmspline itemtypes only supported for EM algorithm', call.=FALSE)
        }
        if(length(group) != nrow(data))
            stop('length of group not equal to number of rows in data.', call.=FALSE)
        if(any(is.na(group)))
            stop('Unknown group memberships cannot be estimated. Please remove the NA values in group
                    and the associated rows in the data input.', call.=FALSE)

        #####
        ### uncomment when building html examples
        # opts$verbose <- FALSE
        ####
        opts$times$start.time.Data <- proc.time()[3L]
        Data <- list()
        data <- as.matrix(data)
        if(!all(apply(data, 2L, class) %in% c('integer', 'numeric')))
            stop('Input data must be integer or numeric values only', call.=FALSE)
        if(is.null(colnames(data)))
            colnames(data) <- paste0('Item.', 1L:ncol(data))
        split_args <- split_item_args(item_args, itemnames=colnames(data),
                                      old=list(guess=guess, upper=upper, gpcm_mats=gpcm_mats,
                                               grsm.block=grsm.block, rsm.block=rsm.block,
                                               monopoly.k=monopoly.k), message=opts$message)
        guess <- split_args$shared$guess
        upper <- split_args$shared$upper
        gpcm_mats <- split_args$shared$gpcm_mats
        grsm.block <- split_args$shared$grsm.block
        rsm.block <- split_args$shared$rsm.block
        monopoly.k <- split_args$shared$monopoly.k
        opts$item_args <- item_args <- split_args$items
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
            if(!is.null(survey.weights))
                survey.weights <- survey.weights[pick]
            survey.strata <- survey.strata[pick]
            survey.clusters <- survey.clusters[pick]
            if(!is.null(latent.regression) && nrow(latent.regression$df) == length(pick))
                latent.regression$df <- latent.regression$df[pick, , drop=FALSE]
            if(!is.null(mixed.design) && !is.null(attr(mixed.design, 'covdata')) &&
               nrow(attr(mixed.design, 'covdata')) == length(pick))
                attr(mixed.design, 'covdata') <- attr(mixed.design, 'covdata')[pick, , drop=FALSE]
        }
        # inverse binomial counts above the item's cap are censored at the cap
        data <- ibm_cap_data(data, itemtype, item_args)
        Data$data <- data
        Data$contdata <- contdata

        Data$grsm.block <- rep_len(if(is.null(grsm.block)) 1L else grsm.block, ncol(data))
        Data$rsm.block <- rep_len(if(is.null(rsm.block)) 1L else rsm.block, ncol(data))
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
            if(is.null(survey.weights)) survey.weights <- rep(1, nrow(Data$data))
            survey.weights[sums == 0L | (sums + n_is_na) == sum(maxs)] <- 0
        }
        # the scale of sampling weights is arbitrary, so sum to the number of cases
        Data$sampling_weights <- !is.null(survey.weights) && survey.weights.type == 'sampling'
        if(Data$sampling_weights)
            survey.weights <- survey.weights / mean(survey.weights)
        Data$survey_design <- survey_design(survey.strata, survey.clusters, N=nrow(Data$data),
                                            message=opts$message && !opts$NULL.MODEL)
        if(is.character(model)){
            tmp <- any(sapply(colnames(data), grepl, x=model))
            model <- mirt.model(model, itemnames = if(tmp) colnames(data) else NULL)
        }
        oldmodel <- model
        PrepList <- vector('list', Data$ngroups)
        tmp <- 1L:Data$ngroups
        if(opts$dentype == "mixture")
            Data$groupNames <- paste0("MIXTURE_", seq_len(Data$ngroups))
        names(PrepList) <- Data$groupNames
        model <- buildModelSyntax(model, J=Data$nitems, groupNames=Data$groupNames,
                                  itemtype=itemtype)
        Data$model <- model
        if(!is.null(customGroup)){
            if(Data$ngroups == 1L) customGroup <- list(customGroup)
            else {
                if(Data$ngroups != length(customGroup) && length(customGroup) == 1L){
                    tmplst <- vector('list', Data$ngroups)
                    for(g in seq_len(Data$ngroups))
                        tmplst[[g]] <- customGroup
                    customGroup <- tmplst
                    rm(tmplst)
                }
            }
        }
        if(!is.null(mixed.design)){
            if(mixed.design$from == 'mirt' && opts$SE &&
               !(opts$SE.type  %in% c('Oakes', 'complete')))
                    stop('SE.type with itemdesign argument currently only supports \'Oakes\' or \'complete\'')
        }
        if(!is.null(dots$PrepList)) {
            PrepListFull <- PrepList[[1L]] <- dots$PrepList
        } else {
            PrepListFull <- PrepList[[1L]] <-
                PrepData(data=Data$data, model=Data$model, itemtype=itemtype, guess=guess,
                         upper=upper, parprior=parprior, verbose=opts$verbose,
                         technical=opts$technical, parnumber=1L, BFACTOR=opts$dentype == 'bfactor',
                         grsm.block=Data$grsm.block, rsm.block=Data$rsm.block,
                         mixed.design=mixed.design, customItems=customItems,
                         customItemsData=customItemsData,
                         customGroup=customGroup[[1L]], spline_args=spline_args, monopoly.k=monopoly.k,
                         fulldata=opts$PrepList[[1L]]$fulldata, key=key, opts=opts,
                         gpcm_mats=gpcm_mats, internal_constraints=opts$internal_constraints,
                         dcIRT_nphi=opts$dcIRT_nphi, dentype=opts$dentype, item.Q=opts$item.Q,
                         groupName=Data$groupNames[1])
            if(length(unique(Data$model$x[,'OptionalGroups'])) > 1){
                for(g in 2:Data$ngroups)
                    PrepList[[g]] <-
                        PrepData(data=Data$data, model=Data$model, itemtype=itemtype, guess=guess,
                                 upper=upper, parprior=parprior, verbose=opts$verbose,
                                 technical=opts$technical, parnumber=1L, BFACTOR=opts$dentype == 'bfactor',
                                 grsm.block=Data$grsm.block, rsm.block=Data$rsm.block,
                                 mixed.design=mixed.design, customItems=customItems,
                                 customItemsData=customItemsData,
                                 customGroup=customGroup[[1L]], spline_args=spline_args, monopoly.k=monopoly.k,
                                 fulldata=opts$PrepList[[1L]]$fulldata, key=key, opts=opts,
                                 gpcm_mats=gpcm_mats, internal_constraints=opts$internal_constraints,
                                 dcIRT_nphi=opts$dcIRT_nphi, dentype=opts$dentype, item.Q=opts$item.Q,
                                 groupName=Data$groupNames[g])

            }
            if(!is.null(dots$Return_PrepList)) return(PrepListFull)
            if(!is.null(itemtypefull)){
                for(g in 2L:nrow(itemtypefull)){
                    PrepList[[g]] <-
                        PrepData(data=Data$data, model=Data$model, itemtype=itemtypefull[g,], guess=guess,
                                 upper=upper, parprior=parprior, verbose=opts$verbose,
                                 technical=opts$technical, parnumber=1L, BFACTOR=opts$dentype == 'bfactor',
                                 grsm.block=Data$grsm.block, rsm.block=Data$rsm.block,
                                 mixed.design=mixed.design, customItems=customItems,
                                 customItemsData=customItemsData,
                                 customGroup=customGroup[[1L]], spline_args=spline_args, monopoly.k=monopoly.k,
                                 fulldata=opts$PrepList[[1L]]$fulldata, key=key, opts=opts,
                                 gpcm_mats=gpcm_mats, internal_constraints=opts$internal_constraints,
                                 dcIRT_nphi=opts$dcIRT_nphi, dentype=opts$dentype, item.Q=opts$item.Q,
                                 groupName=Data$groupNames[g])
                }
            }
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
                if(is.null(itemtypefull) && length(unique(Data$model$x[,'OptionalGroups'])) == 1)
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
                    PrepList$all$pars[[ncol(data) + 1L]]@est[] <- FALSE
            }
        } else lrPars <- list()
        if(length(latent.regression$lr.random) > 0L){
            for(i in seq_len(length(latent.regression$lr.random))){
                latent.regression$lr.random[[i]]@parnum <- parnumber:(parnumber - 1L +
                                                                  length(latent.regression$lr.random[[i]]@par))
                parnumber <- max(latent.regression$lr.random[[i]]@parnum) + 1L
            }
        }
    }
    if(!is.null(opts$PrepList)){
        PrepList <- opts$PrepList
    } else {
        if(!is.list(large)){
            tmpdata <- Data$data
            # rows are never collapsed into response patterns when continuous items are present
            tmptabdata <- if((is.logical(large) && large) || !is.null(Data$contdata)){
                maketabDataLarge(tmpdata=tmpdata, group=Data$group,
                                 groupNames=if(opts$dentype != 'mixture') Data$groupNames else 'full',
                                 nitem=Data$nitems, K=PrepListFull$K, itemloc=PrepListFull$itemloc,
                                 Names=PrepListFull$Names, itemnames=PrepListFull$itemnames,
                                 survey.weights=survey.weights)
            } else {
                maketabData(tmpdata=tmpdata, group=Data$group,
                            groupNames=if(opts$dentype != 'mixture') Data$groupNames else 'full',
                            nitem=Data$nitems, K=PrepListFull$K, itemloc=PrepListFull$itemloc,
                            Names=PrepListFull$Names, itemnames=PrepListFull$itemnames,
                            survey.weights=survey.weights)
            }
            if(is.character(large) && large == 'return'){
                return(tmptabdata)
            } else large <- tmptabdata
            rm(tmpdata, tmptabdata)
        }
        Data$tabdatalong <- large$tabdata
        Data$tabdata <- large$tabdata2
        Data$sw <- vector('list', Data$ngroups)
        for(g in seq_len(Data$ngroups)){
            if(opts$dentype == 'mixture'){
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
    }
    if(!is.null(Data$contdata)){
        for(g in seq_len(Data$ngroups))
            PrepList[[g]]$pars <- crm_load_data(PrepList[[g]]$pars, contdata=Data$contdata,
                                                item_args=opts$item_args)
    }
    if(opts$returnPrepList) return(PrepList)
    if(opts$dentype == 'bfactor'){
        # Louis' method needs the posterior of all factors jointly, which the dimension reduction
        # does not provide; Oakes' method gives the same observed information
        if(opts$SE.type == 'Louis') opts$SE.type <- 'Oakes'
        if(opts$SE.type == 'sandwich.Louis') opts$SE.type <- 'sandwich'
        #better start values
        if((PrepList[[1L]]$nfact - attr(model, 'nspec')) == 1L){
            nfact <- PrepListFull$nfact
            for(g in seq_len(Data$ngroups)){
                for(i in seq_len(Data$nitems)){
                    tmp <- PrepList[[g]]$pars[[i]]@par[1L:nfact]
                    tmp2 <- tmp[1L]
                    tmp[PrepList[[g]]$pars[[i]]@est[1L:nfact]] <-
                        tmp[PrepList[[g]]$pars[[i]]@est[1L:nfact]]/2
                    tmp[1L] <- tmp2
                    PrepList[[g]]$pars[[i]]@par[1L:nfact] <- tmp
                }
            }
        }
    }
    PrepList <- UpdateParameters(PrepList, model, groupNames=Data$groupNames)
    hyper <- init_hyper(model, PrepList, groupNames=Data$groupNames)
    hyper_check_method(hyper, method=opts$method, dentype=opts$dentype)
    if(GenRandomPars){
        for(g in seq_len(Data$ngroups))
            for(i in seq_len(length(PrepList[[g]]$pars)))
                PrepList[[g]]$pars[[i]] <- GenRandomPars(PrepList[[g]]$pars[[i]])

    }
    if(opts$dentype == "discrete"){
        PrepList[[1L]]$exploratory <- FALSE
        if(is.null(opts$technical$customTheta))
            opts$technical$customTheta <- diag(PrepList[[1L]]$nfact)
    }
    RETURNVALUES <- FALSE
    SUPPLIED_STARTS <- FALSE
    if(!is.null(pars)){
        if(is(pars, 'data.frame')){
            SUPPLIED_STARTS <- TRUE
            tmp <- split_hyper_values(mirt_values_compat(pars), hyper)
            pars <- tmp$pars; hyper <- tmp$hyper
            PrepList <- UpdatePrepList(PrepList, pars, random=mixed.design$random,
                                       clist=constrain, nclist=opts$technical$nconstrain,
                                       itemtype=itemtype, lrPars=lrPars, lr.random=latent.regression$lr.random, MG = TRUE)
            constrain <- c(constrain, rebuild_clist(pars$parnum, pars$const))
            opts$technical$nconstrain <- c(opts$technical$nconstrain,
                                           rebuild_clist(pars$parnum, pars$nconst))
            mixed.design$random <- attr(PrepList, 'random')
            latent.regression$lr.random <- attr(PrepList, 'lr.random')
            if(any(pars$class == 'lrPars')) lrPars <- update.lrPars(pars, lrPars)
            attr(PrepList, 'random') <- NULL
            attr(PrepList, 'lr.random') <- NULL
        }
        if(!is.null(attr(pars, 'values')) || (is.character(pars)))
            RETURNVALUES <- TRUE
    }
    PrepList <- apply_hyper_PrepList(hyper, PrepList)
    pars <- vector('list', Data$ngroups)
    for(g in seq_len(Data$ngroups))
        pars[[g]] <- PrepList[[g]]$pars
    nitems <- Data$nitems
    Data$K <- PrepList[[1L]]$K
    nfact <- PrepList[[1L]]$pars[[nitems+1L]]@nfact
    if(nfact != 1L && any(c('Rasch') %in% itemtype ) && PrepList[[1L]]$exploratory)
       stop('Rasch itemtype is for confirmatory models only.', call.=FALSE)
    if(nfact != 1L && any(c('rpcm') %in% itemtype ) && PrepList[[1L]]$exploratory)
       stop('rpcm itemtype is for confirmatory models only.', call.=FALSE)
    nLambdas <- PrepList[[1L]]$pars[[1L]]@nfact
    if(is.null(constrain)) constrain <- list()
    nspec <- ifelse(!is.null(attr(model, 'nspec')), attr(model, 'nspec'), 1L)
    unknown <- setdiff(invariance, c('', 'free_mean', 'free_means', 'free_all_means',
                                     'free_var', 'free_vars', 'free_variance', 'free_variances',
                                     'free_all_vars', 'slopes', 'intercepts', 'covariances',
                                     colnames(Data$data)))
    if(length(unknown) && opts$warn)
        warning('The following invariance inputs were not recognized and have no effect: ',
                paste0(unknown, collapse=', '), call.=FALSE)
    #default MG uses configural model (independent groups but each identified)
    if(any(c('free_means', 'free_all_means') %in% invariance)){
        #Free factor means (means 0 for ref)
        pick <- ifelse('free_all_means' %in% invariance, 1, 2)
        for(g in pick:Data$ngroups)
                pars[[g]][[nitems + 1L]]@est[1L:nfact] <- TRUE
    }
    dummymat <- matrix(FALSE, pars[[1L]][[nitems + 1L]]@nfact, pars[[1L]][[nitems + 1L]]@nfact)
    if(any(c('free_means', 'free_all_means') %in% invariance) && !SUPPLIED_STARTS){ #Free means (data-based starts, unless supplied)
        if(all(sapply(PrepList[[1]]$pars, function(x) class(x)) %in%
               c(ordinal_itemtypes(), 'GroupPars'))){
            TS <- rowMeans(Data$data, na.rm=TRUE)
            gmus <- tapply(TS, Data$group, mean, na.rm=TRUE)
            gsd <- sd(TS[Data$group == Data$groupNames[1L]], na.rm=TRUE)
            gmuscaled <- (gmus - gmus[Data$groupNames[1L]]) / gsd
            if(all(is.finite(gmuscaled))){
                for(i in 1L:Data$ngroups){
                    tmp <- pars[[i]][[Data$nitems+1L]]
                    tmp@par[tmp@est & grepl('MEAN_', names(tmp@est))] <- gmuscaled[i]
                    pars[[i]][[Data$nitems+1L]] <- tmp
                }
            }
        }
    }
    if(any(c('free_var', 'free_vars', 'free_all_vars') %in% invariance)){
        #Free factor vars (vars 1 for ref)
        diag(dummymat) <- TRUE
        pick <- ifelse('free_all_vars' %in% invariance, 1, 2)
        tmp <- dummymat[lower.tri(dummymat, TRUE)]
        if(opts$dentype %in% c('Davidian', 'EHW')){
            for(g in pick:Data$ngroups)
                pars[[g]][[nitems + 1L]]@est[2L] <- TRUE
        } else {
            for(g in pick:Data$ngroups){
                est <- pars[[g]][[nitems + 1L]]@est
                nf <- pars[[g]][[nitems + 1L]]@nfact
                pick_vars <- nf + seq_along(tmp)
                est[pick_vars] <- est[pick_vars] | tmp
                pars[[g]][[nitems + 1L]]@est <- est
                names(pars[[g]][[nitems + 1L]]@est) <- names(pars[[g]][[nitems + 1L]]@par)
                pars[[g]][[nitems + 1L]]@parnames <- names(pars[[g]][[nitems + 1L]]@est)
            }
        }
    }
    if(opts$dentype == 'Davidian' && !SUPPLIED_STARTS && !GenRandomPars){
        # Start from a small skewed perturbation in direction of the total scores
        for(g in seq_len(Data$ngroups)){
            gp <- pars[[g]][[nitems + 1L]]
            pick <- which(grepl('PHI_', names(gp@par)) & gp@est)
            if(!length(pick)) next
            ts <- rowSums(Data$data[Data$group == Data$groupNames[g], , drop=FALSE], na.rm=TRUE)
            sgn <- if(isTRUE(mean((ts - mean(ts))^3) < 0)) -1 else 1
            if(length(pick) == 1L){
                gp@par[pick] <- sgn * (pi/2 - .2)
            } else {
                gp@par[pick[1L]] <- pi/2 - .2
                gp@par[pick[2L]] <- -sgn * pi/4
            }
            pars[[g]][[nitems + 1L]] <- gp
        }
    }
    if(opts$dentype == 'mixture' && !SUPPLIED_STARTS){
        tmp <- length(pars[[1L]][[nitems + 1L]]@par)
        pars[[1L]][[nitems + 1L]]@est[tmp] <- FALSE
        for(g in 1L:Data$ngroups)
            pars[[g]][[nitems + 1L]]@par[tmp] <- g - 1
        names(PrepList) <- Data$groupNames
    }
    constrain <- UpdateConstrain(pars=pars, constrain=constrain, invariance=invariance, nfact=Data$nfact,
                                 nLambdas=nLambdas, J=nitems, ngroups=Data$ngroups, PrepList=PrepList,
                                 method=opts$method, itemnames=PrepList[[1L]]$itemnames, model=model,
                                 groupNames=Data$groupNames, mixed.design=mixed.design)
    hyper_check_constrain(hyper, pars=pars, constrain=c(constrain, opts$technical$nconstrain))
    pars <- resetPriorConstrain(pars=pars, constrain=constrain,
                                nconstrain=opts$technical$nconstrain)
    if(RETURNVALUES){
        for(g in seq_len(Data$ngroups))
            PrepList[[g]]$pars <- pars[[g]]
        ret <- ReturnPars(PrepList, PrepList[[1L]]$itemnames, lr.random=latent.regression$lr.random,
                          random=mixed.design$random, lrPars=lrPars, clist=constrain,
                          nclist=opts$technical$nconstrain, itemtype=itemtype, MG = TRUE)
        return(add_hyper_values(ret, hyper, groupNames=Data$groupNames,
                                itemnames=PrepList[[1L]]$itemnames))
    }
    startlongpars <- c()
    if(opts$NULL.MODEL){
        constrain <- list()
        for(g in seq_len(length(pars))){
            for(i in seq_len(nitems)){
                pars[[g]][[i]] <- set_null_model(pars[[g]][[i]])
            }
        }
    }
    rr <- 0L
    for(g in seq_len(Data$ngroups)){
        if(g > 1L && opts$dentype == 'mixture') break
        r <- Data$Freq[[g]]
        rr <- rr + r
    }
    df <- if(opts$dentype == 'mixture') prod(PrepList[[1L]]$K) - 1
        else Data$ngroups * (prod(PrepList[[1L]]$K) - 1)
    if(df > 1e10) df <- 1e10
    nestpars <- nconstr <- 0L
    for(g in seq_len(Data$ngroups))
        for(i in seq_len(nitems+1L))
            nestpars <- nestpars + sum(pars[[g]][[i]]@est)
    if(!is.null(mixed.design$random)){
        for(i in seq_len(length(mixed.design$random)))
            nestpars <- nestpars + sum(mixed.design$random[[i]]@est)
    }
    if(length(lrPars))
        nestpars <- nestpars + sum(lrPars@est)
    if(!is.null(hyper))
        nestpars <- nestpars + sum(hyper$pars$est)
    if(!is.null(dots$structure)) nestpars <- nestpars - 1L
    if(!is.null(opts$technical$nconstrain))
        constrain <- c(constrain, opts$technical$nconstrain)
    if(length(constrain) > 0L)
        for(i in seq_len(length(constrain)))
            nconstr <- nconstr + length(constrain[[i]]) - 1L
    if(Data$ngroups > 1L && !length(constrain)){
        if(opts$warn && any(invariance %in% c('free_means', 'free_var')) && is.null(opts$technical$PIRT))
            warning('Multiple-group model may not be identified without providing anchor items',
                    call.=FALSE)
        for(j in seq_len(Data$ngroups)){
            if(opts$dentype == 'mixture') break
            tmp <- apply(subset(Data$data, Data$group == Data$groupNames[j]), 2L,
                         function(x) length(unique(na.omit(x)))) == Data$K |
                sapply(PrepList[[j]]$pars[seq_len(Data$nitems)], is, 'btm') |
                sapply(PrepList[[j]]$pars[seq_len(Data$nitems)], is, 'btmspline') |
                sapply(PrepList[[j]]$pars[seq_len(Data$nitems)], is, 'countIRT')
            for(i in which(!tmp)){
                if(any(PrepList[[j]]$pars[[i]]@est) && !isTRUE(opts$technical$IGNOREWARNINGS))
                    stop(paste0('Multiple Group model will not be identified without ',
                                'proper constraints (groups contain missing data patterns ',
                                'where item responses have been completely omitted or, alternatively, ',
                                'the number of categories within each group is not equal to the ',
                                'total number of categories)'),
                         call. = FALSE)
            }
        }
    }
    nmissingtabdata <- sum(is.na(rowSums(Data$tabdata)))
    nestpars <- nestpars - nconstr
    if(opts$dentype == 'EH') nestpars <- nestpars + (opts$quadpts - 1L) * Data$ngroups
    else if(opts$dentype == 'EHW') nestpars <- nestpars + (opts$quadpts - 3L) * Data$ngroups
    if(df <= nestpars && is.null(opts$technical$PIRT) && is.null(Data$contdata))
        stop('Too few degrees of freedom. There are only ', df, ' degrees of freedom but ',
             nestpars, ' parameters were freely estimated.', call.=FALSE)
    df <- df - nestpars
    if(!is.null(customItems)){
        for(g in seq_len(Data$ngroups))
            PrepList[[g]]$exploratory <- FALSE
    }
    G2group <- numeric(Data$ngroups)
    DERIV <- vector('list', Data$ngroups)
    for(g in seq_len(Data$ngroups)){
        DERIV[[g]] <- vector('list', Data$nitems)
        for(i in seq_len(Data$nitems))
            DERIV[[g]][[i]] <- selectMethod(Deriv, c(class(pars[[g]][[i]]), 'matrix'))
    }
    Ls <- makeLmats(pars, constrain, random = mixed.design$random,
                    lr.random=latent.regression$lr.random, lrPars=lrPars,
                    nconstrain=opts$technical$nconstrain)
    CUSTOM.IND <- which(sapply(pars[[1L]], class) %in% Use_R_ProbTrace())
    SLOW.IND <- which(sapply(pars[[1L]], class) %in% Use_R_Deriv())
    if(pars[[1]][[length(pars[[1L]])]]@itemclass %in% c(-1L, -999L))
        SLOW.IND <- c(SLOW.IND, length(pars[[1L]]))
    if(opts$dentype != 'Gaussian' && opts$method %in% c('MHRM', 'MIXED', 'SEM'))
        stop('Non-Gaussian densities not currently supported with MHRM algorithm', call.=FALSE)
    #warnings
    wmsg <- 'Lower and upper bound parameters (g and u) should use \'norm\' (i.e., logit) prior'
    for(g in seq_len(length(pars))){
        for(i in seq_len(length(pars[[1L]]))){
            if(is(pars[[g]][[i]], 'dich')){
                pt <- pars[[g]][[i]]@prior.type
                if(!(pt[length(pt)-1L] %in% c(0L, 1L, 4L))) warning(wmsg, call.=FALSE)
                if(!(pt[length(pt)] %in% c(0L, 1L, 4L))) warning(wmsg, call.=FALSE)
                next
            } else if(is(pars[[g]][[i]], 'partcomp')){
                pt <- pars[[g]][[i]]@prior.type
                if(!(pt[length(pt)-1L] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                if(!(pt[length(pt)] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                next
            } else if(is(pars[[g]][[i]], 'nestlogit')){
                pt <- pars[[g]][[i]]@prior.type
                if(!(pt[nfact + 2L] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                if(!(pt[nfact + 3L] %in% c(0L, 1L))) warning(wmsg, call.=FALSE)
                next
            }
        }
    }
    SEMconv <- NA
    Data$wmiss <- if(length(lrPars)) with(Data, 1/rowMeans(!is.na(data)) / nitems)
        else with(Data, 1/rowMeans(!is.na(tabdata)) / nitems)
    opts$times$end.time.Data <- proc.time()[3L]

    #EM estimation
    opts$times$start.time.Estimate <- proc.time()[3L]
    logLik <- G2 <- SElogLik <- NaN
    logPrior <- 0
    Pl <- vector('list', Data$ngroups)
    if(opts$method %in% c('EM', 'BL', 'QMCEM', 'MCEM', 'AQEM')){
        logLik <- G2 <- SElogLik <- 0
        if(opts$method == 'AQEM')
            AQEM_check(opts=opts, lrPars=lrPars, itemtype=PrepList[[1L]]$itemtype,
                       prodlist=PrepList[[1L]]$prodlist)
        if(length(lrPars)){
            # if(opts$SE && !(opts$SE.type %in% c('complete', 'forward', 'central', 'Richardson')))
            #     stop('Information matrix method for latent regression estimates not supported',
            #          call.=FALSE)
            opts$full <- TRUE
        } else opts$full <- FALSE
        temp <- matrix(0L,nrow=nitems,ncol=nspec)
        sitems <- matrix(0L, nrow=sum(PrepList[[1L]]$K), ncol=nspec)
        specific <- NULL
        if(opts$dentype == "discrete"){
            theta <- 0
            Theta <- opts$technical$customTheta
            opts$quadpts <- nrow(Theta)
            if(pars[[1L]][[1L]]@nfact != ncol(Theta))
                stop("mirt.model definition does not have same number of traits/attributes as customTheta input",
                     call.=FALSE)
        } else {
            if(is.null(opts$quadpts)){
                tmp <- if(opts$dentype == 'bfactor') PrepList[[1L]]$nfact - attr(model, 'nspec') + 1L
                    else nfact
                opts$quadpts <- if(opts$method == 'AQEM') select_AQ_quadpts(tmp)
                    else select_quadpts(tmp)
            }
            if(opts$quadpts < 3 && opts$warn && opts$method != 'AQEM')
                warning('Should use more than 2 quadpts', call.=FALSE)
            theta <- 1
            if(!(opts$method %in% c('QMCEM', 'MCEM', 'AQEM')))
                theta <- as.matrix(quad_nodes(opts$theta_lim, opts$quadpts,
                                              pars[[1L]][[nitems + 1L]]))
            if(opts$dentype == 'bfactor'){
                specific <- attr(oldmodel, 'specific')
                specific[is.na(specific)] <- 1L
                for(i in seq_len(nitems)) temp[i, specific[i]] <- 1L
                ind <- 1L
                for(i in seq_len(nitems)){
                    for(j in seq_len(PrepList[[1L]]$K[i])){
                        sitems[ind, ] <- temp[i, ]
                        ind <- ind + 1L
                    }
                }
                nfact2 <- PrepList[[1L]]$nfact - attr(model, 'nspec') + 1L
                Theta <- thetaComb(theta, nfact2)
                Theta <- cbind(Theta[,1L:(nfact2-1L),drop=FALSE],
                               matrix(Theta[,nfact2], nrow=nrow(Theta), ncol=ncol(sitems)))
            } else {
                if(opts$method %in% c('QMCEM', 'MCEM', 'AQEM')){
                    Theta <- NULL
                } else {
                    if(opts$quadpts^nfact <= opts$MAXQUAD){
                        if(is.null(opts$technical$customTheta))
                            Theta <- thetaComb(theta, nfact)
                    } else stop('Greater than ', opts$MAXQUAD, ' quadrature points.', call.=FALSE)
                    if(is.null(is.null(opts$technical$customTheta)) &&
                       opts$message && nfact > 3L && !(opts$odentype %in% c('custom', 'discrete')))
                        message('EM quadrature for high dimensional models are better handled
                                 \twith the \"QMCEM\" or \"MCEM\" method')
                }
            }
            if(!is.null(opts$technical$customTheta)){
                Theta <- opts$technical$customTheta
                if(!is.matrix(Theta)) stop('customTheta input must be a matrix', call.=FALSE)
                opts$quadpts <- nrow(Theta)
            }
            pars <- loadSplinePars(pars, Theta)
        } #end Theta def
        EMargs <- list(pars=pars, constrain=constrain, Ls=Ls, PrepList=PrepList, Data=Data,
                       list = list(NCYCLES=opts$NCYCLES, TOL=opts$TOL, MSTEPTOL=opts$MSTEPTOL,
                                   nfactNames=PrepList[[1L]]$nfactNames, theta=theta,
                                   itemloc=PrepList[[1L]]$itemloc, dentype=opts$dentype,
                                   sitems=sitems, specific=specific, NULL.MODEL=opts$NULL.MODEL,
                                   nfact=nfact, constrain=constrain, verbose=opts$verbose,
                                   SE = opts$SE, SE.type=opts$SE.type, delta=opts$delta, quadpts=opts$quadpts,
                                   accelerate=opts$accelerate, CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                                   customPriorFun=opts$customPriorFun, Moptim=opts$Moptim, warn=opts$warn,
                                   message=opts$message, method=opts$method, full=opts$full,
                                   lrPars=lrPars, SE=opts$SE && opts$SE.type == 'numerical', Etable=opts$Etable,
                                   NULL.MODEL=opts$NULL.MODEL, PLCI=opts$PLCI, Norder=opts$Norder,
                                   keep_vcov_PD=opts$keep_vcov_PD, symmetric=opts$technical$symmetric,
                                   MCEM_draws=opts$MCEM_draws, omp_threads=opts$omp_threads,
                                   QMC.type=opts$QMC.type, AQ_tol=opts$AQ_tol,
                                   AQ_maxit=opts$AQ_maxit, AQ_type=opts$AQ_type,
                                   AQ_prune=opts$AQ_prune, AQ_freeze=opts$AQ_freeze,
                                   AQ_refresh=opts$AQ_refresh, hyper=hyper),
                       Theta=Theta, DERIV=DERIV, solnp_args=opts$solnp_args, control=control,
                       nconstrain=opts$technical$nconstrain, fixedEtable=opts$technical$fixedEtable)
        if(isTRUE(dots$Return_EMargs)) return(EMargs)
        ESTIMATE <- do.call(EM.group, EMargs)
        rm(EMargs)
        if(opts$method == 'MCEM')
            opts$quadpts <- opts$MCEM_draws(ESTIMATE$cycles)
        opts$Moptim <- ESTIMATE$Moptim
        lrPars <- ESTIMATE$lrPars
        hyper <- ESTIMATE$hyper
        startlongpars <- ESTIMATE$longpars
        rlist <- ESTIMATE$rlist
        logPrior <- ESTIMATE$logPrior
        for(g in seq_len(Data$ngroups)){
            if(g > 1L && opts$dentype == 'mixture') break
            Pl[[g]] <- rlist[[g]]$expected
            logPltmp <- logExpected(rlist[[g]])
            if(opts$full){
                rg <- Data$sw[[g]]
                logPltmp <- logPltmp[rg != 0]
                rg <- rg[rg != 0]
                G2group[g] <- NaN
            } else {
                rg <- Data$Freq[[g]]
                logPltmp <- logPltmp[rg != 0]
                rg <- rg[rg != 0]
                Ng <- sum(rg)
                G2group[g] <- 2 * sum(rg * (log(rg/Ng) - logPltmp))
            }
            if(isTRUE(Data$sampling_weights))
                G2group[g] <- G2group[g] / design_effect(Data$sw[[g]])
            G2 <- G2 + G2group[g]
            logLik <- logLik + sum(rg*logPltmp)
        }
    } else if(opts$method %in% c('MHRM', 'SEM')){ #MHRM/SEM/JML estimation
        Theta <- matrix(0, Data$N, nitems)
        if(opts$method == 'SEM') opts$NCYCLES <- NA
        if(!is.null(opts$fixedTheta)){
            Theta <- opts$fixedTheta
            stopifnot("fixedTheta must have the same number of rows as response data" = nrow(Theta) == Data$N)
        }
        ESTIMATE <- MHRM.group(pars=pars, constrain=constrain, Ls=Ls, PrepList=PrepList, Data=Data,
                               list = list(NCYCLES=opts$NCYCLES, BURNIN=opts$BURNIN,
                                           SEMCYCLES=opts$SEMCYCLES, gain=opts$gain,
                                           KDRAWS=opts$KDRAWS, MHDRAWS=opts$MHDRAWS,
                                           TOL=opts$TOL, SE=FALSE, SE.type = 'none',
                                           nfactNames=PrepList[[1L]]$nfactNames,
                                           itemloc=PrepList[[1L]]$itemloc,
                                           nfact=nfact, constrain=constrain, verbose=opts$verbose,
                                           CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                                           startlongpars=startlongpars,
                                           cand.t.var=opts$technical$MHcand, warn=opts$warn,
                                           message=opts$message, expl=PrepList[[1L]]$exploratory,
                                           plausible.draws=opts$plausible.draws,
                                           MSTEPTOL=opts$MSTEPTOL, Moptim=opts$Moptim,
                                           keep_vcov_PD=opts$keep_vcov_PD, fixedTheta=opts$fixedTheta),
                               DERIV=DERIV, solnp_args=opts$solnp_args, control=control)
        if(opts$plausible.draws != 0) return(ESTIMATE)
        if(opts$SE && (ESTIMATE$converge || !opts$info_if_converged)){
            if(opts$verbose)
                catf('\nCalculating information matrix...\n')
            tmp <- MHRM.group(pars=ESTIMATE$pars, constrain=constrain, Ls=Ls, PrepList=PrepList, Data=Data,
                                   list = list(NCYCLES=opts$MHRM_SE_draws, BURNIN=1L,
                                               SEMCYCLES=opts$SEMCYCLES, gain=opts$gain,
                                               KDRAWS=opts$KDRAWS, MHDRAWS=opts$MHDRAWS,
                                               TOL=opts$SEtol, SE=TRUE, SE.type=opts$SE.type,
                                               nfactNames=PrepList[[1L]]$nfactNames,
                                               itemloc=PrepList[[1L]]$itemloc,
                                               nfact=nfact, constrain=constrain, verbose=FALSE,
                                               CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                                               startlongpars=ESTIMATE$longpars, plausible.draws=0L,
                                               cand.t.var=opts$technical$MHcand, warn=opts$warn,
                                               message=opts$message, expl=PrepList[[1L]]$exploratory,
                                               MSTEPTOL=opts$MSTEPTOL, Moptim='NR1',
                                               keep_vcov_PD=opts$keep_vcov_PD, fixedTheta=opts$fixedTheta),
                                   DERIV=DERIV, solnp_args=opts$solnp_args, control=control)
            ESTIMATE$pars <- tmp$pars
            ESTIMATE$info <- tmp$info
            ESTIMATE$fail_invert_info <- tmp$fail_invert_info
            ESTIMATE$time <- c(ESTIMATE$time, SE=sum(tmp$time))
            rm(tmp)
        }
        rlist <- vector('list', Data$ngroups)
        for(g in seq_len(Data$ngroups))
            rlist[[g]]$expected = numeric(1L)
    } else if(opts$method == 'MIXED'){
        if(is.null(opts$technical$RANDSTART)) opts$technical$RANDSTART <- 100L
        if(is.null(opts$technical$BURNIN) && length(mixed.design$random)) opts$BURNIN <- 200L
        Theta <- matrix(0, Data$N, nitems)
        ESTIMATE <- MHRM.group(pars=pars, constrain=constrain, Ls=Ls,
                                    PrepList=PrepList, random=mixed.design$random, Data=Data,
                                    lrPars=lrPars, lr.random=latent.regression$lr.random,
                               list = list(NCYCLES=opts$NCYCLES, BURNIN=opts$BURNIN,
                                           SEMCYCLES=opts$SEMCYCLES, gain=opts$gain,
                                           KDRAWS=opts$KDRAWS, MHDRAWS=opts$MHDRAWS,
                                           TOL=opts$TOL, SE.type = 'none',
                                           nfactNames=PrepList[[1L]]$nfactNames,
                                           itemloc=PrepList[[1L]]$itemloc,
                                           nfact=nfact, constrain=constrain, verbose=opts$verbose,
                                           CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                                           startlongpars=startlongpars, SE=FALSE,
                                           cand.t.var=opts$technical$MHcand, warn=opts$warn,
                                           message=opts$message, expl=FALSE, plausible.draws=0L,
                                           RANDSTART=opts$technical$RANDSTART,
                                           MSTEPTOL=opts$MSTEPTOL, Moptim=opts$Moptim,
                                           keep_vcov_PD=opts$keep_vcov_PD),
                               DERIV=DERIV, solnp_args=opts$solnp_args, control=control)
        if(opts$SE && (ESTIMATE$converge || !opts$info_if_converged)){
            if(opts$verbose)
                catf('\nCalculating information matrix...\n')
            tmp <- MHRM.group(pars=ESTIMATE$pars, constrain=constrain, Ls=Ls,
                              PrepList=PrepList, random=mixed.design$random, Data=Data,
                              lrPars=ESTIMATE$lrPars, lr.random=latent.regression$lr.random,
                              list = list(NCYCLES=opts$MHRM_SE_draws, BURNIN=1L,
                                          SEMCYCLES=opts$SEMCYCLES, gain=opts$gain,
                                          KDRAWS=opts$KDRAWS, MHDRAWS=opts$MHDRAWS,
                                          TOL=opts$SEtol, SE=TRUE, SE.type=opts$SE.type,
                                          nfactNames=PrepList[[1L]]$nfactNames,
                                          itemloc=PrepList[[1L]]$itemloc,
                                          nfact=nfact, constrain=constrain, verbose=FALSE,
                                          CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                                          startlongpars=ESTIMATE$longpars, plausible.draws=0L,
                                          cand.t.var=opts$technical$MHcand, warn=opts$warn,
                                          message=opts$message, expl=FALSE,
                                          RANDSTART=1L,
                                          MSTEPTOL=opts$MSTEPTOL, Moptim='NR1',
                                          keep_vcov_PD=opts$keep_vcov_PD),
                              DERIV=DERIV, solnp_args=opts$solnp_args, control=control)
            ESTIMATE$pars <- tmp$pars
            ESTIMATE$random <- tmp$random
            ESTIMATE$lrPars <- tmp$lrPars
            ESTIMATE$lr.random <- tmp$lr.random
            ESTIMATE$info <- tmp$info
            ESTIMATE$fail_invert_info <- tmp$fail_invert_info
            ESTIMATE$time <- c(ESTIMATE$time, SE=sum(tmp$time))
            rm(tmp)
        }
        rlist <- vector('list', Data$ngroups)
        for(g in seq_len(Data$ngroups))
            rlist[[g]]$expected = numeric(1L)
    }
    for(g in seq_len(length(pars))){
        for(i in seq_len(length(pars[[1L]]))){
            if(is(pars[[g]][[i]], 'dich')){
                tmp <- ESTIMATE$pars[[g]][[i]]@par
                nms <- ESTIMATE$pars[[g]][[i]]@parnames
                if(tmp[nms == 'g'] > tmp[nms == 'u']){
                    if(opts$warn)
                        warning('g parameter greater than u detected. Model did not converge', call.=FALSE)
                    ESTIMATE$converge <- FALSE
                }
            }
        }
    }
    opts$times$end.time.Estimate <- proc.time()[3L]
    if(opts$logLik_if_converged && !ESTIMATE$converge) opts$draws <- 0
    opts$times$start.time.SE <- proc.time()[3L]
    sampling_info <- NULL
    if(!opts$NULL.MODEL && opts$SE){
        tmp <- ESTIMATE
        if(opts$verbose && !(opts$method %in% c('MHRM', 'MIXED', 'SEM')) &&
           !(opts$SE.type %in% c('complete', 'Oakes')))
            catf('\n\nCalculating information matrix...\n')
        if(opts$SE.type %in% c('complete', 'Oakes') && opts$method %in% c('EM', 'QMCEM', 'AQEM')){
            opts$times$start.time.SE <- ESTIMATE$start.time.SE
            info <- -ESTIMATE$hess
            if(!is.null(ESTIMATE$meat)){
                opts$SE.type <- 'sandwich'
                acov <- try(solve(info), silent=TRUE)
                if(!is(acov, 'try-error')){
                    sampling_info <- list(bread=acov, scores=attr(ESTIMATE$meat, 'scores'))
                    robust <- try(solve(acov %*% ESTIMATE$meat %*% acov), silent=TRUE)
                    info[] <- if(is(robust, 'try-error')) NA else (robust + t(robust)) / 2
                }
            }
            ESTIMATE <- loadESTIMATEinfo(info=info, ESTIMATE=ESTIMATE, constrain=constrain,
                                         warn=opts$warn)
        } else if(opts$SE.type == 'SEM' && opts$method == 'EM'){
            collectLL <- as.numeric(ESTIMATE$collectLL)
            collectLL <- exp(c(NA, collectLL) - c(collectLL, NA))
            from <- suppressWarnings(max(which(collectLL <= opts$SEM_from)))
            if(from < 1L) from <- 1L
            to <- min(which(collectLL >= opts$SEM_to))
            dontrun <- FALSE
            if(from == to){
                if(opts$warn)
                    warning('SEM window is too small to compute information matrix.
                            Consider changing the starting values', call.=FALSE)
                dontrun <- TRUE
            }
            lengthsplit <- do.call(c, lapply(strsplit(names(ESTIMATE$correction), 'COV_'), length))
            lengthsplit <- lengthsplit + do.call(c, lapply(strsplit(names(ESTIMATE$correction), 'MEAN_'), length))
            is.latent <- lengthsplit > 2L
            if(!dontrun){
                if(ESTIMATE$cycles <= 10L)
                    if(opts$warn)
                        warning('Very few EM cycles performed. Consider decreasing TOL further to
                            increase EM iteration count or starting farther away from ML estimates by
                            passing the \'GenRandomPars = TRUE\' argument', call.=FALSE)
                estmat <- matrix(FALSE, length(ESTIMATE$correction), length(ESTIMATE$correction))
                DM <- estmat + 0
                diag(estmat) <- TRUE
                if(!opts$technical$parallel){
                    ncores <- .mirtClusterEnv$ncores
                    .mirtClusterEnv$ncores <- 1L
                }
                DM <- myLapply(1L:ncol(estmat), FUN=SE.SEM, estmat=estmat, pars=ESTIMATE$pars, constrain=constrain, Data=Data,
                              list = list(NCYCLES=opts$NCYCLES, TOL=opts$SEtol, MSTEPTOL=opts$MSTEPTOL,
                                          nfactNames=PrepList[[1L]]$nfactNames, theta=theta,
                                          itemloc=PrepList[[1L]]$itemloc, keep_vcov_PD=opts$keep_vcov_PD,
                                          sitems=sitems, specific=specific, NULL.MODEL=opts$NULL.MODEL,
                                          nfact=nfact, constrain=constrain, verbose=opts$verbose,
                                          CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND, Moptim=ESTIMATE$Moptim,
                                          EHPrior=ESTIMATE$Prior, warn=opts$warn, dentype=opts$dentype,
                                          message=opts$message, full=opts$full, lrPars=lrPars, method=opts$method),
                              Theta=Theta, theta=theta, ESTIMATE=ESTIMATE, from=from, to=to,
                              DERIV=DERIV, is.latent=is.latent, Ls=Ls, PrepList=PrepList,
                              solnp_args=opts$solnp_args, control=control)
                SEMconv <- sapply(DM, function(x) all(attr(x, 'converged')))
                if(!all(SEMconv)){
                    warning(sprintf(c('%i parameters did not converge in numerical SEM derivative.\n',
                                    'Try using different starting values or passing GenRandomPars=TRUE'),
                                    sum(!SEMconv)),
                            call.=FALSE)
                    SEMconv <- FALSE
                } else SEMconv <- TRUE
                DM <- do.call(rbind, DM)
                if(!opts$technical$parallel)
                    .mirtClusterEnv$ncores <- ncores
                ESTIMATE$pars <- reloadPars(longpars=ESTIMATE$longpars, pars=ESTIMATE$pars,
                                            ngroups=Data$ngroups, J=Data$nitems)
                DM[, is.latent] <- DM[is.latent, ]
                DM[is.latent, is.latent] <- 0
                info <- try(solve(-solve(ESTIMATE$hess) %*% solve(diag(ncol(DM)) - DM)), silent=TRUE)
                info[,is.latent] <- t(info[is.latent, ,drop=FALSE])
                if(opts$technical$symmetric) info <- (info + t(info)) / 2
                if(is(info, 'try-error')){
                    if(opts$warn)
                        warning('Information matrix in SEM could not be computed due to instability',
                                call.=FALSE)
                } else ESTIMATE <- loadESTIMATEinfo(info=info, ESTIMATE=ESTIMATE, constrain=constrain,
                                                    warn=opts$warn)
            }
        } else if(opts$SE.type == 'numerical' && opts$method == 'BL'){
            ESTIMATE <- loadESTIMATEinfo(info=-ESTIMATE$hess, ESTIMATE=ESTIMATE, constrain=constrain,
                                         warn=opts$warn)
        } else if(opts$SE.type %in% c('Richardson', 'forward', 'central') &&
                  !(opts$method %in% c('MHRM', 'SEM', 'MIXED'))){
            ESTIMATE <- SE.Numerical(pars=ESTIMATE$pars, Theta=ESTIMATE$Theta, theta=theta, PrepList=PrepList, Data=Data,
                              dentype=opts$dentype, itemloc=PrepList[[1L]]$itemloc, ESTIMATE=ESTIMATE,
                              constrain=constrain, Ls=Ls, specific=oldmodel, sitems=sitems,
                              CUSTOM.IND=CUSTOM.IND, EHPrior=ESTIMATE$Prior, warn=opts$warn, type=opts$SE.type,
                              delta=opts$delta, lrPars=ESTIMATE$lrPars, omp_threads=opts$omp_threads)
        } else if(opts$SE.type %in% c('MHRM', 'FMHRM') && opts$method == 'EM'){
            if(opts$dentype %in% c('EH', 'EHW'))
                stop('MHRM standard error methods not available when using empirical histograms', call.=FALSE)
            ESTIMATE <- MHRM.group(pars=pars, constrain=constrain, Ls=Ls, PrepList=PrepList, Data=Data,
                                   list = list(NCYCLES=opts$MHRM_SE_draws, BURNIN=1L, SEMCYCLES=opts$SEMCYCLES,
                                               KDRAWS=opts$KDRAWS, MHDRAWS=opts$MHDRAWS,
                                               TOL=opts$SEtol, SE=TRUE, SE.type=opts$SE.type,
                                               gain=opts$gain, nfactNames=PrepList[[1L]]$nfactNames,
                                               itemloc=PrepList[[1L]]$itemloc,
                                               nfact=nfact, constrain=constrain, verbose=FALSE, expl=FALSE,
                                               CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND, message=opts$message,
                                               startlongpars=startlongpars, SE=opts$SE, warn=opts$warn,
                                               plausible.draws=0L, MSTEPTOL=opts$MSTEPTOL, Moptim='NR1',
                                               keep_vcov_PD=opts$keep_vcov_PD),
                                   DERIV=DERIV, solnp_args=opts$solnp_args, control=control)
        } else if(any(opts$SE.type %in% c('crossprod', 'Louis', 'sandwich.Louis', 'sandwich')) &&
                  !(opts$method %in% c('MHRM', 'SEM', 'MIXED'))){
            if(opts$method %in% c('QMCEM', 'MCEM')){
                if(opts$warn)
                    warning(sprintf('SE.type not supported when using method = \"%s\"', opts$method),
                            call. = FALSE)
            } else {
                ESTIMATE <- SE.simple(PrepList=PrepList, ESTIMATE=ESTIMATE, Theta=Theta, Data=Data,
                                      constrain=constrain, Ls=Ls, N=nrow(data), type=opts$SE.type,
                                      CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND, warn=opts$warn,
                                      message=opts$message, complete=ESTIMATE$hess)
            }
        } else if(opts$SE.type == 'Fisher' && !(opts$method %in% c('MHRM', 'SEM', 'MIXED'))){
            if(logPrior != 0 && opts$warn)
                warning('Information matrix with the Fisher method does not
                        account for prior parameter distribution information', call.=FALSE)
            ESTIMATE <- SE.Fisher(PrepList=PrepList, ESTIMATE=ESTIMATE, Theta=Theta, Data=Data,
                                  constrain=constrain, Ls=Ls, full=opts$full,
                                  CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND, warn=opts$warn,
                                  omp_threads=opts$omp_threads)
        }
        ESTIMATE$cycles <- tmp$cycles
        ESTIMATE$Prior <- tmp$Prior
        ESTIMATE$Etable <- tmp$Etable
        rm(tmp)
    }
    opts$times$end.time.SE <- proc.time()[3L]
    opts$times$start.time.post <- proc.time()[3L]
    cmods <- vector('list', Data$ngroups)
    if(is.null(opts$theta_lim))
        opts$theta_lim <- numeric(1)
    lrPars <- ESTIMATE$lrPars
    class(lrPars) <- 'S4'
    for(g in seq_len(Data$ngroups)){
        cmods[[g]] <- new('SingleGroupClass', ParObjects=list(pars=ESTIMATE$pars[[g]], lrPars=lrPars,
                                                              random=ESTIMATE$random,
                                                              lr.random=ESTIMATE$lr.random),
                          Data = list(K=Data$K, nitems=Data$nitems),
                          Model = list(itemloc=PrepList[[1L]]$itemloc, nfact=nfact, constrain=constrain,
                                       factorNames=PrepList[[1L]]$factorNames,
                                       itemtype=PrepList[[1L]]$itemtype,
                                       prodlist=PrepList[[1L]]$prodlist),
                          Options = list(method = 'MHRM', exploratory=PrepList[[1L]]$exploratory,
                                         theta_lim=opts$theta_lim, dentype=opts$dentype),
                          Fit = list(G2=G2group[g]),
                          Internals = list(Pl = rlist[[g]]$expected, CUSTOM.IND=CUSTOM.IND,
                                           SLOW.IND=SLOW.IND))
        if(opts$dentype %in% c("discrete", 'EH', 'EHW', 'Davidian', 'custom')){
            cmods[[g]]@Model$Theta <- Theta
            cmods[[g]]@Internals$Prior <- list(ESTIMATE$Prior[[g]])
        }
    }
    #missing stats for MHRM
    if(opts$method %in% c('MHRM', 'MIXED', 'SEM') && opts$calcLL &&
       (!opts$logLik_if_converged || !(!ESTIMATE$converge && opts$logLik_if_converged))){
        logLik <- G2 <- SElogLik <- 0
        if(!is.null(Data$contdata) && !length(ESTIMATE$random) && !length(ESTIMATE$lr.random)){
            mus <- if(.hasSlot(ESTIMATE$lrPars, 'beta'))
                as.vector(ESTIMATE$lrPars@X %*% ESTIMATE$lrPars@beta)
            for(g in seq_len(Data$ngroups))
                logLik <- logLik + crm_marginal_logLik(cmods[[g]]@ParObjects$pars,
                                                       fulldata=Data$fulldata[[g]],
                                                       pick=Data$group == Data$groupNames[g],
                                                       itemloc=PrepList[[1L]]$itemloc,
                                                       CUSTOM.IND=CUSTOM.IND, mus=mus)
        } else if(!is.null(Data$contdata) && opts$draws > 0L){
            if(opts$verbose) catf("\nCalculating log-likelihood...\n")
            tmp <- crm_mixed_logLik(ESTIMATE$pars[[1L]], fulldata=Data$fulldata[[1L]],
                                    itemloc=PrepList[[1L]]$itemloc, CUSTOM.IND=CUSTOM.IND,
                                    random=ESTIMATE$random, lrPars=ESTIMATE$lrPars,
                                    lr.random=ESTIMATE$lr.random, draws=opts$draws)
            logLik <- tmp$logLik
            SElogLik <- tmp$SElogLik
        } else if(opts$draws > 0L){
            if(opts$verbose) catf("\nCalculating log-likelihood...\n")
            if(!opts$technical$parallel){
                ncores <- .mirtClusterEnv$ncores
                .mirtClusterEnv$ncores <- 1L
            }
            for(g in seq_len(Data$ngroups)){
                cmods[[g]]@Data <- list(data=Data$data[Data$group == Data$groupNames[g], ],
                                        fulldata=Data$fulldata[[g]], tabdata=Data$tabdata,
                                        Freq=list(Data$Freq[[g]]), K=Data$K)
                cmods[[g]] <- calcLogLik(cmods[[g]], opts$draws, G2 = 'return',
                                         lrPars=ESTIMATE$lrPars)
                cmods[[g]]@Data <- list(K=Data$K, nitems=Data$nitems)
                logLik <- logLik + cmods[[g]]@Fit$logLik
                logPrior <- logPrior + cmods[[g]]@Fit$logPrior
                SElogLik <- SElogLik + cmods[[g]]@Fit$SElogLik
                G2 <- G2 + cmods[[g]]@Fit$G2
                Pl[[g]] <- cmods[[g]]@Internals$Pl
            }
            if(!opts$technical$parallel)
                .mirtClusterEnv$ncores <- ncores
        }
    }

    ####post estimation stats
    if(opts$Moptim %in% c('solnp', 'nloptr')){
        if(!is.null(opts$solnp_args$eqfun))
            df <- df + length(opts$solnp_args$eqfun(ESTIMATE$shortpars, list()))
        if(!is.null(opts$solnp_args$eval_g_eq))
            df <- df + length(opts$solnp_args$eval_g_eq(ESTIMATE$shortpars, list()))
    }
    r <- rr
    N <- sum(r)
    tmp <- nestpars
    AIC <- (-2) * logLik + 2 * tmp
    BIC <- (-2) * logLik + tmp*log(N)
    SABIC <- (-2) * logLik + tmp*log((N+2)/24)
    HQ <- (-2) * logLik + 2*tmp*log(log(N))
    p.G2 <- ifelse(df > 0, 1 - pchisq(G2,df), NaN)
    N.G2 <- if(isTRUE(Data$sampling_weights))
        sum(sapply(Data$sw[if(opts$dentype == 'mixture') 1L else seq_len(Data$ngroups)],
                   function(w) sum(w) / design_effect(w))) else N
    RMSEA.G2 <- rmsea(X2=G2, df=df, N=N.G2)
    null.mod <- unclass(new('SingleGroupClass'))
    TLI.G2 <- CFI.G2 <- NaN
    if(opts$calcNull && length(r) * 3L < prod(Data$K) && opts$warn)
        warning(c('Full table of responses is very sparse. ',
                'Goodness-of-fit statistics may be very inaccurate'), call.=FALSE)
    if(!opts$NULL.MODEL && opts$method != 'MIXED' && opts$calcNull && nmissingtabdata == 0L){
        null.mod <- try(unclass(computeNullModel(data=data, key=key, survey.weights=survey.weights,
                                                 survey.weights.type=survey.weights.type,
                                                 group=if(length(pars) > 1L) group else NULL)))
        if(is(null.mod, 'try-error')){
            if(opts$warn)
                warning('Null model calculation did not converge.', call.=FALSE)
            null.mod <- unclass(new('SingleGroupClass'))
        } else if(!is.nan(G2)) {
            TLI.G2 <- tli(X2=G2, X2.null=null.mod@Fit$G2, df=df, df.null=null.mod@Fit$df)
            CFI.G2 <- cfi(X2=G2, X2.null=null.mod@Fit$G2, df=df, df.null=null.mod@Fit$df)
        }
    }
    if(nmissingtabdata > 0L)
        p.G2 <- RMSEA.G2 <- G2 <- TLI.G2 <- CFI.G2 <-  NaN
    # no saturated multinomial model exists when continuous responses are present
    if(!is.null(Data$contdata))
        df <- p.G2 <- RMSEA.G2 <- G2 <- TLI.G2 <- CFI.G2 <-  NaN
    if(is.null(parprior)) parprior <- list()
    if(is.null(opts$quadpts)) opts$quadpts <- NaN
    opts$times$end.time.post <- proc.time()[3L]
    time <- opts$times
    opts$times <- NULL
    # set macro objects
    Options <- opts
    Options$exploratory <- PrepList[[1L]]$exploratory
    Fit <- list(G2=G2, p=p.G2, TLI=TLI.G2, CFI=CFI.G2, RMSEA=RMSEA.G2, df=df,
                AIC=AIC, BIC=BIC, SABIC=SABIC, HQ=HQ, logLik=logLik,
                logPrior=logPrior, SElogLik=SElogLik)
    pis <- if(opts$dentype == 'mixture')
        ExtractMixtures(lapply(cmods, function(x) x@ParObjects$pars)) else NULL
    Model <- list(model=oldmodel, factorNames=PrepList[[1L]]$factorNames, itemtype=PrepList[[1L]]$itemtype,
                  itemloc=PrepList[[1L]]$itemloc, nfact=nfact, pis=pis,
                  Theta=Theta, constrain=constrain, nconstrain= opts$technical$nconstrain,
                  parprior=parprior, invariance=invariance, lrPars=lrPars, formulas=attr(mixed.design, 'formula'),
                  prodlist=PrepList[[1L]]$prodlist, nestpars=nestpars, hyper=hyper)
    if(!is.null(opts$technical$Etable)){
        Model$Etable <- ESTIMATE$rlist
        Model$Etable$Theta <- Theta
    }
    Data$covdata <- if(length(lrPars)) lrPars@df else attr(mixed.design, 'covdata')
    Data$itemdesign <- attr(mixed.design, 'itemdesign')
    ParObjects <- list(pars=cmods, lrPars=lrPars, random=ESTIMATE$random, lr.random=ESTIMATE$lr.random)
    OptimInfo <- list(iter=ESTIMATE$cycles, converged=ESTIMATE$converge, cand.t.var=ESTIMATE$cand.t.var,
                      condnum=NA, secondordertest=NA, SEMconv=SEMconv, aveAR=ESTIMATE$aveAR)
    vcov <- matrix(NA, 1, 1)
    if(Options$SE){
        information <- ESTIMATE$info
        if(!is.null(opts$technical$infoAsVcov)){
            vcov <- information
        } else {
            if(!ESTIMATE$fail_invert_info){
                isna <- is.na(diag(information))
                info <- information[!isna, !isna]
                vcov <- matrix(NA, ncol(information), ncol(information))
                rownames(vcov) <- colnames(vcov) <- colnames(information)
                vcov2 <- try(solve(info), silent=TRUE)
                vcov[!isna, !isna] <- vcov2
                if(!is(vcov2, 'try-error')){
                    OptimInfo$condnum <- kappa(info, exact=TRUE)
                    OptimInfo$secondordertest <- secondOrderTest(info)
                    } else OptimInfo$secondordertest <- FALSE
            } else {
                OptimInfo$secondordertest <- FALSE
            }
        }
    } else OptimInfo$secondordertest <- NA
    Internals <- list(collectLL=ESTIMATE$collectLL, Prior=ESTIMATE$Prior, Pl=Pl,
                      shortpars=as.numeric(ESTIMATE$shortpars), key=key,
                      bfactor=list(), CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                      survey.weights=survey.weights, survey.weights.type=survey.weights.type,
                      survey.strata=survey.strata, survey.clusters=survey.clusters,
                      sampling_info=sampling_info,
                      theta_lim = opts$theta_lim,
                      customGroup=customGroup, customItems=customItems,
                      monopoly.k=monopoly.k, gpcm_mats=gpcm_mats, item_args=split_args$input)
    if(opts$method == 'EM'){
        tmp <- lapply(ESTIMATE$Etable, function(tab)
            data.frame(Theta, posterior=rowSums(tab$r1)))
        if(length(tmp)){
            names(tmp) <- Data$groupNames
            Internals$thetaPosterior <- tmp
        }
    }
    if(opts$storeEtable){
        Internals$Etable <- ESTIMATE$Etable
        Internals$Theta <- Theta
        if(opts$method %in% c('QMCEM', 'AQEM'))
            Internals$Theta <- ESTIMATE$Theta
    }
    if(opts$storeEMhistory)
        Internals$EMhistory <- ESTIMATE$EMhistory
    if(opts$method == 'SEM') Options$TOL <- NA
    if(!is.null(opts$fixedTheta)) Options$method <- 'none'
    if(opts$odentype == "discrete"){
        mod <- new('DiscreteClass',
                   Data=Data,
                   Options=Options,
                   Fit=Fit,
                   Model=Model,
                   ParObjects=ParObjects,
                   OptimInfo=OptimInfo,
                   Internals=Internals,
                   vcov=vcov)
    } else {
        if(Data$ngroups == 1L){
            ParObjects$pars <- cmods[[1L]]@ParObjects$pars
            Internals$Pl <- Internals$Pl[[1L]]
            if(opts$method == 'MIXED'){
                Fit$p <- NaN
                mod <- new('MixedClass',
                           Data=Data,
                           Options=Options,
                           Fit=Fit,
                           Model=Model,
                           ParObjects=ParObjects,
                           OptimInfo=OptimInfo,
                           Internals=Internals,
                           vcov=vcov)
            } else {
                if(opts$method == 'EM')
                    Internals$bfactor <- list(prior=ESTIMATE$prior,
                                              Priorbetween=ESTIMATE$Priorbetween,
                                              sitems=ESTIMATE$sitems, specific=specific)
                mod <- new('SingleGroupClass',
                           Data=Data,
                           Options=Options,
                           Fit=Fit,
                           Model=Model,
                           ParObjects=ParObjects,
                           OptimInfo=OptimInfo,
                           Internals=Internals,
                           vcov=vcov)
            }
        } else {
            if(opts$method == 'EM')
                Internals$bfactor <- list(prior=ESTIMATE$prior,
                                          Priorbetween=ESTIMATE$Priorbetween,
                                          sitems=ESTIMATE$sitems, specific=specific)
            cls <- ifelse(opts$odentype == 'mixture', 'MixtureClass', 'MultipleGroupClass')
            mod <- new(cls,
                       Data=Data,
                       Options=Options,
                       Fit=Fit,
                       Model=Model,
                       ParObjects=ParObjects,
                       OptimInfo=OptimInfo,
                       Internals=Internals,
                       vcov=vcov)
        }
    }
    mod@time <- c("TOTAL:" = as.numeric(proc.time()[3L] - time$start.time),
                  Data = as.numeric(time$end.time.Data - time$start.time.Data),
                  ESTIMATE$time,
                  SE = as.numeric(time$end.time.SE - time$start.time.SE),
                  Post = as.numeric(time$end.time.post - time$start.time.post))
    return(mod)
}
