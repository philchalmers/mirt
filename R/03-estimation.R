# ESTIMATION() is the engine behind mirt(), multipleGroup(), bfactor(), mixedmirt(), and mdirt().
# The steps are in 03a-estimation-setup.R (inputs, data, item and group objects),
# 03b-estimation-parameters.R (starting values and constraints), 03c-estimation-fit.R (EM and MHRM),
# 03d-estimation-SE.R, and 03e-estimation-results.R (fit statistics and the returned object)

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
    if(!(is.factor(group) || (is.atomic(group) && is.null(dim(group)))) ||
       length(group) != nrow(data))
        stop('group input provided is not valid', call.=FALSE)
    lvls <- NULL
    if(has_text_factors(data)){
        if(!isFALSE(dots$technical$message) && !is.data.frame(pars)) message_level_order(data)
        lvls <- text_levels(data)
    }
    data <- numeric_responses(data)
    if(is.character(large) && large == 'return')
        return(est_large_return(data, group, survey.weights=survey.weights,
                                technical=dots$technical))
    # itemtype can be a matrix with one row per group
    if(is.matrix(itemtype)){
        itemtypefull <- itemtype
        itemtype <- itemtypefull[1L,]
    } else itemtypefull <- NULL
    est_check_inputs(data, model=model, itemtype=itemtype, constrain=constrain, parprior=parprior,
                     customItems=customItems, customItemsData=customItemsData,
                     customGroup=customGroup, invariance=invariance, GenRandomPars=GenRandomPars,
                     large=large)

    # options
    opts <- makeopts(GenRandomPars=GenRandomPars,
                     hasCustomGroup=!is.null(customGroup), ...)
    tmp <- est_options(opts, control=control, itemtype=itemtype, large=large, TOL=dots$TOL)
    opts <- tmp$opts
    control <- tmp$control
    tmp <- est_custom_density(opts, customGroup=customGroup, itemtype=itemtype, model=model,
                              structure=dots$structure)
    opts <- tmp$opts
    customGroup <- tmp$customGroup
    survey <- list(weights=survey.weights, type=survey.weights.type, strata=survey.strata,
                   clusters=survey.clusters)
    tmp <- est_survey(data, group=group, survey=survey, latent.regression=latent.regression,
                      opts=opts)
    data <- tmp$data
    group <- tmp$group
    survey <- tmp$survey
    latent.regression <- tmp$latent.regression
    opts <- tmp$opts
    if(!is.null(customItems) || anyNA(null_itemtypes(itemtype)))
        opts$calcNull <- FALSE
    opts$times <- list(start.time=start.time)
    # makeopts() may set an internal seed for stochastic estimation; restore the
    # caller's RNG state on exit so that their random number stream is unaffected
    if(isTRUE(opts$internal_seed))
        on.exit(restore_rng_state(old_seed), add=TRUE)
    if(opts$NULL.MODEL){
        constrain <- NULL
        if(!is.null(itemtype)) itemtype <- null_itemtypes(itemtype)
    }
    if(any(itemtype_is(itemtype, 'spline')) && !(opts$method %in% c('EM', 'QMCEM', 'MCEM')))
        stop('spline, monospline, and btmspline itemtypes only supported for EM algorithm', call.=FALSE)
    #####
    ### uncomment when building html examples
    # opts$verbose <- FALSE
    ####
    opts$times$start.time.Data <- proc.time()[3L]

    # data
    data <- est_data_matrix(data)
    labels <- if(!is.null(lvls))
        response_labels(lvls, data, remapped=is.null(opts$technical$customK))
    split_args <- split_item_args(item_args, itemnames=colnames(data),
                                  old=list(guess=guess, upper=upper, gpcm_mats=gpcm_mats,
                                           grsm.block=grsm.block, rsm.block=rsm.block,
                                           monopoly.k=monopoly.k), message=opts$message)
    shared <- split_args$shared
    opts$item_args <- split_args$items
    tmp <- est_data(data, group=group, itemtype=itemtype, itemtypefull=itemtypefull, key=key,
                    items=split_args$items, shared=shared, survey=survey,
                    latent.regression=latent.regression, mixed.design=mixed.design, opts=opts,
                    large=large)
    Data <- tmp$Data
    Data$labels <- labels
    group <- tmp$group
    key <- tmp$key
    survey <- tmp$survey
    latent.regression <- tmp$latent.regression
    mixed.design <- tmp$mixed.design

    # model, with the item and group parameter objects
    if(is.character(model)){
        tmp <- any(sapply(colnames(Data$data), grepl, x=model))
        model <- mirt.model(model, itemnames = if(tmp) colnames(Data$data) else NULL)
    }
    oldmodel <- model
    if(opts$dentype == "mixture")
        Data$groupNames <- paste0("MIXTURE_", seq_len(Data$ngroups))
    model <- buildModelSyntax(model, J=Data$nitems, groupNames=Data$groupNames,
                              itemtype=itemtype)
    Data$model <- model
    tmp <- est_PrepList(Data, opts=opts, itemtype=itemtype, itemtypefull=itemtypefull,
                        shared=shared, parprior=parprior, key=key, mixed.design=mixed.design,
                        customItems=customItems, customItemsData=customItemsData,
                        customGroup=customGroup, spline_args=spline_args,
                        PrepList_input=dots$PrepList,
                        return_first=!is.null(dots$Return_PrepList))
    PrepListFull <- tmp$PrepListFull
    if(is.null(dots$PrepList) && !is.null(dots$Return_PrepList)) return(PrepListFull)
    customGroup <- tmp$customGroup
    tmp <- est_regression(tmp$PrepList, PrepListFull=PrepListFull, Data=Data, opts=opts,
                          mixed.design=mixed.design, latent.regression=latent.regression,
                          survey.weights=survey$weights, parnumber=tmp$parnumber)
    PrepList <- tmp$PrepList
    mixed.design <- tmp$mixed.design
    latent.regression <- tmp$latent.regression
    lrPars <- tmp$lrPars
    Data <- est_tabdata(Data, large=large, PrepListFull=PrepListFull,
                        survey.weights=survey$weights, dentype=opts$dentype)
    if(!is.null(Data$contdata)){
        for(g in seq_len(Data$ngroups))
            PrepList[[g]]$pars <- crm_load_data(PrepList[[g]]$pars, contdata=Data$contdata,
                                                item_args=opts$item_args)
    }

    # starting values
    if(opts$dentype == 'bfactor'){
        # Louis' method needs the posterior of all factors jointly, which the dimension reduction
        # does not provide; Oakes' method gives the same observed information
        if(opts$SE.type == 'Louis') opts$SE.type <- 'Oakes'
        if(opts$SE.type == 'sandwich.Louis') opts$SE.type <- 'sandwich'
        if((PrepList[[1L]]$nfact - attr(model, 'nspec')) == 1L)
            PrepList <- est_bfactor_starts(PrepList, nfact=PrepListFull$nfact, nitems=Data$nitems)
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
    supplied <- is(pars, 'data.frame')
    return_values <- !is.null(attr(pars, 'values')) || is.character(pars)
    if(supplied){
        tmp <- est_supplied_pars(PrepList, pars=pars, hyper=hyper, constrain=constrain,
                                 itemtype=itemtype, lrPars=lrPars, mixed.design=mixed.design,
                                 latent.regression=latent.regression, opts=opts)
        PrepList <- tmp$PrepList
        hyper <- tmp$hyper
        constrain <- tmp$constrain
        lrPars <- tmp$lrPars
        mixed.design <- tmp$mixed.design
        latent.regression <- tmp$latent.regression
        opts <- tmp$opts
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
    if(is.null(constrain)) constrain <- list()
    pars <- est_group_pars(pars, PrepList=PrepList, Data=Data, opts=opts, invariance=invariance,
                           nfact=nfact, supplied=supplied, GenRandomPars=GenRandomPars)
    if(opts$dentype == 'mixture' && !supplied) names(PrepList) <- Data$groupNames

    # constraints and degrees of freedom
    constrain <- UpdateConstrain(pars=pars, constrain=constrain, invariance=invariance, nfact=Data$nfact,
                                 nLambdas=PrepList[[1L]]$pars[[1L]]@nfact, J=nitems, ngroups=Data$ngroups, PrepList=PrepList,
                                 method=opts$method, itemnames=PrepList[[1L]]$itemnames, model=model,
                                 groupNames=Data$groupNames, mixed.design=mixed.design)
    hyper <- hyper_constrain(hyper, pars=pars, constrain=constrain,
                             nconstrain=opts$technical$nconstrain)
    pars <- resetPriorConstrain(pars=pars, constrain=constrain)
    if(return_values){
        for(g in seq_len(Data$ngroups))
            PrepList[[g]]$pars <- pars[[g]]
        ret <- ReturnPars(PrepList, PrepList[[1L]]$itemnames, lr.random=latent.regression$lr.random,
                          random=mixed.design$random, lrPars=lrPars, clist=constrain,
                          nclist=opts$technical$nconstrain, itemtype=itemtype, MG = TRUE)
        return(add_hyper_values(ret, hyper, groupNames=Data$groupNames,
                                itemnames=PrepList[[1L]]$itemnames))
    }
    if(opts$NULL.MODEL){
        constrain <- list()
        for(g in seq_len(length(pars)))
            for(i in seq_len(nitems))
                pars[[g]][[i]] <- set_null_model(pars[[g]][[i]])
    }
    if(!is.null(opts$technical$nconstrain))
        constrain <- signed_constrain(constrain, opts$technical$nconstrain)
    counts <- est_count_pars(pars, PrepList=PrepList, Data=Data, constrain=constrain,
                             random=mixed.design$random, lrPars=lrPars, hyper=hyper, opts=opts,
                             invariance=invariance, structure=dots$structure)
    if(!is.null(customItems)){
        for(g in seq_len(Data$ngroups))
            PrepList[[g]]$exploratory <- FALSE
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
    est_check_priors(pars, nfact=nfact)
    Data$wmiss <- 1/rowMeans(!is.na(if(length(lrPars)) Data$data else Data$tabdata)) / nitems
    opts$times$end.time.Data <- proc.time()[3L]

    # estimation
    opts$times$start.time.Estimate <- proc.time()[3L]
    setup <- list(pars=pars, constrain=constrain, Ls=Ls, PrepList=PrepList,
                  DERIV=est_deriv_methods(pars, nitems), CUSTOM.IND=CUSTOM.IND, SLOW.IND=SLOW.IND,
                  nfact=nfact,
                  nspec=if(is.null(attr(model, 'nspec'))) 1L else attr(model, 'nspec'),
                  model=model, oldmodel=oldmodel, control=control, lrPars=lrPars, hyper=hyper,
                  random=mixed.design$random, lr.random=latent.regression$lr.random)
    if(opts$method %in% c('MHRM', 'SEM', 'MIXED')){
        run <- est_run_MHRM(setup, Data=Data, opts=opts)
        if(opts$method != 'MIXED' && opts$plausible.draws != 0) return(run)
    } else {
        run <- est_run_EM(setup, Data=Data, opts=opts, return_args=isTRUE(dots$Return_EMargs))
        if(isTRUE(dots$Return_EMargs)) return(run)
    }
    opts <- run$opts
    run$ESTIMATE <- est_check_bounds(run$ESTIMATE, warn=opts$warn)
    if(opts$warn && !opts$NULL.MODEL && !is.nan(opts$TOL))
        est_check_nominal(run$ESTIMATE, itemnames=colnames(Data$data))
    opts$times$end.time.Estimate <- proc.time()[3L]
    if(opts$logLik_if_converged && !run$ESTIMATE$converge) opts$draws <- 0

    # standard errors
    opts$times$start.time.SE <- proc.time()[3L]
    SE <- list(SEMconv=NA, sampling_info=NULL)
    if(!opts$NULL.MODEL && opts$SE){
        SE <- est_SE(run, setup, Data=Data, opts=opts)
        run$ESTIMATE <- SE$ESTIMATE
        opts <- SE$opts
    }
    opts$times$end.time.SE <- proc.time()[3L]

    # fit statistics and the returned object
    opts$times$start.time.post <- proc.time()[3L]
    if(is.null(opts$theta_lim)) opts$theta_lim <- numeric(1)
    run$lrPars <- run$ESTIMATE$lrPars
    class(run$lrPars) <- 'S4'
    cmods <- est_group_models(run, setup, Data=Data, opts=opts)
    if(opts$method %in% c('MHRM', 'MIXED', 'SEM') && opts$calcLL &&
       (!opts$logLik_if_converged || run$ESTIMATE$converge)){
        tmp <- est_MHRM_logLik(run, cmods, setup, Data=Data, opts=opts)
        run <- tmp$run
        cmods <- tmp$cmods
    }
    Fit <- est_fit_stats(run, counts, Data=Data, opts=opts, key=key, group=group, survey=survey)
    if(is.null(opts$quadpts)) opts$quadpts <- NaN
    opts$times$end.time.post <- proc.time()[3L]
    time <- opts$times
    opts$times <- NULL
    mod <- est_object(run, setup, cmods=cmods, Fit=Fit, SE=SE, nestpars=counts$nestpars, Data=Data,
                      opts=opts, survey=survey, mixed.design=mixed.design,
                      inputs=list(parprior=parprior, invariance=invariance, key=key,
                                  customGroup=customGroup, customItems=customItems,
                                  monopoly.k=shared$monopoly.k, gpcm_mats=shared$gpcm_mats,
                                  item_args=split_args$input))
    mod@time <- c("TOTAL:" = as.numeric(proc.time()[3L] - time$start.time),
                  Data = as.numeric(time$end.time.Data - time$start.time.Data),
                  run$ESTIMATE$time,
                  SE = as.numeric(time$end.time.SE - time$start.time.SE),
                  Post = as.numeric(time$end.time.post - time$start.time.post))
    return(mod)
}
