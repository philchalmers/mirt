# Steps used by ESTIMATION() to compute the fit statistics and create the returned object (see
# est_run_EM() for run and setup)

# one SingleGroupClass object per group
est_group_models <- function(run, setup, Data, opts){
    ESTIMATE <- run$ESTIMATE
    PrepList <- setup$PrepList
    cmods <- vector('list', Data$ngroups)
    for(g in seq_len(Data$ngroups)){
        cmods[[g]] <- new('SingleGroupClass', ParObjects=list(pars=ESTIMATE$pars[[g]], lrPars=run$lrPars,
                                                              random=ESTIMATE$random,
                                                              lr.random=ESTIMATE$lr.random),
                          Data = list(K=Data$K, nitems=Data$nitems),
                          Model = list(itemloc=PrepList[[1L]]$itemloc, nfact=setup$nfact, constrain=setup$constrain,
                                       factorNames=PrepList[[1L]]$factorNames,
                                       itemtype=PrepList[[1L]]$itemtype,
                                       prodlist=PrepList[[1L]]$prodlist),
                          Options = list(method = 'MHRM', exploratory=PrepList[[1L]]$exploratory,
                                         theta_lim=opts$theta_lim, dentype=opts$dentype),
                          Fit = list(G2=run$G2group[g]),
                          Internals = list(Pl = run$rlist[[g]]$expected, CUSTOM.IND=setup$CUSTOM.IND,
                                           SLOW.IND=setup$SLOW.IND))
        if(opts$dentype %in% c("discrete", 'EH', 'EHW', 'Davidian', 'custom')){
            cmods[[g]]@Model$Theta <- run$Theta
            cmods[[g]]@Internals$Prior <- list(ESTIMATE$Prior[[g]])
        }
    }
    cmods
}

# Monte Carlo log-likelihood for models fitted with MHRM.group(). Returns the updated run and cmods
est_MHRM_logLik <- function(run, cmods, setup, Data, opts){
    ESTIMATE <- run$ESTIMATE
    PrepList <- setup$PrepList
    CUSTOM.IND <- setup$CUSTOM.IND
    Pl <- run$Pl
    logPrior <- run$logPrior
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
    run[c('Pl', 'logLik', 'SElogLik', 'logPrior', 'G2')] <- list(Pl, logLik, SElogLik, logPrior, G2)
    list(run=run, cmods=cmods)
}

# counts: output from est_count_pars(). key, group, and survey are used to fit the null model
est_fit_stats <- function(run, counts, Data, opts, key, group, survey){
    ESTIMATE <- run$ESTIMATE
    df <- counts$df
    G2 <- run$G2
    logLik <- run$logLik
    nmissingtabdata <- sum(is.na(rowSums(Data$tabdata)))
    if(opts$Moptim %in% c('solnp', 'nloptr')){
        if(!is.null(opts$solnp_args$eqfun))
            df <- df + length(opts$solnp_args$eqfun(ESTIMATE$shortpars, list()))
        if(!is.null(opts$solnp_args$eval_g_eq))
            df <- df + length(opts$solnp_args$eval_g_eq(ESTIMATE$shortpars, list()))
    }
    r <- counts$nresp
    N <- sum(r)
    tmp <- counts$nestpars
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
        null.mod <- try(unclass(computeNullModel(data=Data$data, key=key, survey.weights=survey$weights,
                                                 survey.weights.type=survey$type,
                                                 group=if(Data$ngroups > 1L) group else NULL)))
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
    list(G2=G2, p=p.G2, TLI=TLI.G2, CFI=CFI.G2, RMSEA=RMSEA.G2, df=df,
         AIC=AIC, BIC=BIC, SABIC=SABIC, HQ=HQ, logLik=logLik,
         logPrior=run$logPrior, SElogLik=run$SElogLik)
}

# The fitted model object. inputs: list of the arguments that are only stored in the object
est_object <- function(run, setup, cmods, Fit, SE, nestpars, Data, opts, survey, mixed.design,
                       inputs){
    ESTIMATE <- run$ESTIMATE
    PrepList <- setup$PrepList
    lrPars <- run$lrPars
    Theta <- run$Theta
    Options <- opts
    Options$exploratory <- PrepList[[1L]]$exploratory
    pis <- if(opts$dentype == 'mixture')
        ExtractMixtures(lapply(cmods, function(x) x@ParObjects$pars)) else NULL
    Model <- list(model=setup$oldmodel, factorNames=PrepList[[1L]]$factorNames,
                  itemtype=PrepList[[1L]]$itemtype, itemloc=PrepList[[1L]]$itemloc,
                  nfact=setup$nfact, pis=pis, Theta=Theta, constrain=setup$constrain,
                  nconstrain=opts$technical$nconstrain,
                  parprior=if(is.null(inputs$parprior)) list() else inputs$parprior,
                  invariance=inputs$invariance, lrPars=lrPars,
                  formulas=attr(mixed.design, 'formula'), prodlist=PrepList[[1L]]$prodlist,
                  nestpars=nestpars, hyper=run$hyper)
    if(!is.null(opts$technical$Etable)){
        Model$Etable <- ESTIMATE$rlist
        Model$Etable$Theta <- Theta
    }
    Data$covdata <- if(length(lrPars)) lrPars@df else attr(mixed.design, 'covdata')
    Data$itemdesign <- attr(mixed.design, 'itemdesign')
    ParObjects <- list(pars=cmods, lrPars=lrPars, random=ESTIMATE$random, lr.random=ESTIMATE$lr.random)
    ParObjects <- list(pars=cmods, lrPars=lrPars, random=ESTIMATE$random,
                       lr.random=ESTIMATE$lr.random)
    information <- est_vcov(ESTIMATE, opts)
    OptimInfo <- list(iter=ESTIMATE$cycles, converged=ESTIMATE$converge,
                      cand.t.var=ESTIMATE$cand.t.var, condnum=information$condnum,
                      secondordertest=information$secondordertest, SEMconv=SE$SEMconv,
                      aveAR=ESTIMATE$aveAR)
    Internals <- list(collectLL=ESTIMATE$collectLL, Prior=ESTIMATE$Prior, Pl=run$Pl,
                      shortpars=as.numeric(ESTIMATE$shortpars), key=inputs$key,
                      bfactor=list(), CUSTOM.IND=setup$CUSTOM.IND, SLOW.IND=setup$SLOW.IND,
                      survey.weights=survey$weights, survey.weights.type=survey$type,
                      survey.strata=survey$strata, survey.clusters=survey$clusters,
                      sampling_info=SE$sampling_info, theta_lim=opts$theta_lim,
                      customGroup=inputs$customGroup, customItems=inputs$customItems,
                      monopoly.k=inputs$monopoly.k, gpcm_mats=inputs$gpcm_mats,
                      item_args=inputs$item_args)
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
    cls <- est_model_class(opts, Data$ngroups)
    if(cls %in% c('SingleGroupClass', 'MixedClass')){
        ParObjects$pars <- cmods[[1L]]@ParObjects$pars
        Internals$Pl <- Internals$Pl[[1L]]
    }
    if(cls == 'MixedClass') Fit$p <- NaN
    if(cls != 'DiscreteClass' && opts$method == 'EM')
        Internals$bfactor <- list(prior=ESTIMATE$prior, Priorbetween=ESTIMATE$Priorbetween,
                                  sitems=ESTIMATE$sitems, specific=run$specific)
    new(cls, Data=Data, Options=Options, Fit=Fit, Model=Model, ParObjects=ParObjects,
        OptimInfo=OptimInfo, Internals=Internals, vcov=information$vcov)
}

# class of the returned object
est_model_class <- function(opts, ngroups){
    if(opts$odentype == 'discrete') 'DiscreteClass'
    else if(ngroups == 1L){
        if(opts$method == 'MIXED') 'MixedClass' else 'SingleGroupClass'
    } else if(opts$odentype == 'mixture') 'MixtureClass'
    else 'MultipleGroupClass'
}
