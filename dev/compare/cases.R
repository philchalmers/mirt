# Models fitted by compare.R. Each case is a function that uses:
#   fit(expr)         fits a model and stores the object, coef(), summary(), vcov(), ...
#   keep(name, expr)  stores any other result
# Both record warnings, messages and errors instead of stopping. The models only need to be
# cheap and to cover different code, so few are run to a strict tolerance. When adding a feature
# to mirt, add a case for it here.

quick <- list(NCYCLES = 60)

#--------------------------------------------------------------------
# Data. Generated without simdata(), so that this function is not part of every comparison

lsat <- function() expand.table(LSAT7)
binary <- function(N = 400, J = 8, seed = 10, shift = 0, nfact = 1){
    set.seed(seed)
    a <- matrix(runif(J * nfact, .8, 1.6), J)
    if(nfact == 2) a[cbind(1:J, rep(2:1, each = J / 2))] <- 0
    d <- seq(-1.2, 1.2, length.out = J)
    theta <- matrix(rnorm(N * nfact), N) + shift
    p <- plogis(theta %*% t(a) + rep(d, each = N))
    dat <- (matrix(runif(N * J), N) < p) + 0L
    storage.mode(dat) <- 'integer'
    colnames(dat) <- paste0('Item_', 1:J)
    dat
}
two_groups <- function(N = 300){
    dat <- rbind(binary(N, seed = 11), binary(N, seed = 12, shift = .4))
    list(dat = dat, group = rep(c('A', 'B'), each = N))
}
sci_groups <- function() list(dat = Science, group = rep(c('A', 'B'), length.out = nrow(Science)))
trials <- function(N = 300, n = c(4, 6, 3, 5)){
    set.seed(13)
    theta <- rnorm(N)
    dat <- sapply(seq_along(n), function(j) rbinom(N, n[j], plogis(theta + c(0, .5, -.5, 0)[j])))
    colnames(dat) <- paste0('Item_', seq_along(n))
    dat
}
counts <- function(N = 300, J = 4){
    set.seed(14)
    theta <- rnorm(N)
    dat <- sapply(1:J, function(j) rpois(N, exp(.4 * theta + .5)))
    colnames(dat) <- paste0('Item_', 1:J)
    dat
}
continuous <- function(N = 300, J = 4){
    set.seed(15)
    theta <- rnorm(N)
    dat <- sapply(1:J, function(j) 100 * plogis(theta - .2 * j + rnorm(N, 0, .7)))
    colnames(dat) <- paste0('Item_', 1:J)
    as.data.frame(dat)
}
crm_args <- function(dat) setNames(rep(list(list(bounds = c(0, 100))), ncol(dat)), colnames(dat))

# probabilities, information and expected scores for every item
item_functions <- function(mod, which = seq_len(extract.mirt(mod, 'nitems'))){
    Theta <- matrix(seq(-3, 3, length.out = 7), 7, extract.mirt(mod, 'nfact'))
    for(i in which) keep(paste('item', i, 'functions'), {
        x <- extract.item(mod, i)
        list(P = probtrace(x, Theta), info = iteminfo(x, Theta, degrees = rep(0, ncol(Theta))),
             E = expected.item(x, Theta), dP = mirt:::DerivTheta(x, Theta))
    })
}
# one or more itemtypes: estimates with SEs, item functions and scores
itemtype_case <- function(data, itemtype, model = 1, ..., TOL = 1e-3, which = NULL)
    function(){
        mod <- fit(mirt(data(), model, itemtype, ..., SE = TRUE, TOL = TOL, technical = quick,
                        verbose = FALSE))
        if(!isS4(mod)) return()
        if(is.null(which)) item_functions(mod) else item_functions(mod, which)
        keep('EAP', fscores(mod, full.scores.SE = TRUE))
        keep('MAP', fscores(mod, method = 'MAP')[1:50, ])
        keep('IRTpars', coef(mod, IRTpars = TRUE, simplify = TRUE))
        keep('simdata()', simdata(model = mod, N = 50))
    }
# change some options of a 2PL model
lsat_case <- function(...) function() fit(mirt(lsat(), 1, ..., verbose = FALSE))
binary_case <- function(...) function() fit(mirt(binary(), 1, ..., verbose = FALSE))

# models for the same small data set with mixedmirt()
mixed_case <- function(fun) function(){
    dat <- binary(200, 5)
    covdata <- data.frame(group = gl(4, 50), x = rep(c(0, 1), 100))
    fun(function(...) fit(mixedmirt(dat, covdata, 1, ..., draws = 50, verbose = FALSE,
        technical = list(NCYCLES = 60, BURNIN = 100, SEMCYCLES = 20, MHRM_SE_draws = 200))))
}

cases <- list(

#--------------------------------------------------------------------
# itemtypes
item_rasch = itemtype_case(function() cbind(lsat()[1:392, 1:3], Science), 'Rasch'),
item_1PL = itemtype_case(lsat, '1PL'),
item_3PL_4PL = itemtype_case(binary, c(rep('2PL', 5), '3PL', '3PLu', '4PL'),
    model = 'F = 1-8\nPRIOR = (6,8, g, norm, -1.5, .5), (7,8, u, norm, 1.5, .5)'),
item_5PL = itemtype_case(binary, c(rep('2PL', 7), '5PL'), which = 8,
    model = 'F = 1-8\nPRIOR = (8, g, norm, -1.5, .5), (8, u, norm, 1.5, .5), (8, logS, norm, 0, .5)'),
item_CLL = itemtype_case(lsat, c('2PL', '2PL', '2PL', 'CLL', 'CLL')),
item_ULL = itemtype_case(lsat, 'ULL', TOL = 1e-2),
item_graded = itemtype_case(function() Science, 'graded'),
item_gpcm = itemtype_case(function() Science, 'gpcm'),
item_nominal = itemtype_case(function() Science, 'nominal'),
item_grsm = itemtype_case(function() Science, 'grsm'),
item_rsm = itemtype_case(function() Science, 'rsm'),
item_gpcmIRT = itemtype_case(function() Science, 'gpcmIRT'),
item_sequential = itemtype_case(function() Science, c('sequential', 'Tutz', 'gsequential', 'graded')),
item_nested = itemtype_case(function() SAT12[, c(1, 3, 4, 6, 7)], '2PLNRM', key = c(1, 5, 2, 1, 2),
                            which = 1:2),
item_nested_bounds = itemtype_case(function() SAT12[, c(1, 3, 4, 6, 7)], key = c(1, 5, 2, 1, 2),
    c('2PLNRM', '3PLNRM', '2PLNRM', '3PLuNRM', '4PLNRM'), which = 4:5,
    model = 'F = 1-5\nPRIOR = (2,5, g, norm, -1.5, .5), (4,5, u, norm, 1.5, .5)'),
item_mcm = itemtype_case(function() Science, c('mcm', rep('graded', 3)), TOL = 1e-2),
item_ggum = itemtype_case(function() Science, c('graded', 'graded', 'graded', 'ggum'), TOL = 1e-2),
item_ideal = itemtype_case(lsat, c(rep('2PL', 4), 'ideal'), TOL = 1e-2),
item_unfolding = itemtype_case(lsat, c('2PL', '2PL', 'hcm', '2PL', 'ghcm'), TOL = 1e-2),
item_spline = itemtype_case(lsat, c(rep('2PL', 3), 'spline', 'monospline'), TOL = 1e-2),
item_monopoly = itemtype_case(function() Science, c('graded', 'graded', 'monopoly', 'monopoly'),
                              TOL = 1e-2, which = 3:4),
item_partcomp = itemtype_case(function() binary(nfact = 2), c(rep('2PL', 7), 'PC2PL'),
                              model = 'F1 = 1-4,8\nF2 = 5-8', TOL = 1e-2, which = 7:8, quadpts = 11),
item_PCgraded = itemtype_case(function() binary(nfact = 2) + binary(seed = 11, nfact = 2),
                              c(rep('graded', 7), 'PCgraded'), model = 'F1 = 1-4,8\nF2 = 5-8',
                              TOL = 1e-2, which = 7:8, quadpts = 11),
item_btm = itemtype_case(trials, c('btm', 'btm', 'btmspline', 'btm')),
item_ibm = itemtype_case(trials, 'ibm', TOL = 1e-2,
                         item_args = setNames(rep(list(list(size = 3)), 4), paste0('Item_', 1:4))),
item_counts = itemtype_case(counts, c('poisson', 'rpcm', 'negbin', 'poisson')),
item_cmp = itemtype_case(counts, c('poisson', 'poisson', 'poisson', 'cmp'), TOL = 1e-2),
item_crm = function(){
    dat <- continuous()
    mod <- fit(mirt(dat, 1, 'crm', item_args = crm_args(dat), SE = TRUE, verbose = FALSE))
    keep('EAP', fscores(mod, full.scores.SE = TRUE))
    fit(mirt(dat, 1, 'crm', item_args = crm_args(dat), method = 'MHRM', draws = 10,
             technical = list(NCYCLES = 30, BURNIN = 20, SEMCYCLES = 20), verbose = FALSE), 'MHRM')
},
item_custom = function(){
    P <- function(par, Theta, ncat){
        P1 <- plogis(par[1] * (Theta - par[2]))
        cbind(1 - P1, P1)
    }
    x <- createItem('old2PL', par = c(a = .5, b = -2), est = c(TRUE, TRUE), P = P)
    mod <- fit(mirt(lsat(), 1, c(rep('2PL', 4), 'old2PL'), customItems = list(old2PL = x),
                    SE = TRUE, verbose = FALSE))
    item_functions(mod, 5)
    keep('EAP', fscores(mod))
},
item_args_shared = function(){
    fit(mirt(binary(), 1, '3PL', item_args = list(guess = .2), technical = quick, TOL = 1e-2,
             verbose = FALSE))
    keep('older arguments', mirt(lsat(), 1, '2PL', guess = .1, upper = .95, pars = 'values'))
    mats <- list(matrix(0:3), matrix(c(0, 1, 1, 2)), matrix(0:3), matrix(0:3))
    fit(mirt(Science, 1, 'gpcm', item_args = list(gpcm_mats = mats), verbose = FALSE), 'gpcm_mats')
},

#--------------------------------------------------------------------
# estimation methods, SEs and optimizers
SE_Oakes_priors = function() fit(mirt(binary(), 'F = 1-8
    PRIOR = (1-8, a1, lnorm, .2, .5), (1-8, g, norm, -1.5, .5)', '3PL', SE = TRUE, TOL = 1e-3,
    technical = quick, verbose = FALSE)),
SE_types = function()
    for(type in c('complete', 'crossprod', 'Louis', 'sandwich', 'Fisher', 'SEM', 'Richardson',
                  'forward', 'central'))
        keep(paste('vcov', type), vcov(mirt(lsat(), 1, SE = TRUE, SE.type = type, verbose = FALSE))),
SE_MHRM = function() for(type in c('MHRM', 'FMHRM'))
    keep(paste('vcov', type), vcov(mirt(lsat(), 1, SE = TRUE, SE.type = type, verbose = FALSE,
        technical = list(MHRM_SE_draws = 200, SEtol = 1e-2)))),
method_BL = function() fit(mirt(lsat()[1:300, ], 1, method = 'BL', SE = TRUE,
                               SE.type = 'numerical', verbose = FALSE)),
method_QMCEM = function() fit(mirt(binary(200, nfact = 2), 2, method = 'QMCEM', quadpts = 500,
                                  TOL = 1e-2, SE = TRUE, technical = quick, verbose = FALSE)),
method_MCEM = function() fit(mirt(binary(200), 1, method = 'MCEM', TOL = 1e-2, verbose = FALSE,
                                 technical = list(NCYCLES = 15,
                                                  MCEM_draws = function(cycles) 200))),
method_AQEM = function() fit(mirt(binary(200, nfact = 2), 'F1 = 1-4\nF2 = 5-8\nCOV = F1*F2',
                                 method = 'AQEM', TOL = 1e-2, SE = TRUE, technical = quick,
                                 verbose = FALSE)),
method_MHRM = function(){
    mod <- fit(mirt(binary(200, nfact = 2), 2, method = 'MHRM', SE = TRUE, draws = 50,
                    technical = list(NCYCLES = 60, BURNIN = 30, SEMCYCLES = 20), verbose = FALSE))
    keep('fscores', fscores(mod, quadpts = 11))
},
method_SEM = function() fit(mirt(lsat()[1:300, ], 1, method = 'SEM', draws = 50, SE = TRUE,
                                technical = list(BURNIN = 30, SEMCYCLES = 30), verbose = FALSE)),
optimizers = function()
    for(o in c('BFGS', 'L-BFGS-B', 'NR', 'nlminb', 'Nelder-Mead'))
        keep(o, coef(mirt(lsat(), 1, optimizer = o, technical = quick, verbose = FALSE),
                     simplify = TRUE)),
accelerate = function() for(a in c('Ramsay', 'squarem', 'none'))
    keep(a, coef(mirt(lsat(), 1, accelerate = a, verbose = FALSE), simplify = TRUE)),
starting_values = function(){
    keep('pars = values', mirt(Science, 2, pars = 'values'))
    sv <- mirt(lsat(), 1, pars = 'values')
    sv$value[sv$name == 'a1'] <- 1
    sv$est[sv$name == 'a1'][1] <- FALSE
    fit(mirt(lsat(), 1, pars = sv, verbose = FALSE))
    keep('nruns', coef(mirt(lsat(), 1, nruns = 2, verbose = FALSE), simplify = TRUE))
    keep('GenRandomPars', coef(mirt(lsat(), 1, GenRandomPars = TRUE, verbose = FALSE)))
    keep('large', {
        large <- mirt(lsat(), 1, large = 'return')
        coef(mirt(lsat(), 1, large = large, verbose = FALSE), simplify = TRUE)
    })
},
model_syntax = function() fit(mirt(binary(nfact = 2), 'F1 = 1-4
    F2 = 5-8
    (F1*F1) = 1,2
    COV = F1*F2
    CONSTRAIN = (1-2, d)
    START = (3, a1, 1.2)
    FIXED = (3, a1)
    LBOUND = (5-6, a2, .2)', quadpts = 11, TOL = 1e-2, technical = quick, verbose = FALSE)),
hyperpriors = function() fit(mirt(binary(), 'F = 1-8
    PRIOR = (items=1-8, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a)
    HYPER = (name=mu_a, prior=norm, mean=0, sd=1), (name=sd_a, prior=invgamma, shape=2, scale=.1)',
    SE = TRUE, TOL = 1e-3, technical = quick, verbose = FALSE)),
null_model = lsat_case(calcNull = TRUE),
missing_data = function(){
    dat <- binary()
    dat[cbind(1:100, rep(1:8, length.out = 100))] <- NA
    dat[5, ] <- NA
    mod <- fit(mirt(dat, 1, SE = TRUE, verbose = FALSE))
    keep('EAP', fscores(mod))
    keep('M2', M2(mod, na.rm = TRUE))
    keep('imputeMissing', imputeMissing(mod, fscores(mod)))
},
survey_weights = function(){
    set.seed(3)
    w <- exp(rnorm(400, sd = .5))
    fit(mirt(binary(), 1, survey.weights = w, SE = TRUE, verbose = FALSE), 'frequency')
    mod <- fit(mirt(binary(), 1, survey.weights = w, survey.weights.type = 'sampling', SE = TRUE,
                    verbose = FALSE), 'sampling')
    keep('M2', M2(mod))
    keep('itemfit', itemfit(mod))
},

#--------------------------------------------------------------------
# latent densities and covariates
density_EH = function(){
    mod <- fit(mirt(binary(), 1, dentype = 'EH', TOL = 1e-3, SE = TRUE, technical = quick,
                    verbose = FALSE))
    keep('EAP', fscores(mod, use_dentype_estimate = TRUE))
},
density_EHW = binary_case(dentype = 'EHW', TOL = 1e-3, technical = quick),
density_Davidian = binary_case(dentype = 'Davidian-4', TOL = 1e-2, technical = quick),
density_custom = function(){
    den <- function(obj, Theta) dnorm(Theta, obj@par[1], sqrt(obj@par[2]))
    grp <- createGroup(c(mu = 0, sigma2 = .5), c(FALSE, TRUE), den, nfact = 1, lbound = c(-Inf, 0))
    fit(mirt(expand.table(LSAT6), 1, 'Rasch', customGroup = grp, SE = TRUE, verbose = FALSE))
},
density_mixture = function(){
    dat <- rbind(binary(200, seed = 20), binary(200, seed = 21, shift = 1.5))
    mod <- fit(multipleGroup(dat, 1, itemtype = 'Rasch', dentype = 'mixture-2', SE = TRUE,
                             quadpts = 21, TOL = 1e-3, verbose = FALSE))
    keep('EAP', fscores(mod))
    keep('classes', fscores(mod, method = 'classify'))
},
latent_regression = function(){
    set.seed(4)
    covdata <- data.frame(x = rnorm(400), g = gl(2, 200))
    mod <- fit(mirt(binary(), 1, 'Rasch', covdata = covdata, formula = ~ x + g, SE = TRUE,
                    verbose = FALSE))
    keep('EAP', fscores(mod))
    keep('plausible', fscores(mod, plausible.draws = 2))
    keep('fixef', fixef(mod))
},
item_design = function(){
    dat <- binary()
    design <- data.frame(difficulty = factor(rep(c('easy', 'hard'), 4)), row.names = colnames(dat))
    fit(mirt(dat, 1, 'Rasch', itemdesign = design, item.formula = ~ 0 + difficulty, SE = TRUE,
             verbose = FALSE))
},

#--------------------------------------------------------------------
# other model functions
exploratory = function(){
    mod <- fit(mirt(binary(nfact = 2), 2, SE = TRUE, quadpts = 11, TOL = 1e-3, technical = quick,
                    verbose = FALSE))
    for(r in c('none', 'oblimin', 'varimax')){
        keep(paste('summary', r), summary(mod, rotate = r, verbose = FALSE))
        keep(paste('fscores', r), fscores(mod, rotate = r, quadpts = 11))
    }
    keep('coef rotated', coef(mod, rotate = 'oblimin'))
},
bfactor = function(){
    mod <- fit(bfactor(binary(nfact = 2), rep(1:2, each = 4), SE = TRUE, quadpts = 11, TOL = 1e-2,
                       technical = quick, verbose = FALSE))
    keep('EAP', fscores(mod, quadpts = 9))
    keep('pirt', coef(pirt(mod), simplify = TRUE))
    keep('pirt FA', pirt(mod, estimator = 'FA'))
},
multiple_group = function(){
    g <- two_groups()
    mod <- fit(multipleGroup(g$dat, 1, g$group, SE = TRUE, verbose = FALSE,
                             invariance = c('slopes', 'intercepts', 'free_means', 'free_var')))
    keep('EAP', fscores(mod))
    keep('M2', M2(mod))
    keep('itemfit', itemfit(mod))
    keep('residuals', residuals(mod, verbose = FALSE))
    keep('extract.group', coef(extract.group(mod, 2), simplify = TRUE))
    for(type in c('score', 'info', 'trace')) keep(paste('plot', type), plot(mod, type = type))
},
multiple_group_syntax = function(){
    g <- sci_groups()
    fit(multipleGroup(g$dat, 'F = 1-4
        CONSTRAINB = (1-3, a1)
        FREE [B] = (GROUP, MEAN_1)
        CONSTRAINB = (1-3, d1)', g$group, 'graded', SE = TRUE, SE.type = 'Louis', TOL = 1e-3,
        verbose = FALSE))
},
multiple_group_MHRM = function(){
    g <- two_groups(150)
    fit(multipleGroup(g$dat, 1, g$group, method = 'MHRM', draws = 50, SE = TRUE, verbose = FALSE,
                      technical = list(NCYCLES = 60, BURNIN = 30, SEMCYCLES = 20)))
},
mixedmirt_fixed = mixed_case(function(fit_mixed){
    mod <- fit_mixed(fixed = ~ 0 + items + x)
    keep('wald', wald(mod))
}),
mixedmirt_random = mixed_case(function(fit_mixed){
    mod <- fit_mixed(fixed = ~ 0 + items, random = ~ 1 | group)
    keep('randef', randef(mod, ndraws = 50, thin = 1))
}),
mixedmirt_latent_regression = mixed_case(function(fit_mixed)
    fit_mixed(fixed = ~ 0 + items, lr.fixed = ~ x, lr.random = ~ 1 | group)),
mdirt = function(){
    mod <- fit(mdirt(binary(), 2, SE = TRUE, verbose = FALSE))
    keep('EAP', fscores(mod))
    keep('residuals', residuals(mod, verbose = FALSE))
    set.seed(5)
    covdata <- data.frame(x = rnorm(400))
    fit(mdirt(binary(), 2, covdata = covdata, formula = ~ x, technical = quick, verbose = FALSE),
        'covariates')
    g <- two_groups(150)
    fit(mdirt(g$dat, 2, group = g$group, technical = quick, verbose = FALSE), 'groups')
},
fixedCalib = function(){
    dat <- binary(J = 10)
    old <- mirt(dat[1:200, 1:8], 1, verbose = FALSE)
    fit(fixedCalib(dat[201:400, ], 1, old, technical = list(NCYCLES = 60, warn = FALSE),
                   verbose = FALSE))
},

#--------------------------------------------------------------------
# functions for fitted models
scores = function(){
    mod <- mirt(Science, 1, verbose = FALSE)
    for(m in c('EAP', 'MAP', 'ML', 'WLE', 'EAPsum'))
        keep(m, fscores(mod, method = m, full.scores.SE = m != 'EAPsum'))
    keep('patterns', fscores(mod, response.pattern = rbind(c(1, 2, 3, 4), c(4, NA, 4, 4))))
    keep('table', fscores(mod, full.scores = FALSE))
    keep('plausible', fscores(mod, plausible.draws = 2))
    keep('reliability', c(empirical_rxx(fscores(mod, full.scores.SE = TRUE)), marginal_rxx(mod)))
    keep('RCI', RCI(mod, Science[1:3, ], Science[4:6, ]))
    keep('expected.responses', expected.responses(mod, fscores(mod)[1:5, , drop = FALSE],
                                                  Science[1:5, ]))
},
model_fit = function(){
    mod <- mirt(Science, 1, SE = TRUE, verbose = FALSE)
    mod2 <- mirt(Science, 1, 'Rasch', verbose = FALSE)
    for(s in c('S_X2', 'X2', 'G2', 'Zh', 'infit', 'PV_Q1'))
        keep(paste('itemfit', s), itemfit(mod, fit_stats = s, pv_draws = 3))
    keep('personfit', personfit(mod))
    for(type in c('M2*', 'C2')) keep(type, M2(mirt(binary(), 1, verbose = FALSE), type = type))
    for(type in c('LD', 'Q3', 'JSI', 'exp'))
        keep(paste('residuals', type), residuals(mod, type = type, verbose = FALSE))
    keep('anova', anova(mod2, mod))
    keep('wald', wald(mod))
    keep('estfun', estfun.AllModelClass(mod))
    keep('PLCI', PLCI.mirt(mod, parnum = 1:2))
    keep('lagrange', lagrange(mod2, 1:2))
    keep('boot.mirt', boot.mirt(mod2, R = 2, technical = list(warn = FALSE))$t)
    keep('DeltaMethod', DeltaMethod(function(p) p[1] / p[2], coef(mod)[[1]][1, 1:2], vcov(mod)[1:2, 1:2]))
},
item_and_test_functions = function(){
    mod <- mirt(Science, 1, SE = TRUE, verbose = FALSE)
    Theta <- matrix(-3:3)
    keep('testinfo', testinfo(mod, Theta))
    keep('expected.test', expected.test(mod, Theta))
    keep('probtrace', probtrace(mod, Theta))
    keep('areainfo', areainfo(mod, c(-2, 0)))
    keep('MDIFF', MDIFF(mod))
    keep('MDISC', MDISC(mod))
    keep('gen.difficulty', gen.difficulty(mod))
    keep('itemstats', itemstats(Science))
    for(type in c('score', 'info', 'SE', 'infoSE', 'trace', 'infotrace', 'itemscore', 'EAPsum'))
        keep(paste('plot', type), plot(mod, type = type))
    for(type in c('trace', 'info', 'score', 'threshold'))
        keep(paste('itemplot', type), itemplot(mod, 1, type = type))
    keep('itemplot CE', itemplot(mod, 1, CE = TRUE, CEdraws = 50))
},
DIF = function(){
    g <- two_groups(200)
    mod <- multipleGroup(g$dat[, 1:6], 1, g$group, SE = TRUE, verbose = FALSE,
                         invariance = c(colnames(g$dat)[1:3], 'free_means', 'free_var'))
    keep('add', DIF(mod, c('a1', 'd'), items2test = 4:6))
    keep('Wald', DIF(mod, c('a1', 'd'), items2test = 4:6, Wald = TRUE))
    keep('DRF', DRF(mod))
    keep('DRF draws', DRF(mod, draws = 20))
    keep('DTF', DTF(mod))
    keep('empirical_ES', empirical_ES(mod))
    keep('RMSD_DIF', RMSD_DIF(mod))
    keep('SIBTEST', SIBTEST(g$dat, g$group, 6:8))
},
DIF_drop = function(){
    g <- two_groups(200)
    mod <- multipleGroup(g$dat[, 1:6], 1, g$group, verbose = FALSE,
                         invariance = c('slopes', 'intercepts', 'free_means', 'free_var'))
    keep('drop', DIF(mod, c('a1', 'd'), items2test = 4:6, scheme = 'drop'))
    keep('sequential', DIF(mod, c('a1', 'd'), items2test = 4:6, scheme = 'drop_sequential',
                           max_run = 2))
},
# less common inputs to ESTIMATION()
rare_data_inputs = function(){
    dat <- lsat()
    keep('large return', mirt(dat, 1, large = 'return'))
    fit(mirt(dat, 1, large = mirt(dat, 1, large = 'return'), verbose = FALSE), 'large list')
    fit(mirt(dat, 1, large = TRUE, verbose = FALSE), 'large TRUE')
    fit(mirt(dat, 1, 'graded', technical = list(customK = rep(3L, 5)), verbose = FALSE), 'customK')
    fit(mirt(dat, 1, technical = list(zeroExtreme = TRUE), verbose = FALSE), 'zeroExtreme')
    dat[2:4, ] <- NA
    x <- data.frame(x = rep_len(c(-1, 0, 2), nrow(dat)))
    fit(mirt(dat, 1, covdata = x, formula = ~ x, verbose = FALSE), 'empty rows')
    g <- two_groups()
    g$group[3:9] <- NA
    fit(multipleGroup(g$dat, 1, g$group, invariance = c('slopes', 'intercepts', 'free_means'),
                      verbose = FALSE), 'missing groups')
    fit(multipleGroup(g$dat[-(3:9), ], 1, g$group[-(3:9)], verbose = FALSE,
                      itemtype = rbind(rep('2PL', 8), rep('Rasch', 8))), 'itemtype matrix')
},
survey_design = function(){
    dat <- binary()
    clusters <- rep(1:40, each = 10)
    fit(mirt(dat, 1, survey.clusters = clusters, SE = TRUE, verbose = FALSE), 'clusters')
    fit(mirt(dat, 1, survey.clusters = clusters, survey.strata = (clusters - 1) %/% 10,
             survey.weights = rep_len(c(.5, 1, 2), 400), survey.weights.type = 'sampling',
             SE = TRUE, verbose = FALSE), 'strata')
},
rare_estimation_options = function(){
    dat <- lsat()
    keep('plausible draws', mirt(dat, 1, method = 'MHRM', verbose = FALSE,
                                 technical = c(quick, plausible.draws = 2)))
    keep('EM arguments', mirt(dat, 1, Return_EMargs = TRUE, verbose = FALSE)$list$nfact)
    fit(mirt(dat, 1, method = 'MHRM', SE = TRUE, technical = c(quick, MHcand = 2),
             verbose = FALSE), 'MHcand')
    fit(mirt(dat, 1, SE = TRUE, technical = list(infoAsVcov = TRUE), verbose = FALSE), 'infoAsVcov')
    fit(mirt(dat, 1, TOL = 1e-9, SE = TRUE, technical = list(NCYCLES = 3), verbose = FALSE),
        'not converged')
    fit(mirt(dat, 1, technical = list(storeEtable = TRUE, storeEMhistory = TRUE),
             verbose = FALSE), 'stored tables')
    pars <- mirt(dat, 1, pars = 'values')
    pars$value[1] <- .5
    pars$est[2] <- FALSE
    fit(mirt(dat, 1, pars = pars, SE = TRUE, verbose = FALSE), 'supplied pars')
    keep('verbose', gsub('[0-9.]+', '', capture.output(mirt(dat, 1, SE = TRUE, verbose = TRUE))))
},
mdirt_structure = function(){
    theta <- as.matrix(expand.grid(A1 = 0:1, A2 = 0:1))
    fit(mdirt(binary(nfact = 2), 'A1 = 1-4\nA2 = 5-8', customTheta = theta,
              structure = ~ A1 + A2, technical = quick, verbose = FALSE))
},
simulation = function(){
    a <- matrix(c(1, 1.2, .8, 1))
    keep('2PL', simdata(a, matrix(c(0, 1, -1, .5)), 30, '2PL'))
    keep('graded', simdata(a, matrix(c(1.5, 0, -1.5), 4, 3, byrow = TRUE), 30, 'graded'))
    keep('gpcm', simdata(a, matrix(c(0, 1, .5), 4, 3, byrow = TRUE), 30, 'gpcm'))
    keep('nominal', simdata(a, matrix(c(0, 1, .5), 4, 3, byrow = TRUE), 30, 'nominal',
                            nominal = matrix(0:2, 4, 3, byrow = TRUE)))
}
)
