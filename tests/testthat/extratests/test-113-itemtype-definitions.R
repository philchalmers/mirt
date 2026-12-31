# itemtypes are added with a class, the ProbTrace() and InitItem() methods, and define_itemtype().
# The other methods have defaults
definitions <- mirt:::itemtype_definitions
define <- mirt:::define_itemtype
env <- environment()

setClass('new2PL', contains='AllItemsClass', where=env)
setMethod(mirt:::ProbTrace, signature(x='new2PL', Theta='matrix'), function(x, Theta){
    nfact <- ncol(Theta)
    P <- as.vector(plogis(Theta %*% x@par[seq_len(nfact)] + x@par[nfact + 1L]))
    P <- pmin(pmax(P, 1e-10), 1 - 1e-10)
    cbind(1 - P, P)
}, where=env)
setMethod(mirt:::InitItem, signature(x='new2PL'), function(x, item){
    par <- c(setNames(item$slopes, paste0('a', seq_len(item$nfact))), d=item$intercepts)
    mirt:::set_pars(x, par=par, est=c(item$est_slopes, TRUE))
}, where=env)
define('new2PL', ncat=2L)

dat <- expand.table(LSAT7)

test_that('a new itemtype can be estimated', {
    expect_true('new2PL' %in% mirt:::Valid_iteminputs())
    expect_true('new2PL' %in% mirt:::Use_R_ProbTrace())
    expect_error(define('new2PL'), 'already defined')

    mod <- mirt(dat, 1, itemtype='new2PL', verbose=FALSE)
    mod2 <- mirt(dat, 1, verbose=FALSE)
    expect_equal(logLik(mod), logLik(mod2), tolerance=1e-6)
    expect_equal(coef(mod, simplify=TRUE)$items[, c('a1', 'd')],
                 coef(mod2, simplify=TRUE)$items[, c('a1', 'd')], tolerance=1e-2)
    expect_equal(fscores(mod, method='EAP'), fscores(mod2, method='EAP'), tolerance=1e-2)
    expect_equal(fscores(mod, method='MAP'), fscores(mod2, method='MAP'), tolerance=1e-2)
    expect_equal(M2(mod), M2(mod2), tolerance=1e-2)
    expect_equal(itemfit(mod)$S_X2, itemfit(mod2)$S_X2, tolerance=1e-2)
    expect_equal(extract.mirt(mod, 'CFI'), extract.mirt(mod2, 'CFI'), tolerance=1e-3)

    # with other itemtypes, and more than one factor
    mixed <- mirt(dat, 1, itemtype=c('new2PL', '2PL', '3PL', 'new2PL', '2PL'), TOL=NaN)
    expect_equal(extract.mirt(mixed, 'itemtype'), c('new2PL', '2PL', '3PL', 'new2PL', '2PL'))
    model <- 'F1 = 1-3
              F2 = 3-5'
    mod <- mirt(dat, model, itemtype='new2PL', TOL=NaN)
    mod2 <- mirt(dat, model, TOL=NaN)
    expect_equal(logLik(mod), logLik(mod2), tolerance=1e-10)
})

test_that('default methods', {
    mod <- mirt(dat, 1, itemtype='new2PL', TOL=NaN)
    mod2 <- mirt(dat, 1, itemtype='2PL', TOL=NaN)
    item <- extract.item(mod, 1)
    item2 <- extract.item(mod2, 1)
    Theta <- matrix(seq(-2, 2, length.out=9))
    expect_equal(mirt:::ExtractLambdas(item), mirt:::ExtractLambdas(item2), ignore_attr=TRUE)
    expect_equal(iteminfo(item, Theta), iteminfo(item2, Theta), tolerance=1e-4)
    set.seed(1)
    new <- mirt:::GenRandomPars(item)
    expect_equal(names(new@par), names(item@par))
    expect_true(all(new@par[new@est] != item@par[item@est]))
    null <- mirt:::set_null_model(item)
    expect_equal(unname(null@par[1]), 0)
    expect_equal(unname(null@est), c(FALSE, TRUE))
    expect_output(show(item), 'new2PL')
})

rm('new2PL', envir=definitions)
removeMethod(mirt:::ProbTrace, signature(x='new2PL', Theta='matrix'), where=env)
removeMethod(mirt:::InitItem, signature(x='new2PL'), where=env)
removeClass('new2PL', where=env)

test_that('checks of the itemtypes', {
    expect_error(mirt(dat, 1, itemtype='new2PL', verbose=FALSE), 'Unknown itemtype')
    # name of a class, not of an itemtype
    expect_error(mirt(dat, 1, itemtype='fivePL', verbose=FALSE), 'Unknown itemtype')
    expect_error(mirt(dat, 2, itemtype='5PL', verbose=FALSE), 'unidimensional')
})

test_that('every itemtype has a complete definition', {
    all_itemtypes <- mirt:::Valid_iteminputs()
    expect_true(all(vapply(all_itemtypes, function(x)
        all(vapply(mirt:::itemtype_definition(x)$class, isVirtualClass, NA) == FALSE), NA)))
    # a constructor other than the default, which is an error
    classes <- unique(unlist(lapply(all_itemtypes, function(x) mirt:::itemtype_definition(x)$class)))
    for(class in classes)
        expect_false(selectMethod(mirt:::InitItem, class)@defined[[1L]] == 'AllItemsClass', info=class)
    # one C++ code for each class, and one class for each code
    codes <- unlist(lapply(all_itemtypes, function(x){
        def <- mirt:::itemtype_definition(x)
        if(length(def$compiled)) setNames(def$itemclass, def$class)
    }))
    codes <- codes[!duplicated(paste(names(codes), codes))]
    expect_false(anyDuplicated(names(codes)) > 0)
    expect_false(anyDuplicated(codes) > 0)
    null <- mirt:::null_itemtypes(all_itemtypes)
    expect_true(all(null[!is.na(null)] %in% all_itemtypes))
})

itemdesign <- data.frame(x=c(0, 1, 0, 1, 1))

test_that('itemdesign and fixed effects', {
    fit <- function(itemtype, ...)
        mirt(dat, 1, itemtype=itemtype, itemdesign=itemdesign, item.formula=~ x, verbose=FALSE, ...)
    for(itemtype in c('5PL', 'CLL', 'ULL', 'gpcmIRT', 'rsm', 'grsmIRT', 'PCgraded', 'ggum',
                      'spline', 'monospline', 'btmspline', 'monopoly', 'mcm', 'lca', 'ideal', 'alm', 'ghcm'))
        expect_error(fit(itemtype), 'does not currently support the itemdesign input',
                     info=itemtype)

    # the formulas must name the traits (see also the MLTM in test-18)
    for(itemtype in c('PC1PL', 'PC2PL', 'PC3PL'))
        expect_error(fit(itemtype), 'one formula for each latent trait', info=itemtype)

    # the same model for two categories
    mod <- fit('2PL', TOL=NaN)
    sv <- mod2values(mod)
    sv$value[sv$parname == '(Intercept)'] <- .5
    sv$value[sv$parname == 'x'] <- 1
    LL <- logLik(fit('2PL', pars=sv, TOL=NaN))
    expect_true(LL != logLik(mod))
    for(itemtype in c('graded', 'gpcm', 'nominal', 'btm', 'sequential', 'gsequential')){
        sv <- fit(itemtype, pars='values')
        sv$value[sv$parname == '(Intercept)'] <- .5
        sv$value[sv$parname == 'x'] <- 1
        expect_equal(logLik(fit(itemtype, pars=sv, TOL=NaN)), LL, tolerance=1e-6, info=itemtype)
    }

    covdata <- data.frame(z=rep_len(c(-1, 0, 1), nrow(dat)))
    values <- function(itemtype)
        mixedmirt(dat, covdata, 1, fixed=~ 0 + items + z, itemtype=itemtype, pars='values')
    for(itemtype in c('5PL', 'CLL', 'gpcmIRT', 'ggum', 'sequential'))
        expect_error(values(itemtype), 'does not currently support fixed effects in mixedmirt',
                     info=itemtype)
    # these do not inherit the bounds of the item parameters
    sv <- values('alm')
    expect_true(all(sv$lbound[sv$parname == 'z'] == -Inf))
    expect_true(all(sv$lbound[sv$parname == 'a1'] == 1e-4))
})

test_that('estimated bounds do not start at 0 and 1', {
    bounds <- function(sv, name) sv$value[sv$parname == name]
    sv <- mirt(dat, 1, itemtype='5PL', pars='values')
    expect_equal(bounds(sv, 'g'), rep(.15, 5))
    expect_equal(bounds(sv, 'u'), rep(.85, 5))
    # fixed at 0 and 1, unless specified
    sv <- mirt(dat, 'F = 1-5
                     FIXED = (1-5, g), (1-5, u)
                     START = (1, g, .1)', itemtype='5PL', pars='values')
    expect_equal(bounds(sv, 'g'), c(.1, 0, 0, 0, 0))
    expect_equal(bounds(sv, 'u'), rep(1, 5))
    sv <- mirt(dat, 'F = 1-5
                     FREE = (1, g)', itemtype='2PL', pars='values')
    expect_equal(bounds(sv, 'g'), c(.15, 0, 0, 0, 0))

    # recovers the bounds of simulated data
    set.seed(1)
    N <- 5000
    theta <- matrix(rnorm(N))
    P <- .2 + .7 * plogis(2 * theta[,1])^2
    simdat <- cbind(simdata(matrix(rep(1.5, 9)), matrix(seq(-2, 2, length.out=9)), itemtype='2PL',
                            Theta=theta), as.integer(runif(N) < P))
    colnames(simdat) <- paste0('Item_', 1:10)
    mod <- mirt(simdat, 'F = 1-10
                         PRIOR = (10, logS, norm, 0, .5)', itemtype=c(rep('2PL', 9), '5PL'),
                verbose=FALSE)
    cfs <- coef(mod)$Item_10[1,]
    expect_equal(unname(cfs[c('g', 'u')]), c(.2, .9), tolerance=.1)
    Theta <- matrix(seq(-3, 3))
    expect_equal(probtrace(extract.item(mod, 10), Theta)[,2], .2 + .7 * plogis(2 * Theta[,1])^2,
                 tolerance=.05, ignore_attr=TRUE)
})
