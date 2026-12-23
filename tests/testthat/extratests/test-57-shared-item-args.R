# the older separate arguments and item_args give the same model
same_fit <- function(...) expect_equal(..., tolerance=1e-10)
vals <- function(...) mirt(..., pars='values')
old <- function(...) suppressMessages(mirt(...))

test_that('guess, upper, and monopoly.k', {
    dat <- expand.table(LSAT7)
    expect_identical(names(formals(mirt))[1:4], c('data', 'model', 'itemtype', 'item_args'))
    sv <- vals(dat, 1, item_args=list(guess=.1, upper=c(1, 1, 1, .9, .9)))
    expect_equal(sv$value[sv$parname == 'g'], rep(.1, 5))
    expect_equal(sv$value[sv$parname == 'u'], c(1, 1, 1, .9, .9))
    mod <- mirt(dat, 1, item_args=list(guess=.1), verbose=FALSE)
    mod_old <- old(dat, 1, guess=.1, verbose=FALSE)
    same_fit(coef(mod), coef(mod_old))
    same_fit(logLik(mod), logLik(mod_old))
    expect_identical(extract.mirt(mod, 'item_args'), extract.mirt(mod_old, 'item_args'))

    # single items replace the shared value
    sv <- vals(dat, 1, item_args=list(guess=.1, Item.2=list(guess=.3), Item.4=list(upper=.8)))
    expect_equal(sv$value[sv$parname == 'g'], c(.1, .3, .1, .1, .1))
    expect_equal(sv$value[sv$parname == 'u'], c(1, 1, 1, .8, 1))
    # items can share the name of a setting
    dat2 <- dat
    colnames(dat2)[2] <- 'guess'
    sv <- vals(dat2, 1, item_args=list(guess=list(guess=.3)))
    expect_equal(sv$value[sv$parname == 'g'], c(0, .3, 0, 0, 0))

    ks <- function(sv) as.vector(table(factor(sv$item, colnames(Science))[grepl('alpha', sv$parname)]))
    expect_equal(ks(vals(Science, 1, 'monopoly', item_args=list(monopoly.k=2))), rep(2, 4))
    expect_equal(ks(vals(Science, 1, 'monopoly', item_args=list(Work=list(monopoly.k=3)))),
                 c(1, 3, 1, 1))
})

test_that('gpcm_mats and rating scale blocks', {
    mats <- rep(list(matrix(c(0:3, 1, 0, 0, 0), 4, 2)), 4)
    mats[3] <- list(NULL)
    sv <- vals(Science, 2, 'gpcm', item_args=list(gpcm_mats=mats))
    same_fit(sv, old(Science, 2, 'gpcm', gpcm_mats=mats, pars='values'))
    by_item <- lapply(setNames(mats, colnames(Science))[-3], function(x) list(gpcm_mats=x))
    same_fit(sv, vals(Science, 2, 'gpcm', item_args=by_item))

    for(it in c('grsm', 'rsm')){
        nm <- paste0(it, '.block')
        blocks <- c(1, 1, 2, 2)
        args <- setNames(list(blocks), nm)
        mod <- mirt(Science, 1, it, item_args=args, verbose=FALSE, TOL=1e-3)
        one <- mirt(Science, 1, it, verbose=FALSE, TOL=1e-3)
        mod_old <- suppressMessages(do.call(mirt, c(list(Science, 1, it, verbose=FALSE, TOL=1e-3), args)))
        same_fit(coef(mod), coef(mod_old))
        expect_gt(extract.mirt(mod, 'nest'), extract.mirt(one, 'nest'))
        expect_equal(extract.mirt(mod, nm), blocks)
        items <- lapply(setNames(blocks, colnames(Science))[3:4],
                        function(b) setNames(list(b), nm))
        same_fit(coef(mod), coef(mirt(Science, 1, it, item_args=items, verbose=FALSE, TOL=1e-3)))
    }
})

test_that('shared and item-specific options combine, and other functions accept them', {
    ia <- list(guess=.2, Comfort=list(link='probit'), Work=list(link='cloglog'))
    mod <- mirt(Science, 1, 'sequential', item_args=ia, verbose=FALSE, TOL=NaN)
    expect_equal(extract.mirt(mod, 'item_args'), ia)

    dat <- expand.table(LSAT7)
    group <- rep(c('A', 'B'), length.out=nrow(dat))
    mg <- multipleGroup(dat, 1, group, item_args=list(guess=.1), verbose=FALSE,
                        invariance=c('slopes', 'intercepts'))
    sv <- mod2values(mg)
    expect_equal(sv$value[sv$parname == 'g'], rep(.1, 10))
    expect_identical(mirt:::refit_settings(mg)$item_args, list(guess=.1))
    bf <- bfactor(dat, c(1, 1, 2, 2, 2), item_args=list(guess=.1), verbose=FALSE, TOL=NaN)
    expect_equal(unname(coef(bf, simplify=TRUE)$items[, 'g']), rep(.1, 5))
})

test_that('deprecation messages and errors', {
    dat <- expand.table(LSAT7)
    reset <- function() assign('shown', NULL, envir=mirt:::item_args_env)
    reset()
    expect_message(mirt(dat, 1, guess=.1, upper=.9, pars='values'),
                   "'guess', 'upper' as separate arguments is deprecated")
    expect_no_message(mirt(dat, 1, guess=.1, pars='values'))    # once per session
    expect_message(mirt(Science, 1, 'monopoly', monopoly.k=2, pars='values'), 'monopoly.k')
    reset()
    expect_no_message(mirt(dat, 1, guess=.1, pars='values', technical=list(message=FALSE)))
    expect_no_message(mirt(dat, 1, item_args=list(guess=.1), pars='values'))
    expect_message(multipleGroup(dat, 1, rep(c('A', 'B'), length.out=nrow(dat)), guess=.1,
                                 pars='values'), 'deprecated')

    expect_error(mirt(dat, 1, '2PL', .1), 'item_args must be a list')
    expect_error(vals(dat, 1, item_args=list(guess=c(.1, .2))), 'one value per item')
    expect_error(vals(dat, 1, item_args=list(gues=.1)), 'do not match')
    expect_error(vals(dat, 1, item_args=list(Item.1=list(guess=c(.1, .2)))), 'single value')
    expect_error(vals(Science, 1, 'gpcm', item_args=list(gpcm_mats=list(diag(4)))), 'per item')
})
