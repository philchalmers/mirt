test_that('named, reordered, and mixed entries match the positional form', {
    dat <- expand.table(LSAT7)
    positional <- "F = 1-5
        CONSTRAIN = (1-3, a1)
        PRIOR = (1-5, d, norm, 0, 2), (4, a1, lnorm, .2, .3)
        START = (5, a1, 1.5)
        LBOUND = (5, a1, 0.1)
        UBOUND = (5, a1, 3)
        FIXED = (5, a1)"
    named <- "F = 1-5
        CONSTRAIN = (items=1-3, parname=a1)
        PRIOR = (items=1-5, parname=d, prior=norm, mean=0, sd=2),
                (items=4, parname=a1, prior=lnorm, meanlog=.2, sdlog=.3)
        START = (items=5, parname=a1, value=1.5)
        LBOUND = (items=5, parname=a1, value=0.1)
        UBOUND = (items=5, parname=a1, value=3)
        FIXED = (items=5, parname=a1)"
    reordered <- "F = 1-5
        CONSTRAIN = (parname=a1, items=1-3)
        PRIOR = (sd=2, mean=0, prior=norm, parname=d, items=1-5),
                (prior=lnorm, sdlog=.3, meanlog=.2, items=4, parname=a1)
        START = (value=1.5, parname=a1, items=5)
        LBOUND = (value=0.1, items=5, parname=a1)
        UBOUND = (parname=a1, value=3, items=5)
        FIXED = (parname=a1, items=5)"
    mixed <- "F = 1-5
        CONSTRAIN = (1-3, parname=a1)
        PRIOR = (1-5, d, norm, sd=2, mean=0), (4, a1, lnorm, .2, sdlog=.3)
        START = (5, value=1.5, a1)
        LBOUND = (5, a1, val=0.1)
        UBOUND = (items=5, a1, 3)
        FIXED = (items=c(5), parname=a1)"
    partial <- "F = 1-5
        CONSTRAIN = (it=1-3, par=a1)
        PRIOR = (i=1-5, parn=d, pr=norm, m=0, s=2), (i=4, par=a1, pri=lnorm, me=.2, sd=.3)
        START = (i=5, pa=a1, v=1.5)
        LBOUND = (i=5, pa=a1, v=0.1)
        UBOUND = (i=5, pa=a1, v=3)
        FIXED = (i=5, pa=a1)"
    sv <- mirt(dat, positional, pars = 'values')
    for(syn in list(named, reordered, mixed, partial))
        expect_equal(mirt(dat, syn, pars = 'values'), sv)
    expect_equal(sv$value[sv$parname == 'a1'][5L], 1.5)
    expect_equal(sv$lbound[sv$parname == 'a1'][5L], 0.1)
    expect_equal(sv$prior.type[sv$parname == 'a1'][4L], 'lnorm')

    # the same constraints are applied when fitting
    mod <- mirt(dat, named, TOL = NaN)
    mod0 <- mirt(dat, positional, TOL = NaN)
    expect_equal(extract.mirt(mod, 'constrain'), extract.mirt(mod0, 'constrain'))
})

test_that('parsed entries are stored on the mirt.model object', {
    model <- mirt.model("F = 1-10
        CONSTRAIN = (1, 3, a1, a2), (items=c(2, 4-5), parname=a1)
        PRIOR = (items = 1-10, parname = d,
                 prior = beta, alpha = 2, beta = 3)
        COV = F*F")
    expect_equal(model$x[, 'Type'], c('F', 'CONSTRAIN', 'PRIOR', 'COV'))
    expect_equal(unname(model$x[3L, 'Parameters']), '(items=1-10,parname=d,prior=beta,alpha=2,beta=3)')
    expect_null(model$entries$F)
    expect_null(model$entries$COV)
    expect_equal(model$entries$CONSTRAIN[[1L]], list(items=c('1', '3'), parname=c('a1', 'a2')))
    expect_equal(model$entries$CONSTRAIN[[2L]], list(items=c('2', '4-5'), parname='a1'))
    expect_equal(model$entries$PRIOR[[1L]],
                 list(items='1-10', parname='d', prior='beta', alpha='2', beta='3'))
    out <- capture.output(print(model))
    expect_true(any(grepl('PRIOR: (items=1-10, parname=d, prior=beta, alpha=2, beta=3)', out,
                          fixed = TRUE)))

    # entry without brackets, and multi-line definitions
    model <- mirt.model("F = 1,2,
                             3-5
                         START = 2, a1,
                             1.5")
    expect_equal(model$x[, 'Parameters'], c('1,2,3-5', '2,a1,1.5'))
    expect_equal(model$entries$START[[1L]], list(items='2', parname='a1', value='1.5'))
})

test_that('item names, GROUP, and group-specific entries', {
    dat <- expand.table(LSAT7)
    model <- mirt.model("F = Item.1-Item.5
        PRIOR = (items=c(Item.1, Item.3-Item.4), parname=d, prior=norm, mean=0, sd=1)
        START = (items=GROUP, parname=COV_11, value=1.5)",
        itemnames = colnames(dat))
    expect_equal(model$entries$PRIOR[[1L]]$items, c('1', '3-4'))
    sv <- mirt(dat, model, pars = 'values')
    expect_equal(sv$prior.type[sv$parname == 'd'], c('norm', 'none', 'norm', 'norm', 'none'))
    expect_equal(sv$value[sv$parname == 'COV_11'], 1.5)
    sv2 <- mirt(dat, "F = 1-5
        PRIOR = (1, 3-4, d, norm, 0, 1)
        START = (GROUP, COV_11, 1.5)", pars = 'values')
    expect_equal(sv, sv2)

    group <- rep(c('G1', 'G2'), length.out = nrow(dat))
    sv <- multipleGroup(dat, "F = 1-5
        START [G2] = (items=1-2, parname=d, value=0.25)
        CONSTRAINB = (items=1-5, parname=a1)", group = group, pars = 'values')
    expect_equal(sv$value[sv$parname == 'd' & sv$group == 'G2'][1:2], c(0.25, 0.25))
    expect_true(all(sv$value[sv$parname == 'd' & sv$group == 'G1'][1:2] != 0.25))
})

test_that('syntax errors are reported by mirt.model()', {
    bad <- function(x) expect_error(mirt.model(paste0('F = 1-5\n', x)))
    expect_error(mirt.model("F = 1-5\nPRIOR = (items=1-5, p=d, prior=norm, mean=0, sd=1)"),
                 "ambiguous")
    expect_error(mirt.model("F = 1-5\nPRIOR = (1-5, d, norm, meanlog=0, sd=1)"),
                 "not used by prior 'norm'")
    expect_error(mirt.model("F = 1-5\nPRIOR = (items=1-5, d, norm, 0)"),
                 "argument 'sd' is missing")
    expect_error(mirt.model("F = 1-5\nPRIOR = (1-5, d, norm, mean=0, sd=1, 3)"),
                 "too many arguments")
    expect_error(mirt.model("F = 1-5\nSTART = (items=1-5, parname=d, value=1, value=2)"),
                 "more than once")
    expect_error(mirt.model("F = 1-5\nSTART = (items=1-5, parname=d, value=1, foo=2)"),
                 "no argument called 'foo'")
    expect_error(mirt.model("F = 1-5\nSTART = (items=1-5, parname=d, value=abc)"),
                 "must be a number")
    expect_error(mirt.model("F = 1-5\nFIXED = (items=1-5, parname=c(a1, d))"),
                 "only one parname")
    expect_error(mirt.model("F = 1-5\nPRIOR = (items=1-5, parname=d, prior=cauchy, 0, 1)"),
                 "not available")
    expect_error(mirt.model("F = 1-5\nSTART = (items=1-5, parname=d, value=)"),
                 "incomplete")
    expect_error(mirt.model("F = 1-5\nSTART = (items=c(1-5, parname=d, value=1)"),
                 "Unbalanced")
    bad("CONSTRAIN = (items=1-5)")
    expect_error(mirt(expand.table(LSAT7), "F = 1-5\nFIXED = (items=foo, parname=a1)",
                      pars = 'values'), "item 'foo' was not recognized")
})

test_that('documented short forms of the arguments stay unambiguous', {
    # partial names shown in the documentation must match exactly one argument; if a new
    # argument is added that breaks one of them, this test fails before release
    pformals <- unique(unlist(mirt:::mirt.model_prior_formals()))
    check <- function(keyword, short, full){
        formals <- mirt:::mirt.model_formals(keyword)
        allnames <- c(formals, if(keyword == 'PRIOR') pformals)
        expect_equal(sum(startsWith(allnames, short)), 1L, info = paste(keyword, short))
        expect_true(startsWith(full, short))
    }
    for(kw in c('CONSTRAIN', 'CONSTRAINB', 'FIXED', 'FREE', 'START', 'LBOUND', 'UBOUND', 'PRIOR')){
        check(kw, 'i', 'items')
        check(kw, 'par', 'parname')
    }
    for(kw in c('START', 'LBOUND', 'UBOUND')) check(kw, 'v', 'value')
    check('PRIOR', 'pr', 'prior')
    expect_equal(mirt:::syntax_match_names('s', c('mean', 'sd'), c('mean', 'sd'), 'PRIOR'), 'sd')
    expect_equal(mirt:::syntax_match_names('sd', c('meanlog', 'sdlog'), c('meanlog', 'sdlog'),
                                           'PRIOR'), 'sdlog')
    # an exact name of another prior's argument is never partially matched
    expect_true(is.na(mirt:::syntax_match_names('sd', 'items', c('items', 'sd', 'sdlog'), 'PRIOR')))
})

test_that("the old 'name' column of parameter tables is a deprecated alias", {
    dat <- expand.table(LSAT7)
    sv <- mirt(dat, 1, pars = 'values')
    expect_true(is(sv, 'mirt_values'))
    expect_true('parname' %in% names(sv))
    expect_false('name' %in% names(sv))
    assign('warned', FALSE, envir = mirt:::mirt_values_env)
    expect_warning(nm <- sv$name, "renamed to 'parname'")
    expect_equal(nm, sv$parname)
    # warned once per session
    expect_silent(nm <- sv[['name']])
    expect_equal(nm, sv$parname)
    expect_equal(sv[, 'name'], sv$parname)
    expect_equal(names(sv['name']), 'parname')
    expect_equal(names(sv[sv$est, c('item', 'name')]), c('item', 'parname'))
    expect_null(sv$not_a_column)

    # pars inputs saved with the old column name are accepted silently
    old <- as.data.frame(unclass(sv), stringsAsFactors = FALSE)
    names(old)[names(old) == 'parname'] <- 'name'
    old$value[old$name == 'd'] <- 0.5
    assign('warned', FALSE, envir = mirt:::mirt_values_env)
    expect_silent(mod2 <- mirt(dat, 1, pars = old, TOL = NaN, verbose = FALSE))
    sv2 <- mod2values(mod2)
    expect_equal(sv2$value[sv2$parname == 'd'], rep(0.5, 5))

    mod <- mirt(dat, 1, verbose = FALSE)
    mv <- mod2values(mod)
    expect_true(is(mv, 'mirt_values'))
    expect_equal(names(mv)[4L], 'parname')
})
