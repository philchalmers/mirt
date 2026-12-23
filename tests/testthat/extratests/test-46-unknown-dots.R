test_that('unused arguments in ... give a warning', {
    dat <- expand.table(LSAT7)
    expect_warning(mirt(dat, 1, sv = 1, verbose = FALSE), "not used by mirt\\(\\).*'sv'")
    expect_warning(mirt(dat, 1, quadpoints = 21, verbose = FALSE), "'quadpoints'")
    # hints for misspelled names and technical options
    expect_warning(mirt(dat, 1, itemtpye = 'Rasch', verbose = FALSE), "did you mean 'itemtype'")
    expect_warning(mirt(dat, 1, NCYCLES = 10, verbose = FALSE), "technical = list\\(NCYCLES")
    # reported once, not once per run
    group <- rep(c('G1', 'G2'), 500)
    w <- capture_warnings(multipleGroup(dat, 1, group = group, foo = 1, nruns = 2, verbose = FALSE))
    expect_equal(sum(grepl("multipleGroup\\(\\).*'foo'", w)), 1L)
    expect_warning(bfactor(dat, c(1,1,1,2,2), foo = 1, verbose = FALSE, TOL = .1), "bfactor\\(\\).*'foo'")
    expect_warning(mdirt(dat, 2, foo = 1, verbose = FALSE), "mdirt\\(\\).*'foo'")
    # can be turned off like the other estimation warnings
    expect_no_warning(mirt(dat, 1, sv = 1, verbose = FALSE, technical = list(warn = FALSE)))
})

test_that('used arguments in ... do not give a warning', {
    dat <- expand.table(LSAT7)
    group <- rep(c('G1', 'G2'), 500)
    expect_no_warning(mirt(dat, 1, theta_lim = c(-4, 4), parprior = NULL, customItems = NULL,
                           verbose = FALSE))
    expect_no_warning(mod <- multipleGroup(dat, 1, group = group, SE = TRUE, SE.type = 'Oakes',
                                           quadpts = 31, TOL = 1e-4, technical = list(NCYCLES = 500),
                                           invariance = c(colnames(dat), 'free_means', 'free_var'),
                                           verbose = FALSE))
    # plot() inputs given to DIF() are not passed to the refitted models
    expect_no_warning(DIF(mod, 'd', scheme = 'drop', items2test = 1, facet_items = FALSE,
                          main = 'title', verbose = FALSE))
    expect_no_warning(lagrange(mod, 2))
})
