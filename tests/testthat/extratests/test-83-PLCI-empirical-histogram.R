test_that('PLCI.mirt() requires a standardized empirical histogram', {
    set.seed(1)
    dat <- simdata(matrix(rep(1.2, 8)), matrix(seq(-1, 1, length.out = 8)), 500, itemtype = '2PL')
    mod <- mirt(dat, 1, dentype = 'EH', verbose = FALSE, technical = list(warn = FALSE))
    expect_error(PLCI.mirt(mod, parnum = 2), 'EHW')
    group <- rep(c('g1', 'g2'), 250)
    mod <- multipleGroup(dat, 1, group, dentype = 'EH', invariance = colnames(dat),
                         verbose = FALSE, technical = list(warn = FALSE))
    expect_error(PLCI.mirt(mod, parnum = 2), 'EHW')

    mod <- mirt(dat, 1, dentype = 'EHW', verbose = FALSE, technical = list(warn = FALSE))
    ci <- PLCI.mirt(mod, parnum = 2, verbose = FALSE)
    expect_true(ci$lower_conv && ci$upper_conv)
    expect_true(ci$lower_2.5 < ci$value && ci$value < ci$upper_97.5)
    expect_true(ci$upper_97.5 - ci$lower_2.5 < 1)
})
