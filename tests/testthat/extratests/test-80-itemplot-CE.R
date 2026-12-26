test_that('itemplot() confidence envelopes contain the estimated curves', {
    set.seed(1)
    J <- 6
    a <- cbind(rep(c(1.3, 0), each = 3), rep(c(0, 1.3), each = 3))
    dat <- simdata(a, matrix(c(1, -1), J, 2, byrow = TRUE), 400, itemtype = 'graded')
    mod1 <- mirt(dat, 1, SE = TRUE, verbose = FALSE)
    p <- itemplot(mod1, 2, type = 'trace', CE = TRUE, CEdraws = 200)
    curves <- probtrace(extract.item(mod1, 2), seq(-6, 6, length.out = 200))
    upper <- matrix(p$panel.args.common$upper, ncol = 3)
    lower <- matrix(p$panel.args.common$lower, ncol = 3)
    expect_true(all(lower <= curves + .02 & curves <= upper + .02))
    expect_true(all(upper >= lower) && max(upper - lower) > .05)
    p <- itemplot(mod1, 2, type = 'info', CE = TRUE, CEdraws = 200)
    info <- iteminfo(extract.item(mod1, 2), seq(-6, 6, length.out = 200))
    expect_true(all(p$panel.args.common$lower <= info + .02 &
                        info <= p$panel.args.common$upper + .02))

    # two latent traits
    mod2 <- mirt(dat, 'F1 = 1-3
                       F2 = 4-6', SE = TRUE, quadpts = 11, verbose = FALSE)
    for(type in c('trace', 'info', 'score'))
        expect_s3_class(itemplot(mod2, 2, type = type, CE = TRUE, CEdraws = 50), 'trellis')
})
