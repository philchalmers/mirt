test_that('plausible values of latent class models have one class per person', {
    set.seed(1)
    dat <- expand.table(LSAT6)
    dat[1, ] <- NA
    for(nclass in 1:3){
        mod <- suppressWarnings(mdirt(dat, nclass, verbose=FALSE))
        fs <- suppressWarnings(fscores(mod))
        draws <- suppressWarnings(fscores(mod, plausible.draws=400))
        expect_length(draws, 400)
        expect_equal(dim(draws[[1]]), dim(fs))
        expect_true(all(sapply(draws, function(x) all(rowSums(x[-1, , drop=FALSE]) == 1))))
        expect_true(all(is.na(draws[[1]][1, ])))
        # the draws follow the class probabilities
        proportions <- Reduce(`+`, draws) / 400
        expect_lt(max(abs(colMeans(proportions[-1, , drop=FALSE] - fs[-1, , drop=FALSE]))), .005)
        expect_lt(max(abs(proportions - fs), na.rm=TRUE), .12)
    }

    # multiple groups
    mod <- mdirt(dat[-1, ], 2, group=rep(c('G1', 'G2'), length.out=999), verbose=FALSE)
    draw <- fscores(mod, plausible.draws=1)[[1]]
    expect_true(all(rowSums(draw) == 1))
})
