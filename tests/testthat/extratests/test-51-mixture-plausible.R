test_that('plausible values for mixture models', {
    dat <- expand.table(LSAT7)
    set.seed(1)
    mod <- multipleGroup(dat, 1, dentype='mixture-2', verbose=FALSE)
    pis <- extract.mirt(mod, 'pis')
    smod <- mod
    class(smod) <- 'SingleGroupClass'
    post <- mirt:::mixture_posterior(smod, pis=pis)

    # posterior class probabilities match the 'classify' scores
    cls <- fscores(mod, method='classify', verbose=FALSE)
    expect_equal(unname(post$pclass), unname(cls), tolerance=1e-6)

    # mixing the class-conditional moments gives back the EAP and its SE
    eap <- fscores(mod, full.scores.SE=TRUE, verbose=FALSE)
    mu <- post$pclass[,1] * post$mus[[1]][,1] + post$pclass[,2] * post$mus[[2]][,1]
    m2 <- post$pclass[,1] * (post$covs[[1]][,1,1] + post$mus[[1]][,1]^2) +
        post$pclass[,2] * (post$covs[[2]][,1,1] + post$mus[[2]][,1]^2)
    expect_equal(mu, unname(eap[,1]), tolerance=1e-6)
    expect_equal(sqrt(m2 - mu^2), unname(eap[,2]), tolerance=1e-6)

    # draws have the right shape and are reproducible with set.seed()
    set.seed(10)
    pv <- fscores(mod, method='plausible', verbose=FALSE)
    expect_equal(dim(pv), c(nrow(dat), 1L))
    set.seed(10)
    expect_equal(fscores(mod, plausible.draws=1, verbose=FALSE), pv)
    pvs <- fscores(mod, plausible.draws=3, verbose=FALSE)
    expect_equal(length(pvs), 3L)
    expect_error(fscores(mod, plausible.draws=2, plausible.type='MH', verbose=FALSE),
                 'normal')
})

test_that('plausible values for multidimensional mixture models', {
    set.seed(1234)
    a <- matrix(c(1,1,1,0,0,0, 0,0,0,1,1,1), 6)
    dat <- simdata(a, matrix(0, 6), 800, '2PL')
    mod <- multipleGroup(dat, 'F1 = 1-3
                              F2 = 4-6', dentype='mixture-2', verbose=FALSE)
    pv <- fscores(mod, plausible.draws=2, verbose=FALSE)
    expect_equal(dim(pv[[1]]), c(800L, 2L))
    expect_equal(colnames(pv[[1]]), c('F1', 'F2'))
})
