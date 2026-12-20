test_that('AQEM unidimensional', {
    dat <- expand.table(LSAT7)
    mod0 <- mirt(dat, 1, quadpts = 121, SE = TRUE, verbose = FALSE)
    mod <- mirt(dat, 1, method = 'AQEM', SE = TRUE, verbose = FALSE)
    expect_equal(extract.mirt(mod, 'method'), 'AQEM')
    expect_equal(mod@Options$quadpts, 11)
    expect_equal(logLik(mod), logLik(mod0), tolerance = 1e-6)
    expect_equal(coef(mod, simplify = TRUE)$items, coef(mod0, simplify = TRUE)$items,
                 tolerance = 1e-3)
    expect_equal(sqrt(diag(vcov(mod))), sqrt(diag(vcov(mod0))), tolerance = 1e-3)
    expect_output(print(mod), 'adaptive Gauss-Hermite')

    # posterior mode adaptation, and few nodes
    mod2 <- mirt(dat, 1, method = 'AQEM', technical = list(AQ_type = 'mode'), verbose = FALSE)
    expect_equal(logLik(mod2), logLik(mod0), tolerance = 1e-6)
    mod3 <- mirt(dat, 1, method = 'AQEM', quadpts = 5, verbose = FALSE)
    expect_equal(logLik(mod3), logLik(mod0), tolerance = 1e-4)

    # numerical SEs on the adapted grids
    modR <- mirt(dat, 1, method = 'AQEM', SE = TRUE, SE.type = 'Richardson', verbose = FALSE)
    expect_equal(sqrt(diag(vcov(modR))), sqrt(diag(vcov(mod0))), tolerance = 1e-3)

    # missing data and 3PL
    set.seed(1)
    dd <- as.matrix(dat)
    dd[sample(length(dd), 300)] <- NA
    expect_equal(logLik(mirt(dd, 1, method = 'AQEM', verbose = FALSE)),
                 logLik(mirt(dd, 1, quadpts = 121, verbose = FALSE)), tolerance = 1e-6)

    # post-estimation functions use their own fixed grids
    expect_equal(M2(mod)$M2, M2(mod0)$M2, tolerance = 1e-3)
    expect_equal(itemfit(mod)$S_X2, itemfit(mod0)$S_X2, tolerance = 1e-2)
})

test_that('AQEM multidimensional and multiple groups', {
    mod0 <- mirt(Science, 2, quadpts = 61, verbose = FALSE)
    mod <- mirt(Science, 2, method = 'AQEM', verbose = FALSE)
    expect_equal(logLik(mod), logLik(mod0), tolerance = 1e-6)

    set.seed(12)
    a <- matrix(rlnorm(10, .2, .3))
    d <- matrix(rnorm(10))
    dat <- rbind(simdata(a, d, 400, itemtype = '2PL'),
                 simdata(a, d, 400, itemtype = '2PL', mu = .5, sigma = matrix(1.5)))
    group <- rep(c('G1', 'G2'), each = 400)
    inv <- c('slopes', 'intercepts', 'free_means', 'free_var')
    mg0 <- multipleGroup(dat, 1, group, invariance = inv, quadpts = 121, verbose = FALSE)
    mg <- multipleGroup(dat, 1, group, invariance = inv, method = 'AQEM', verbose = FALSE)
    expect_equal(logLik(mg), logLik(mg0), tolerance = 1e-6)
    expect_equal(coef(mg, simplify = TRUE)$G2$means, coef(mg0, simplify = TRUE)$G2$means,
                 tolerance = 1e-3)
})

test_that('fscores with adaptive quadrature', {
    mod <- mirt(Science, 2, verbose = FALSE)
    fs0 <- fscores(mod, full.scores.SE = TRUE, quadpts = 101)
    fs <- fscores(mod, full.scores.SE = TRUE, AQ = TRUE)
    expect_equal(unclass(fs), unclass(fs0), tolerance = 1e-4, ignore_attr = TRUE)
    acov0 <- fscores(mod, return.acov = TRUE, quadpts = 101)
    acov <- fscores(mod, return.acov = TRUE, AQ = TRUE)
    expect_equal(unlist(acov), unlist(acov0), tolerance = 1e-4)
    expect_error(fscores(mod, method = 'MAP', AQ = TRUE))
})

test_that('AQEM unsupported inputs', {
    dat <- expand.table(LSAT7)
    expect_error(mirt(dat, 1, method = 'AQEM', dentype = 'EH', verbose = FALSE))
    expect_error(mirt(dat, 1, method = 'AQEM', quadpts = 1, verbose = FALSE))
    expect_error(mirt(dat, 1, method = 'AQEM', SE = TRUE, SE.type = 'crossprod', verbose = FALSE))
    expect_error(mirt(dat, mirt.model('F1 = 1-5\nF2 = 1-5\n(F1*F2) = 1-5'), method = 'AQEM',
                      verbose = FALSE))
})
