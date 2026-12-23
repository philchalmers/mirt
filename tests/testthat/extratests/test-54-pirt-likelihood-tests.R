test_that('likelihood-based tests are refused for pirt() models', {
    set.seed(1234)
    a <- cbind(1.5, c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1))
    dat <- simdata(a, seq(-1, 1, length.out=6), 1000, itemtype='2PL')
    group <- rep(c('G1', 'G2'), each=500)
    mod <- bfactor(dat, rep(1:2, each=3), quadpts=15, TOL=1e-3, verbose=FALSE,
                   technical=list(warn=FALSE))
    pmod <- pirt(mod)
    pmod2 <- pirt(mod, model='F = 1-6
                              CONSTRAIN = (1-6, a1)')
    umod <- mirt(dat, 1, 'Rasch', verbose=FALSE)
    umod2 <- mirt(dat, 1, verbose=FALSE)
    msg <- 'not appropriate for pirt'

    # refused wherever the pirt() model appears
    expect_error(anova(pmod), msg)
    expect_error(anova(pmod2, pmod), msg)
    expect_error(anova(umod, pmod), msg)
    expect_error(anova(pmod, umod2), msg)
    expect_error(anova(umod, umod2, pmod), msg)
    expect_error(boot.LR(pmod2, pmod, R=2), msg)
    slopes <- with(mod2values(pmod), parnum[parname == 'a1'])
    expect_error(lagrange(pmod, slopes[1]), msg)
    expect_error(PLCI.mirt(pmod, parnum=slopes[1]), msg)
    expect_true(all(is.finite(coef(pmod)[[1]][c('CI_2.5', 'CI_97.5'), 'a1'])))

    # multiple-group models
    mgmod <- bfactor(dat, rep(1:2, each=3), group=group, invariance=colnames(dat),
                     quadpts=15, TOL=1e-3, verbose=FALSE, technical=list(warn=FALSE))
    pmg <- pirt(mgmod, invariance=colnames(dat))
    expect_error(anova(pmg), msg)
    expect_error(lagrange(pmg, slopes[1]), msg)

    # Wald tests remain available
    L <- matrix(0, 1, ncol(vcov(pmod)))
    L[1, match(paste0('a1.', slopes[1:2]), colnames(vcov(pmod)))] <- c(1, -1)
    expect_true(is.finite(wald(pmod, L)$W))

    # ordinary models are unaffected
    expect_equal(nrow(anova(umod)), 1L)
    expect_true(is.finite(anova(umod, umod2)$X2[2]))
    expect_equal(nrow(anova(umod, umod2, mod)), 3L)
    expect_true(is.finite(lagrange(umod, slopes[1])$X2))
})
