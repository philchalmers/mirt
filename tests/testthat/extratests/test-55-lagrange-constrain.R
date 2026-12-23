test_that('lagrange() releases parameters from equality constraints', {
    set.seed(42)
    dat <- simdata(matrix(c(1, 1, 1, 1.3, 1)), matrix(c(-1, -.5, 0, .5, 1)), 2000, '2PL')
    fit <- function(syntax) mirt(dat, paste0('F = 1-5', syntax), verbose=FALSE, TOL=1e-7)
    mod <- fit('\nCONSTRAIN = (1-5, a1)')
    a1 <- with(mod2values(mod), parnum[parname == 'a1'])
    out <- lagrange(mod, list(a1[4], a1[1:3], a1[4:5], a1, a1[1:4]))
    expect_equal(out$df, c(1, 3, 2, 4, 4))

    # close to the LR tests of the same hypotheses
    LR <- c(anova(mod, fit('\nCONSTRAIN = (1-3, 5, a1)'))$X2[2],
            anova(mod, fit('\nCONSTRAIN = (4-5, a1)'))$X2[2],
            anova(mod, fit('\nCONSTRAIN = (1-3, a1)'))$X2[2],
            anova(mod, fit(''))$X2[2])
    expect_equal(out$X2[1:4], LR, tolerance=.15)

    # freeing all members is the same hypothesis as freeing all but one
    expect_equal(out$X2[4], out$X2[5], tolerance=1e-3)

    # same tests when the constraints are not supplied through the syntax
    mod2 <- mirt(dat, 1, constrain=list(a1), verbose=FALSE, TOL=1e-7)
    expect_equal(lagrange(mod2, list(a1[4], a1))$X2, out$X2[c(1, 4)], tolerance=1e-3)
})

test_that('lagrange() DIF tests do not depend on which group is freed', {
    set.seed(42)
    a <- matrix(c(1, 1.2, .8, 1.5)); d <- matrix(c(-.5, 0, .5, 1)); d2 <- d
    d2[1] <- d[1] + .3
    dat <- rbind(simdata(a, d, 2000, '2PL'), simdata(a, d2, 2000, '2PL', mu=.3))
    group <- rep(c('G1', 'G2'), each=2000)
    items <- colnames(dat)
    fit <- function(invariance, model=1)
        multipleGroup(dat, model, group=group, verbose=FALSE, TOL=1e-8,
                      invariance=c(invariance, 'free_means', 'free_var'))
    mod <- fit(items)
    v <- mod2values(mod)
    pn <- lapply(c('G1', 'G2'), function(g)
        v$parnum[v$item == items[1] & v$group == g & v$parname %in% c('a1', 'd')])
    out <- lagrange(mod, pn)
    expect_equal(out$X2[1], out$X2[2], tolerance=1e-3)
    expect_equal(out$X2[1], anova(mod, fit(items[-1]))$X2[2], tolerance=.1)

    # the same model through CONSTRAINB
    modB <- fit('', 'F = 1-4\nCONSTRAINB = (1-4, a1), (1-4, d)')
    expect_equal(lagrange(modB, pn)$X2, out$X2, tolerance=1e-3)
})
