library(mirt)

# intercepts with opposite signs in the population
set.seed(4)
dat <- simdata(matrix(1, 8), c(1, -1, .5, -.5, 0, 0, 1, 1), 1500, itemtype='2PL')
sv <- mirt(dat, 1, pars='values')
ds <- sv$parnum[sv$parname == 'd'][1:2]
tech <- list(nconstrain=list(ds))
se <- function(x) sqrt(diag(vcov(x)))
mod <- mirt(dat, 1, technical=tech, SE=TRUE, TOL=1e-6, verbose=FALSE)

test_that('standard errors agree with nconstrain', {
    for(type in c('Richardson', 'Louis', 'Fisher')){
        x <- mirt(dat, 1, technical=tech, SE=TRUE, SE.type=type, TOL=1e-6, verbose=FALSE)
        expect_equal(se(x), se(mod), tolerance=.02, info=type)
    }
    for(type in c('sandwich', 'crossprod')){
        x <- mirt(dat, 1, technical=tech, SE=TRUE, SE.type=type, TOL=1e-6, verbose=FALSE)
        expect_equal(se(x), se(mod), tolerance=.06, info=type)
    }
    qmc <- mirt(dat, 1, technical=tech, SE=TRUE, method='QMCEM', TOL=1e-5, verbose=FALSE)
    expect_equal(se(qmc), se(mod), tolerance=.01)
    # the item with the negative of the parameter
    cfs <- coef(mod, IRTpars=TRUE, printSE=TRUE)[[2L]]
    a <- cfs['par', 'a']; d <- -extract.mirt(mod, 'parvec')[2L]
    pick <- c(3L, 2L)
    V <- vcov(mod)[pick, pick] * matrix(c(1, -1, -1, 1), 2)
    g <- c(d / a^2, -1 / a)
    expect_equal(cfs['SE', 'b'], sqrt(c(g %*% V %*% g)), tolerance=1e-4)
})

test_that('other estimation methods and refits use nconstrain', {
    est <- mod2values(mod)
    expect_equal(est$value[ds[2L]], -est$value[ds[1L]])
    expect_true(all(est$const == 'none'))
    expect_equal(est$nconst[ds], c('1', '1'))
    refit <- mirt(dat, 1, pars=est, technical=list(warn=FALSE), verbose=FALSE)
    expect_equal(logLik(refit), logLik(mod), tolerance=1e-6)
    expect_equal(extract.mirt(refit, 'nest'), extract.mirt(mod, 'nest'))
    set.seed(1)
    mhrm <- mirt(dat, 1, method='MHRM', technical=tech, draws=10, verbose=FALSE)
    d <- mod2values(mhrm)$value[ds]
    expect_equal(d[2L], -d[1L])
    expect_equal(d[1L], est$value[ds[1L]], tolerance=.03)
    # case-wise scores sum to 0 at the maximum
    expect_equal(max(abs(colSums(estfun.AllModelClass(mod)))), 0, tolerance=.1)
    pl <- PLCI.mirt(mod, parnum=ds[2L])
    z <- qnorm(.975) * se(mod)[2L]
    expect_equal(unname(unlist(pl[c('lower_2.5', 'upper_97.5')])),
                 unname(est$value[ds[2L]] + c(-z, z)), tolerance=.01)
})

test_that('latent means with opposite signs', {
    set.seed(1)
    group <- rep(c('a', 'b'), each=750)
    Theta <- matrix(rnorm(1500, ifelse(group == 'a', .5, -.5)))
    dat2 <- simdata(matrix(1, 8), c(1, -1, .5, -.5, 0, 0, 1, 1), itemtype='2PL', Theta=Theta)
    inv <- c('slopes', 'intercepts')
    sv <- multipleGroup(dat2, 1, group, invariance=inv, pars='values')
    pick <- sv$parname == 'MEAN_1'
    sv$est[pick] <- TRUE
    sv$value[pick] <- c(.1, -.1)
    x <- multipleGroup(dat2, 1, group, invariance=inv, pars=sv, verbose=FALSE,
                       technical=list(nconstrain=list(sv$parnum[pick])))
    # the same model as one with a free mean in the second group
    free <- multipleGroup(dat2, 1, group, invariance=c(inv, 'free_means'), verbose=FALSE)
    expect_equal(logLik(x), logLik(free), tolerance=1e-6)
    expect_equal(M2(x)$X2, M2(free)$X2, tolerance=1e-3)
})
