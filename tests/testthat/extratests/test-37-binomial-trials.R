# Binomial trials models (Spray, 1990): itemtype = 'btm' and 'btmspline'

check_item_derivs <- function(x, Theta){
    x@dat <- matrix(rpois(nrow(Theta) * x@ncat, 4), nrow(Theta), x@ncat)
    d <- mirt:::Deriv(x, Theta, estHess=TRUE)
    expect_equal(d$grad, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=Theta),
                 tolerance=1e-6)
    expect_equal(d$hess, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=Theta,
                                                gradient=FALSE), tolerance=1e-5)
    dt <- mirt:::DerivTheta(x, Theta)
    nd <- mirt:::numDeriv_DerivTheta(x, Theta)
    expect_equal(dt$grad, nd$grad, tolerance=1e-6)
    expect_equal(dt$hess, nd$hess, tolerance=1e-5)
    expect_equal(mirt:::dP(x, Theta), mirt:::numDeriv_dP(x, Theta), tolerance=1e-6)
}

simBTM <- function(N, n, a, d, seed){
    set.seed(seed)
    theta <- rnorm(N)
    dat <- sapply(seq_along(n), function(j) rbinom(N, n[j], plogis(a[j] * theta + d[j])))
    colnames(dat) <- paste0('Item', seq_along(n))
    dat
}

test_that('btm and btmspline analytic derivatives match numerical derivatives', {
    set.seed(1)
    dat <- simBTM(200, n=c(4, 6, 3), a=c(1, 1.2, .8), d=c(0, .5, -.5), seed=1)
    mod <- mirt(dat, 1, 'btm', TOL=NaN, verbose=FALSE)
    x <- extract.item(mod, 2)
    x@par <- c(1.3, -.4)
    check_item_derivs(x, matrix(seq(-3, 3, length.out=7)))

    mod2 <- mirt(dat, 2, 'btm', TOL=NaN, verbose=FALSE)
    x <- extract.item(mod2, 2)
    x@par <- c(1.1, .6, -.4)
    check_item_derivs(x, as.matrix(expand.grid(seq(-2, 2, 1), seq(-2, 2, 1))))

    for(fun in c('bs', 'iSpline')){
        sargs <- list(Item2=list(fun=fun, df=5))
        mod <- mirt(dat, 1, 'btmspline', spline_args=sargs, verbose=FALSE, TOL=NaN)
        x <- extract.item(mod, 2)
        x@par <- x@par + seq(-.5, .5, length.out=length(x@par))
        # avoid the interior knots, where the third derivative of the basis jumps
        check_item_derivs(x, matrix(seq(-2.7, 2.9, length.out=7)))
    }
})

test_that('btm recovers parameters and uses counts of successes as categories', {
    n <- c(5, 5, 10, 10, 3, 8, 6, 12)
    a <- c(.9, 1.1, .8, 1.5, 1.1, .8, 1.1, 1.2)
    d <- c(.4, -.2, 1, .3, -.4, -1.5, .8, 0)
    dat <- simBTM(3000, n=n, a=a, d=d, seed=10)
    mod <- mirt(dat, 1, 'btm', verbose=FALSE, SE=TRUE)
    expect_true(extract.mirt(mod, 'converged'))
    expect_equal(extract.mirt(mod, 'K'), n + 1)
    cfs <- coef(mod, simplify=TRUE)$items
    expect_true(max(abs(cfs[, 'a1'] - a)) < .2)
    expect_true(max(abs(cfs[, 'd'] - d)) < .15)
    expect_equal(as.numeric(logLik(mod)), -38806.08, tolerance=1e-4)

    irt <- coef(mod, IRTpars=TRUE, printSE=TRUE)
    expect_equal(unname(irt[[3]]['par', 'b']), -cfs[3, 'd'] / cfs[3, 'a1'], tolerance=1e-8)
    expect_true(all(is.finite(irt[[3]]['SE', ])))

    # trace lines are binomial probabilities
    Theta <- matrix(c(-1, 0, 2))
    P <- probtrace(extract.item(mod, 5), Theta)
    p <- plogis(cfs[5, 'a1'] * Theta[,1] + cfs[5, 'd'])
    expect_equal(unname(P), t(sapply(p, function(pp) dbinom(0:3, 3, pp))), tolerance=1e-10)

    fs <- fscores(mod, method='EAP')
    expect_true(cor(fs[,1], rowSums(dat)) > .9)
    expect_true(all(iteminfo(extract.item(mod, 4), Theta) > 0))
})

test_that('btm keeps unobserved counts and supports declaring the number of attempts', {
    dat <- simBTM(500, n=c(12, 5, 4), a=c(1, 1, 1), d=c(-2.5, 0, .5), seed=20)
    dat <- cbind(dat, Item4=rbinom(500, 1, .5))
    dat[dat[,1] == 3, 1] <- 2 # count of 3 never observed
    dat[,2] <- pmax(dat[,2], 1) # count of 0 never observed
    it <- c('btm', 'btm', 'btm', '2PL')
    mod <- mirt(dat, 1, it, verbose=FALSE)
    expect_equal(extract.mirt(mod, 'K'), c(max(dat[,1]) + 1, 6, 5, 2))
    expect_equal(unname(mod@Data$mins), c(0, 0, 0, 0))
    mod2 <- mirt(dat, 1, it, verbose=FALSE, technical=list(customK=c(13, 6, 5, 2)))
    expect_equal(extract.mirt(mod2, 'K'), c(13, 6, 5, 2))
    expect_true(extract.mirt(mod2, 'converged'))
    sim <- simdata(model=mod2, N=50)
    expect_true(all(sim[,1] <= 12 & sim[,1] >= 0))
    neg <- dat[,1:3]
    neg[1L, 3L] <- -1
    expect_error(mirt(neg, 1, 'btm', verbose=FALSE),
                 'non-negative counts')

    g <- rep(c('a', 'b'), 250)
    mg <- multipleGroup(dat, 1, group=g, itemtype=it, verbose=FALSE,
                        invariance=c('slopes', 'intercepts', 'free_means', 'free_var'))
    expect_true(extract.mirt(mg, 'converged'))
})

test_that('btmspline nests btm and supports monotone splines', {
    dat <- simBTM(2000, n=c(6, 6, 8, 4, 10), a=c(1, 1.3, .8, 1.1, .9),
                  d=c(0, .5, -.5, 1, -1), seed=30)
    mod <- mirt(dat, 1, 'btm', verbose=FALSE)
    ms <- mirt(dat, 1, c('btmspline', rep('btm', 4)), verbose=FALSE)
    # the default cubic B-spline basis spans a linear logit, so btmspline cannot fit worse
    expect_true(logLik(ms) > logLik(mod) - .01)
    expect_equal(extract.mirt(ms, 'nest'), 4 + 4 * 2)

    mi <- mirt(dat, 1, c('btmspline', rep('btm', 4)), verbose=FALSE,
               spline_args=list(Item1=list(fun='iSpline', df=4)))
    Theta <- matrix(seq(-4, 4, length.out=101))
    E <- expected.item(extract.item(mi, 1), Theta)
    expect_true(all(diff(E) > 0))
    fs <- fscores(ms, method='EAP')
    expect_true(cor(fs[,1], rowSums(dat)) > .9)
    expect_error(mirt(dat, 2, 'btmspline', verbose=FALSE), 'Multidimensional')
})
