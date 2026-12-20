# Count data models: itemtype = 'poisson', 'rpcm', 'negbin', and 'cmp'

count_test_item <- function(cls, par, ncat){
    new(cls, par=par, est=rep(TRUE, length(par)), nfact=1L, ncat=as.integer(ncat),
        fixed.design=matrix(0), nfixedeffects=0, any.prior=FALSE, parnames=names(par))
}

test_that('count item derivatives', {
    Deriv <- mirt:::Deriv
    DerivTheta <- mirt:::DerivTheta
    dP <- mirt:::dP
    set.seed(1)
    Theta <- matrix(seq(-3, 3, length.out=9))
    items <- list(count_test_item('poisson', c(a1=.5, d=1), 12),
                  count_test_item('negbin', c(a1=.5, d=1, alpha=.3), 12),
                  count_test_item('negbin', c(a1=.5, d=1, alpha=0), 12),
                  count_test_item('cmp', c(a1=.5, d=1, log_nu=log(.6)), 12),
                  count_test_item('cmp', c(a1=.5, d=1, log_nu=log(2)), 12))
    for(x in items){
        dat <- matrix(rpois(9 * x@ncat, 3), 9, x@ncat)
        dat[, x@ncat] <- 0
        x@dat <- dat
        P <- probtrace(x, Theta)
        expect_equal(rowSums(P), rep(1, 9), tolerance=1e-10)
        LL <- function(p){ x@par <- p; sum(dat * log(probtrace(x, Theta))) }
        gr <- function(p){ x@par <- p; Deriv(x, Theta)$grad }
        d <- Deriv(x, Theta, estHess=TRUE)
        h <- 1e-6
        np <- length(x@par)
        numgrad <- sapply(seq_len(np), function(i){
            e <- numeric(np); e[i] <- h
            (LL(x@par + e) - LL(x@par)) / h
        })
        numhess <- sapply(seq_len(np), function(i){
            e <- numeric(np); e[i] <- h
            (gr(x@par + e) - gr(x@par)) / h
        })
        expect_equal(d$grad, numgrad, tolerance=1e-4)
        expect_equal(d$hess, numhess, tolerance=1e-4)
        dt <- DerivTheta(x, Theta)
        for(k in c(1L, 4L, x@ncat)){
            num <- (probtrace(x, Theta + h)[,k] - probtrace(x, Theta - h)[,k]) / (2 * h)
            expect_equal(as.vector(dt$grad[[k]]), num, tolerance=1e-5)
            num2 <- (probtrace(x, Theta + 1e-4)[,k] - 2 * P[,k] +
                         probtrace(x, Theta - 1e-4)[,k]) / 1e-8
            expect_equal(as.vector(dt$hess[[k]]), num2, tolerance=1e-4)
        }
        E <- function(p){ x@par <- p; expected.item(x, Theta) }
        numdP <- sapply(seq_len(np), function(i){
            e <- numeric(np); e[i] <- h
            (E(x@par + e) - E(x@par)) / h
        })
        expect_equal(unname(dP(x, Theta)), unname(numdP), tolerance=1e-4)
    }
})

test_that('count model estimation', {
    set.seed(1234)
    N <- 500
    theta <- rnorm(N)
    dat <- sapply(c(.5, 1, 1.5, 2), function(d) rnbinom(N, size=4, mu=exp(.4*theta + d)))
    colnames(dat) <- paste0('C', 1:4)

    rpcm <- mirt(dat, 1, 'rpcm', verbose=FALSE)
    expect_equal(logLik(rpcm), -4942.2024, tolerance=1e-4)
    expect_equal(as.vector(coef(rpcm, simplify=TRUE)$items),
                 c(1, 1, 1, 1, 0.5003, 0.9773, 1.463, 1.9291), tolerance=1e-3)
    expect_equal(as.vector(coef(rpcm, simplify=TRUE)$cov), 0.2635, tolerance=1e-3)

    pois <- mirt(dat, 1, 'poisson', verbose=FALSE)
    expect_equal(logLik(pois), -4926.5262, tolerance=1e-4)
    expect_equal(as.vector(coef(pois, simplify=TRUE)$items),
                 c(0.473, 0.4319, 0.4386, 0.6008, 0.5201, 1.0153, 1.4981, 1.8821), tolerance=1e-3)

    nb <- mirt(dat, 1, 'negbin', verbose=FALSE, SE=TRUE)
    expect_equal(logLik(nb), -4716.9395, tolerance=1e-4)
    expect_equal(as.vector(coef(nb, simplify=TRUE)$items),
                 c(0.5143, 0.4261, 0.4156, 0.4382, 0.4999, 1.0191, 1.5065, 1.9646,
                   0.196, 0.266, 0.1915, 0.2366), tolerance=1e-3)
    expect_true(all(is.finite(sqrt(diag(vcov(nb))))))
    irt <- coef(nb, IRTpars=TRUE, simplify=TRUE)$items
    expect_equal(colnames(irt), c('a', 'b', 'alpha'))
    expect_equal(irt[1, 'b'], -0.4999 / 0.5143, tolerance=1e-3)

    cmp <- mirt(dat, 1, 'cmp', verbose=FALSE)
    expect_equal(logLik(cmp), -4733.7708, tolerance=1e-4)
    expect_equal(as.vector(coef(cmp, simplify=TRUE)$items),
                 c(0.4978, 0.4073, 0.4224, 0.4406, 0.506, 1.024, 1.5038, 1.9619,
                   -0.5879, -0.9037, -0.8108, -1.2076), tolerance=1e-3)
    expect_equal(colnames(coef(cmp, IRTpars=TRUE, simplify=TRUE)$items), c('a', 'b', 'nu'))

    # nested models
    expect_true(anova(pois, nb)$logLik[2] > anova(pois, nb)$logLik[1])
    expect_true(anova(rpcm, pois)$logLik[2] > anova(rpcm, pois)$logLik[1])

    # scoring and post-estimation functions
    fs <- fscores(nb, method='WLE', full.scores.SE=TRUE)
    expect_null(attr(fs, 'failed2converge'))
    fs2 <- fscores(nb, method='EAP')
    expect_true(cor(fs[,1], fs2[,1]) > .95)
    ti <- testinfo(nb, matrix(c(-2, 0, 2)))
    expect_true(all(ti > 0) && all(diff(ti) > 0))
    E <- expected.item(extract.item(pois, 1), matrix(0))
    expect_equal(E, exp(coef(pois, simplify=TRUE)$items[1, 'd']), tolerance=1e-6)
})

test_that('count models at the Poisson boundary and with item designs', {
    set.seed(4321)
    N <- 500
    theta <- rnorm(N)
    dat <- sapply(c(1, 1.5, 2), function(d) rpois(N, exp(.3*theta + d)))
    colnames(dat) <- paste0('C', 1:3)
    # equidispersed data: alpha estimates go to the boundary of 0
    nb <- mirt(dat, 1, 'negbin', verbose=FALSE)
    pois <- mirt(dat, 1, 'poisson', verbose=FALSE)
    expect_true(all(coef(nb, simplify=TRUE)$items[, 'alpha'] < .02))
    expect_equal(logLik(nb), logLik(pois), tolerance=1e-3)

    # linear logistic-type model for the item intercepts
    rp <- mirt(dat, 1, 'rpcm', verbose=FALSE)
    mm <- mixedmirt(dat, model=1, itemtype='rpcm', fixed=~1+len,
                    itemdesign=data.frame(len=1:3), verbose=FALSE, SE=FALSE)
    cfs <- coef(mm)
    beta <- unname(cfs[[1]][1, c('(Intercept)', 'len')])
    expect_equal(beta[1] + beta[2] * 1:3, unname(coef(rp, simplify=TRUE)$items[, 'd']),
                 tolerance=.05)
    expect_equal(unname(cfs$GroupPars[1, 'COV_11']),
                 unname(coef(rp, simplify=TRUE)$cov[1]), tolerance=.05)
})

test_that('simdata with count items', {
    set.seed(1)
    dat <- simdata(matrix(.5, 3), matrix(c(0, 1, 2)), 2000, itemtype='poisson')
    expect_equal(unname(colMeans(dat)), exp(c(0, 1, 2) + .125), tolerance=.05)
    expect_true(all(dat >= 0 & dat == round(dat)))
    nb <- simdata(par.list=list(c(.4, 1, .5)), N=2000, itemtype='negbin')
    expect_true(var(nb[,1]) > 2 * mean(nb[,1]))
    cmp <- simdata(par.list=list(c(.2, 1.5, log(3))), N=2000, itemtype='cmp')
    expect_true(var(cmp[,1]) < mean(cmp[,1]))
    expect_error(simdata(matrix(.5), matrix(1), 10, itemtype='negbin'), 'par.list')

    mod <- mirt(simdata(matrix(.5, 4), matrix(c(0, 1, 1.5, 2)), 500, itemtype='poisson'), 1,
                'poisson', verbose=FALSE)
    sim <- simdata(model=mod)
    expect_equal(dim(sim), c(500L, 4L))
})
