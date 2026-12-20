test_that('simdata supports every itemtype', {
    set.seed(1)
    N <- 200
    a <- matrix(c(.8, 1, 1.2))
    a1 <- matrix(1, 3)
    d1 <- matrix(c(-.5, 0, .5))
    d3 <- matrix(c(1, 0, -1), 3, 3, byrow=TRUE)
    nK <- function(dat) unname(apply(dat, 2L, function(x) length(unique(x))))

    for(it in c('Rasch', '1PL', '2PL', '3PL', '3PLu', '4PL', 'CLL', 'dich'))
        expect_equal(nK(simdata(a, d1, N, it, guess=.1)), rep(2, 3), info=it)
    expect_equal(nK(simdata(a, -abs(d1) - .1, N, 'ideal')), rep(2, 3))
    for(it in c('graded', 'sequential', 'Tutz', 'grsm', 'grsmIRT', 'gpcmIRT', 'rsm', 'ULL', 'rating'))
        expect_equal(nK(simdata(a, d3, N, it)), rep(4, 3), info=it)
    expect_equal(nK(simdata(a1, cbind(0, d3), N, 'Rasch')), rep(4, 3))
    expect_equal(nK(simdata(a, cbind(0, d3), N, 'gpcm')), rep(4, 3))
    nom <- matrix(0:3, 3, 4, byrow=TRUE)
    expect_equal(nK(simdata(a, cbind(0, d3), N, 'nominal', nominal=nom)), rep(4, 3))
    expect_equal(nK(simdata(a, cbind(d1, 0, d3[,1:2]), N, '3PLNRM', guess=.1,
                            nominal=cbind(NA, nom[,1:3]))), rep(4, 3))
    expect_equal(nK(simdata(a, matrix(c(0, .5, 0, -.5), 3, 4, byrow=TRUE), N, 'mcm',
                            nominal=matrix(c(-1, 0, 3, .5), 3, 4, byrow=TRUE))), rep(3, 3))
    a2 <- cbind(a, rev(a))
    for(it in c('PC1PL', 'PC2PL', 'PC3PL'))
        expect_equal(nK(simdata(a2, cbind(d1, d1) + 1, N, it)), rep(2, 3), info=it)
    expect_equal(nK(simdata(a2, cbind(d3[,1:2], d3[,1:2]) + 2, N, 'PCgraded')), rep(3, 3))
    expect_equal(nK(simdata(a, d1, N, 'ggum', t=d3)), rep(4, 3))
    for(it in mirt:::Luo2001Set())
        expect_equal(nK(simdata(a1, d1, N, it, rho=matrix(1:2, 3, 2, byrow=TRUE))), rep(3, 3),
                     info=it)
    expect_equal(nK(simdata(a2, itemtype='lca', N=N, lca_cats=2)), rep(2, 3))

    # itemtypes that need par.list
    pl <- rep(list(c(a1=1, d=0, g=.1, u=.9, logS=log(2))), 3)
    expect_equal(nK(simdata(par.list=pl, N=N, itemtype='5PL')), rep(2, 3))
    pl <- rep(list(c(omega=0, xi1=1, xi2=0, xi3=-1, alpha1=.1, tau1=-1)), 3)
    expect_equal(nK(simdata(par.list=pl, N=N, itemtype='monopoly')), rep(4, 3))
    pl <- rep(list(c(-3, -1, 1, 3)), 3)
    expect_equal(nK(simdata(par.list=pl, N=N, itemtype='spline')), rep(2, 3))
    pl <- rep(list(c(-3, .5, .5, .5)), 3)
    expect_equal(nK(simdata(par.list=pl, N=N, itemtype='monospline')), rep(2, 3))
    pl <- rep(list(c(-1, 1, 0, 2)), 3)
    expect_equal(nK(simdata(par.list=pl, itemtype='lca', Theta=diag(2)[rep(1:2, N/2), ])),
                 rep(3, 3))

    # user-defined items
    P.old2PL <- function(par, Theta, ncat){
        P1 <- 1 / (1 + exp(-par[1] * (Theta - par[2])))
        cbind(1-P1, P1)
    }
    x <- createItem('old2PL', par=c(a=.5, b=-2), est=c(TRUE, TRUE), P=P.old2PL)
    dat <- simdata(a, d1, N, c('old2PL', '2PL', '2PL'), customItems=list(old2PL=x))
    expect_equal(nK(dat), rep(2, 3))

    # informative errors
    expect_error(simdata(a, d1, N, 'foo'), 'Unknown itemtype')
    expect_error(simdata(a, d1, N, '5PL'), 'par.list')
    expect_error(simdata(a, matrix(c(0, 1, -1), 3, 3, byrow=TRUE), N, 'grsm'), 'decreasing')
})

test_that('simdata par.list reproduces the trace lines of fitted items', {
    set.seed(2)
    a <- matrix(c(.8, 1, 1.2, 1.5, .7, 1.1))
    d3 <- matrix(c(1, 0, -1), 6, 3, byrow=TRUE)
    Theta <- matrix(seq(-3, 3, length.out=13))
    roundtrip <- function(dat, itemtype, model = 1, Theta = Theta, ...){
        mod <- mirt(dat, model, itemtype=itemtype, verbose=FALSE, TOL=NaN, ...)
        cfs <- coef(mod)
        pl <- lapply(seq_len(ncol(dat)), function(i) cfs[[i]]['par', ])
        sim <- simdata(par.list=pl, itemtype=itemtype, Theta=Theta, returnList=TRUE)
        for(i in seq_len(ncol(dat)))
            expect_equal(unname(probtrace(extract.item(mod, i), Theta)),
                         unname(mirt:::ProbTrace(sim$itemobjects[[i]], Theta)),
                         tolerance=1e-8, info=paste(itemtype[1], i))
    }
    dat <- simdata(a, d3[,1], 1000, '2PL')
    for(it in c('2PL', '3PL', '4PL', '5PL', 'CLL', 'ideal', 'spline', 'monospline'))
        roundtrip(dat, rep(it, 6), Theta=Theta)
    dat <- simdata(a, d3, 1000, 'graded')
    for(it in c('graded', 'grsm', 'gpcm', 'gpcmIRT', 'rsm', 'nominal', 'sequential', 'Tutz',
                'monopoly', 'ggum', 'hcm', 'galm'))
        roundtrip(dat, rep(it, 6), Theta=Theta)
    roundtrip(dat, rep('2PLNRM', 6), Theta=Theta, key=rep(0, 6))
    roundtrip(dat, rep('mcm', 6), Theta=Theta, key=rep(1, 6))
    roundtrip(dat, rep('ULL', 6), Theta=exp(Theta))
    Theta2 <- cbind(Theta, rev(Theta))
    model <- mirt.model('F1 = 1-6
                         F2 = 1-6')
    roundtrip(simdata(cbind(a, a), cbind(d3[,1], d3[,1]), 1000, 'PC2PL'),
              rep('PC2PL', 6), model=model, Theta=Theta2)
    roundtrip(dat, rep('PCgraded', 6), model=model, Theta=Theta2)
})

test_that('simdata ULL and model inputs', {
    set.seed(3)
    dat <- simdata(matrix(1, 4), matrix(c(1, 0, -1), 4, 3, byrow=TRUE), 500, 'ULL',
                   returnList=TRUE)
    expect_true(all(dat$Theta > 0))
    mod <- mirt(dat$data, 1, 'ULL', verbose=FALSE, TOL=NaN)
    sim <- simdata(model=mod, N=100)
    expect_equal(dim(sim), c(100, 4))
})
