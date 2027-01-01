library(mirt)

a <- matrix(1.2, 8); d <- seq(-1, 1, length.out=8)
bands <- function(x) as.vector(table(cut(rowSums(x), c(-1, 1, 3, 5, 8))) / nrow(x))

test_that('simdata() uses the latent regression of the fitted model', {
    set.seed(1)
    X <- data.frame(x=rnorm(800))
    Theta <- matrix(1.5 * X$x + rnorm(800))
    dat <- simdata(a, d, itemtype='2PL', Theta=Theta)
    mod <- mirt(dat, 1, '2PL', covdata=X, formula = ~ x, verbose=FALSE, technical=list(warn=FALSE))
    sim <- simdata(model=mod)
    expect_equal(dim(sim), dim(dat))
    expect_equal(cor(rowSums(sim), X$x), cor(rowSums(dat), X$x), tolerance=.1)
    sim <- simdata(model=mod, N=10000)
    expect_equal(nrow(sim), 10000)
    expect_equal(var(rowSums(sim)), var(rowSums(dat)), tolerance=.1)
    # replaced by a normal density
    sim <- simdata(model=mod, N=1000, mu=5, sigma=matrix(.01))
    expect_gt(min(rowSums(sim)), 4)
})

test_that('simdata() uses latent densities that are not normal', {
    set.seed(2)
    N <- 1500
    Theta <- matrix(rnorm(N, sample(c(-1.5, 1.5), N, TRUE), .4))
    dat <- simdata(a, d, itemtype='2PL', Theta=Theta)
    for(dentype in c('EHW', 'Davidian-4')){
        mod <- mirt(dat, 1, '2PL', dentype=dentype, verbose=FALSE, TOL=.001,
                    technical=list(warn=FALSE))
        sim <- simdata(model=mod, N=20000)
        expect_lt(max(abs(bands(sim) - bands(dat))), .035)
    }
    # density supplied by the user
    den <- function(obj, Theta) dnorm(Theta, obj@par[1], 1)[,1]
    grp <- createGroup(par=c(mu=0), est=TRUE, den=den, nfact=1)
    dat <- simdata(a, d, N, itemtype='2PL', mu=.7)
    mod <- mirt(dat, 1, 'Rasch', customGroup=grp, verbose=FALSE,
                technical=list(warn=FALSE))
    sim <- simdata(model=mod, N=10000)
    expect_equal(mean(sim), mean(dat), tolerance=.05)
    expect_error(simdata(model=mod, N=100, mu=0), 'must both be supplied')
})
