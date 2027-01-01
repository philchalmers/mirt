library(mirt)

test_that('expected information for latent means and variances', {
    se <- function(x) sqrt(diag(vcov(x)))
    set.seed(1)
    a <- matrix(rlnorm(6, .2, .2)); d <- matrix(rnorm(6))
    dat <- rbind(simdata(a, d, 1000, itemtype='2PL'),
                 simdata(a, d, 1000, itemtype='2PL', mu=.4, sigma=matrix(1.4)))
    group <- rep(c('A', 'B'), each=1000)
    inv <- c('slopes', 'intercepts', 'free_means', 'free_var')
    oakes <- multipleGroup(dat, 1, group, invariance=inv, SE=TRUE, TOL=1e-6, verbose=FALSE)
    fisher <- multipleGroup(dat, 1, group, invariance=inv, SE=TRUE, SE.type='Fisher', TOL=1e-6,
                            verbose=FALSE)
    expect_equal(se(fisher), se(oakes), tolerance=.05)

    # Rasch model with a free variance
    dat <- simdata(matrix(1, 6), d, 2000, itemtype='2PL')
    oakes <- mirt(dat, 1, 'Rasch', SE=TRUE, TOL=1e-6, verbose=FALSE)
    fisher <- mirt(dat, 1, 'Rasch', SE=TRUE, SE.type='Fisher', TOL=1e-6, verbose=FALSE)
    expect_equal(se(fisher), se(oakes), tolerance=.05)
})
