# Louis' method and Oakes' method both give the observed information matrix
expect_louis <- function(fit){
    expect_equal(vcov(fit('Louis')), vcov(fit('Oakes')), tolerance = 1e-3)
    expect_equal(vcov(fit('sandwich.Louis')), vcov(fit('sandwich')), tolerance = 2e-2)
}

test_that('Louis SEs with free latent parameters', {
    set.seed(4)
    a <- matrix(rep(1.2, 5))
    d <- seq(-1, 1, length.out = 5)
    dat <- rbind(simdata(a, d, 400, itemtype = '2PL'), simdata(a, d, 400, itemtype = '2PL', mu = .4))
    group <- rep(c('g1', 'g2'), each = 400)
    expect_louis(function(SE.type)
        mirt(dat, 1, 'Rasch', SE = TRUE, SE.type = SE.type, TOL = 1e-6, verbose = FALSE))
    expect_louis(function(SE.type)
        multipleGroup(dat, 1, group = group, invariance = c(colnames(dat), 'free_means', 'free_var'),
                      SE = TRUE, SE.type = SE.type, TOL = 1e-6, verbose = FALSE))
})

test_that('Louis SEs for bfactor() models', {
    set.seed(4)
    a <- cbind(1.5, rep(c(1, 0), each = 4), rep(c(0, 1), each = 4))
    dat <- simdata(a, seq(-1, 1, length.out = 8), 800, itemtype = '2PL')
    expect_louis(function(SE.type)
        bfactor(dat, rep(1:2, each = 4), SE = TRUE, SE.type = SE.type, quadpts = 15, verbose = FALSE))
})
