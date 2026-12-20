# MHRM: latent variance with a start far above the solution and informative items

test_that('MHRM latent variance does not diverge from a distant start', {
    set.seed(1)
    N <- 1000
    theta <- rnorm(N, sd=.5)
    dat <- sapply(c(-1, 0, 1), function(d) rbinom(N, 10, plogis(theta + d)))
    colnames(dat) <- paste0('T', 1:3)
    model <- 'F = 1-3
              START = (1-3, a1, 1)
              FIXED = (1-3, a1)
              FREE = (GROUP, COV_11)'
    em <- mirt(dat, model, 'btm', verbose=FALSE)
    mh <- mirt(dat, model, 'btm', verbose=FALSE, method='MHRM')
    expect_equal(unname(coef(mh, simplify=TRUE)$cov[1]),
                 unname(coef(em, simplify=TRUE)$cov[1]), tolerance=.05)
    expect_equal(coef(mh, simplify=TRUE)$items[, 'd'],
                 coef(em, simplify=TRUE)$items[, 'd'], tolerance=.02)
})

test_that('MHRM.pd_step', {
    H <- matrix(c(2, 0, 0, -3), 2)
    g <- c(1, -1)
    expect_equal(mirt:::MHRM.pd_step(H, g), c(1/2, -1/3))
    H <- matrix(c(4, 1, 1, 3), 2)
    expect_equal(mirt:::MHRM.pd_step(H, g), as.vector(solve(H, g)))
})
