test_that('simdata advances the random number state', {
    a <- matrix(rep(1, 10)); d <- matrix(rep(0, 10))
    N <- 5000
    Theta <- matrix(0, N)

    # Theta supplied, so all draws come from the C++ response sampler
    set.seed(1)
    seed <- .Random.seed
    dat <- simdata(a, d, itemtype='2PL', Theta=Theta)
    expect_false(identical(seed, .Random.seed))
    u <- runif(N)
    expect_lt(max(abs(cor(u, dat))), .08)

    # same stream as drawing the uniforms in R (one per response, item by item)
    set.seed(1)
    U <- matrix(runif(N * 10), N)
    expect_equal(unname(dat), (U > .5) + 0, ignore_attr=TRUE)
    expect_identical(runif(N), u)

    # back-to-back data sets are independent
    set.seed(2)
    dat1 <- simdata(a, d, itemtype='2PL', Theta=Theta)
    dat2 <- simdata(a, d, itemtype='2PL', Theta=Theta)
    expect_false(identical(dat1, dat2))
    expect_lt(max(abs(cor(dat1, dat2))), .08)

    # reproducible, including when .Random.seed is restored by hand
    set.seed(3)
    seed <- .Random.seed
    dat1 <- simdata(a, d, itemtype='2PL', Theta=Theta)
    invisible(runif(5))
    assign('.Random.seed', seed, envir=globalenv())
    expect_identical(simdata(a, d, itemtype='2PL', Theta=Theta), dat1)
})

test_that('simdata with prob.list and fitted models advances the random number state', {
    set.seed(4)
    P <- replicate(5, matrix(.25, 2000, 4), simplify=FALSE)
    dat1 <- simdata(prob.list=P)
    dat2 <- simdata(prob.list=P)
    expect_lt(max(abs(cor(dat1, dat2))), .12)

    mod <- mirt(expand.table(LSAT7), 1, verbose=FALSE)
    Theta <- matrix(0, 5000)
    dat1 <- simdata(model=mod, Theta=Theta)
    dat2 <- simdata(model=mod, Theta=Theta)
    expect_lt(max(abs(cor(dat1, dat2))), .08)
})
