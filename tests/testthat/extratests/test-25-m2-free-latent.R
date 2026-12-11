test_that('M2 includes free latent parameters in the Jacobian', {
    # Rasch (free latent variance) and 1PL (common slope, fixed variance) are the same model
    set.seed(1)
    a <- matrix(rlnorm(10, 0, .4)); d <- matrix(rnorm(10))
    dat <- simdata(a, d, 3000, '2PL')
    modA <- mirt(dat, 1, 'Rasch', verbose = FALSE, TOL = 1e-10)
    modB <- mirt(dat, 'F = 1-10
                       CONSTRAIN = (1-10, a1)', verbose = FALSE, TOL = 1e-10)
    for(type in c('M2*', 'C2')){
        fA <- M2(modA, type = type, calcNull = FALSE)
        fB <- M2(modB, type = type, calcNull = FALSE)
        expect_equal(fA$M2, fB$M2, tolerance = 1e-6)
        expect_equal(fA$df, fB$df)
    }
    fA <- M2(modA, QMC = TRUE, calcNull = FALSE)
    fB <- M2(modB, QMC = TRUE, calcNull = FALSE)
    expect_equal(fA$M2, fB$M2, tolerance = 1e-6)
})
