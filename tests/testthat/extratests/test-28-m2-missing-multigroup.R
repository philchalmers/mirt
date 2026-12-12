test_that('M2 is chi-square distributed with missing data', {
    set.seed(4)
    J <- 8; a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J)); N <- 1000
    R <- 60; M2s <- numeric(R)
    for(r in 1:R){
        dat <- simdata(a, d, N, '2PL')
        dat[matrix(runif(N*J) < .2, N)] <- NA
        out <- M2(mirt(dat, 1, verbose = FALSE))
        M2s[r] <- out$M2
    }
    expect_equal(out$df, 20)
    # before: mean 51.7 and 85% rejected at .05
    expect_true(abs(mean(M2s) - 20) < 2.5)
    expect_true(mean(M2s > qchisq(.95, 20)) < .15)
})

test_that('M2 with complete data is unchanged; multiple groups of unequal size', {
    dat <- expand.table(LSAT7)
    expect_equal(M2(mirt(dat, 1, verbose = FALSE))$M2, 11.93769, tolerance = 1e-4)
    set.seed(3)
    J <- 8; a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
    dat <- rbind(simdata(a, d, 300, '2PL'), simdata(a, d, 1500, '2PL', mu = .5))
    group <- rep(c('G1', 'G2'), c(300, 1500))
    inv <- c(colnames(dat), 'free_means', 'free_var')
    m <- multipleGroup(dat, 1, group = group, invariance = inv, verbose = FALSE, TOL = 1e-8)
    # with groups of unequal size the Jacobian rows are weighted by sqrt(N_g); without it the
    # statistic is biased low (mean 51.9 for df 54 in a 150-replicate simulation)
    dat_mis <- dat; dat_mis[1:50, 1] <- NA
    m2 <- multipleGroup(dat_mis, 1, group = group, invariance = inv, verbose = FALSE, TOL = 1e-8)
    expect_true(is.finite(M2(m2)$M2))
    expect_equal(M2(m)$df, 54)
})
