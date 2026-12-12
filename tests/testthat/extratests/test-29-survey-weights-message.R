test_that('survey.weights that do not sum to N give a message, not a warning', {
    set.seed(1)
    N <- 500; J <- 6
    a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
    dat <- simdata(a, d, N, '2PL')
    w <- runif(N, .5, 2)
    expect_message(mirt(dat, 1, survey.weights = 3 * w, verbose = FALSE), 'frequency weights')
    expect_no_message(mirt(dat, 1, survey.weights = w / sum(w) * N, verbose = FALSE))
    expect_error(mirt(dat, 1, survey.weights = -w, verbose = FALSE), 'non-negative')
})
