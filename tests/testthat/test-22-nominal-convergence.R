test_that('nominal model with default anchors reaches the ML solution', {
    set.seed(6)
    N <- 3000; J <- 20; K <- 5
    theta <- rnorm(N)
    dat <- sapply(seq_len(J), function(j) {
        A5 <- runif(1, 1.5, 2.5)
        A <- c(0, runif(K - 2, 0.2, 0.7) * A5, A5)
        C <- c(0, rnorm(K - 2, 0, 0.7), rnorm(1, 0.5, 1))
        Z <- outer(theta, A) + rep(C, each = N)
        P <- exp(Z - apply(Z, 1, max))
        P <- P / rowSums(P)
        apply(P, 1, function(p) sample.int(K, 1, prob = p))
    })
    colnames(dat) <- paste0('Item', seq_len(J))

    # the 'may still be increasing' heuristic can fire here on 1e-3 changes; the logLik checks below are the point
    mod <- suppressWarnings(mirt(dat, 1, 'nominal', verbose=FALSE))
    expect_true(extract.mirt(mod, 'converged'))

    mod3 <- suppressWarnings(mirt(dat, 1, 'nominal', optimizer='nlminb', verbose=FALSE))
    expect_true(extract.mirt(mod3, 'converged'))

    # same model with a1 = 1 and the last ak free (slopes estimated directly)
    sv <- mirt(dat, 1, 'nominal', pars='values')
    sv$value[sv$parname == 'a1'] <- 1
    sv$est[sv$parname == 'a1'] <- FALSE
    sv$est[sv$parname == paste0('ak', K - 1)] <- TRUE
    mod2 <- mirt(dat, 1, 'nominal', pars=sv, verbose=FALSE)
    expect_true(abs(logLik(mod) - logLik(mod2)) < 1e-3)
    expect_true(abs(logLik(mod) - logLik(mod3)) < 1e-2)
    expect_true(abs(logLik(mod) - (-80103.03)) < 1e-2)
})
