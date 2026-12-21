test_that('Davidian EM is monotone and ends at a stationary point', {
    set.seed(1)
    N <- 2000; J <- 12
    Theta <- matrix(scale(rchisq(N, 4)))
    a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
    dat <- simdata(a, d, N, '2PL', Theta = Theta)
    for(k in 2:3){
        dentype <- paste0('Davidian-', k)
        mod <- mirt(dat, 1, dentype = dentype, verbose = FALSE, TOL = 1e-6)
        LLh <- extract.mirt(mod, 'LLhistory')
        expect_true(all(diff(LLh) > -1e-4))
        # not stuck at N(0, 1)
        expect_true(extract.mirt(mod, 'logLik') > extract.mirt(mirt(dat, 1, verbose = FALSE), 'logLik') + 5)
        # the observed log-likelihood is stationary in the density parameters
        sv <- mod2values(mod)
        est <- which(sv$est & grepl('PHI_', sv$parname))
        ll <- function(p){
            sv2 <- sv; sv2$value[est] <- p
            extract.mirt(mirt(dat, 1, dentype = dentype, pars = sv2, TOL = NaN,
                              verbose = FALSE), 'logLik')
        }
        expect_true(max(abs(numerical_deriv(sv$value[est], ll))) < 0.05)
    }
    # the standardized density has mean 0 and variance 1
    th <- seq(-10, 10, length.out = 4001)
    den <- mirt:::DC_std_den(th, phi = c(1.3, -.4, .3))
    den <- den / sum(den)
    expect_equal(sum(den * th), 0, tolerance = 1e-8)
    expect_equal(sum(den * th^2), 1, tolerance = 1e-8)
})
