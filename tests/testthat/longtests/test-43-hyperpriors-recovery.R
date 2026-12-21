test_that('hierarchical prior SDs are recovered', {
    # true log-slope SD .3 and intercept SD 1; the hyperparameter estimates should be
    # close to the SDs of the generating parameters on average
    model <- "F = 1-%i
        PRIOR = (items=1-%i, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a),
                (items=1-%i, parname=d,  prior=norm,  mean=mu_d,    sd=sd_d)
        HYPER = (name=mu_a, prior=none), (name=sd_a, prior=none),
                (name=mu_d, prior=none), (name=sd_d, prior=none)"
    set.seed(4321)
    for(J in c(10, 30)){
        for(N in c(500, 2000)){
            est <- true <- matrix(NA, 20, 4)
            for(r in 1:20){
                la <- rnorm(J, .2, .3)
                d <- rnorm(J, 0, 1)
                dat <- simdata(matrix(exp(la)), d, N, itemtype = '2PL')
                # small tests can put an SD at its boundary of 0, which gives a warning
                mod <- suppressWarnings(mirt(dat, sprintf(model, J, J, J), verbose = FALSE))
                est[r, ] <- coef(mod)$HYPER
                true[r, ] <- c(mean(la), sd(la), mean(d), sd(d))
            }
            bias <- colMeans(est - true)
            expect_true(all(abs(bias[c(1, 3)]) < .05))
            expect_true(abs(bias[2]) < .06)
            expect_true(abs(bias[4]) < .08)
        }
    }
})
