# lower and upper asymptotes close to 0 and 1 must not run off along the logit scale,
# which made the information matrix singular and removed every standard error
has_SEs <- function(mod){
    v <- diag(vcov(mod))
    length(v) == extract.mirt(mod, 'nest') && all(is.finite(v) & v > 0)
}

test_that('3PL models without priors keep their standard errors', {
    LSAT6full <- expand.table(LSAT6)
    LSAT7full <- expand.table(LSAT7)
    SAT12bin <- key2binary(SAT12,
        key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
    # log-likelihoods are at least those of mirt 1.49
    fits <- list(list(LSAT6full, -2466.668), list(LSAT7full, -2658.055),
                 list(SAT12bin, -9434.967))
    for(x in fits){
        mod <- mirt(x[[1L]], 1, '3PL', SE=TRUE, verbose=FALSE)
        expect_true(extract.mirt(mod, 'converged'))
        expect_true(has_SEs(mod))
        expect_gt(logLik(mod), x[[2L]] - .001)
    }
})

test_that('estimated upper asymptotes keep their standard errors', {
    set.seed(4)
    a <- matrix(rlnorm(20, .2, .3))
    d <- matrix(rnorm(20))
    dat <- simdata(a, d, 3000, itemtype='dich', guess=.15, upper=.95)
    mod <- mirt(dat, 1, '3PLu', SE=TRUE, verbose=FALSE)
    expect_true(has_SEs(mod))
    mod2 <- mirt(dat, 1, '4PL', SE=TRUE, verbose=FALSE)
    expect_true(has_SEs(mod2))
})
