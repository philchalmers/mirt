# The log-likelihood after method = 'MHRM' is computed with quadrature when there are few latent
# traits, and must agree with the EM log-likelihood (dense quadrature) at the same parameters
expect_same_logLik <- function(mod, ...){
    ref <- mirt(extract.mirt(mod, 'data'), ..., pars = mod2values(mod), TOL = NaN,
                verbose = FALSE)
    expect_equal(logLik(mod), logLik(ref), tolerance = 1e-6)
    expect_equal(mod@Fit$SElogLik, 0)
}

set.seed(1)
J <- 10
a <- matrix(rlnorm(J, .2, .2))
d <- seq(-1, 1, length.out = J)
dat <- simdata(a, cbind(d + 1.2, d, d - 1.2), 500, itemtype = 'graded')
dat[cbind(1:300, rep(1:J, 30))] <- NA
model <- 'F1 = 1-5
          F2 = 6-10
          COV = F1*F2'

test_that('MHRM log-likelihood agrees with dense quadrature', {
    mod <- mirt(dat, 1, method = 'MHRM', verbose = FALSE)
    expect_same_logLik(mod, 1, quadpts = 201)
    mod <- mirt(dat, model, method = 'MHRM', verbose = FALSE)
    expect_same_logLik(mod, model, quadpts = 61)
})

test_that('MHRM log-likelihood agrees for multiple groups', {
    group <- rep(c('g1', 'g2'), 250)
    invariance <- c(colnames(dat), 'free_means', 'free_var')
    mod <- multipleGroup(dat, 1, group, method = 'MHRM', invariance = invariance, verbose = FALSE)
    ref <- multipleGroup(dat, 1, group, invariance = invariance, pars = mod2values(mod),
                         TOL = NaN, quadpts = 201, verbose = FALSE)
    expect_equal(logLik(mod), logLik(ref), tolerance = 1e-6)
})

test_that('MHRM log-likelihood agrees for latent regression models', {
    covdata <- data.frame(X = rep(c(-1, 0, 1, 2), 125))
    dich <- simdata(a, matrix(d), 500, itemtype = '2PL')
    mod <- mixedmirt(dich, covdata, 1, fixed = ~ 0 + items, lr.fixed = ~ X, itemtype = '2PL',
                     SE = FALSE, verbose = FALSE)
    em <- mirt(dich, 1, covdata = covdata, formula = ~ X, verbose = FALSE)
    expect_equal(logLik(mod), logLik(em), tolerance = 1e-4)
})
