test_that('marginal_rxx does not depend on the scale of the latent trait', {
    set.seed(1234)
    a <- matrix(rep(2, 10))
    d <- matrix(rnorm(10))
    dat <- simdata(a, d, 2000, itemtype = 'dich')

    # equivalent models, with either the slopes or the latent variance fixed to 1
    rasch <- mirt(dat, 1, 'Rasch', verbose = FALSE)
    equiv <- mirt(dat, 'F = 1-10
                        CONSTRAIN = (1-10, a1)', verbose = FALSE)
    var_theta <- coef(rasch, simplify = TRUE)$cov[1]
    expect_gt(var_theta, 3)
    expect_equal(marginal_rxx(rasch), marginal_rxx(equiv), tolerance = 0.01)

    # same model with fixed parameters on different scales, including a non-zero latent mean
    pars <- function(slope, int, mean, var){
        sv <- mirt(dat, 1, '2PL', pars = 'values')
        sv$value[sv$parname == 'a1'] <- slope
        sv$value[sv$parname == 'd'] <- int
        sv$value[sv$parname == 'MEAN_1'] <- mean
        sv$value[sv$parname == 'COV_11'] <- var
        sv$est <- FALSE
        mirt(dat, 1, '2PL', pars = sv, TOL = NaN, verbose = FALSE)
    }
    ref <- marginal_rxx(pars(2, d, 0, 1))
    expect_equal(marginal_rxx(pars(1, d, 0, 4)), ref, tolerance = 1e-4)
    expect_equal(marginal_rxx(pars(4, d, 0, 1/4)), ref, tolerance = 1e-4)
    expect_equal(marginal_rxx(pars(1, d - 1, 1, 4)), ref, tolerance = 1e-4)
})

test_that('marginal_rxx density arguments', {
    dat <- expand.table(LSAT7)
    mod <- mirt(dat, 1, verbose = FALSE)
    rxx <- marginal_rxx(mod)
    expect_equal(marginal_rxx(mod, density = dnorm), rxx)
    expect_equal(marginal_rxx(mod, mean = 0, sd = 1), rxx)
    expect_equal(marginal_rxx(mod, density = function(x) dnorm(x)), rxx)
    expect_false(isTRUE(all.equal(marginal_rxx(mod, mean = 1), rxx)))
})
