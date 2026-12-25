test_that('PLCI.mirt() limits match refitted models', {
    set.seed(1)
    J <- 6
    a <- matrix(0, J, 2)
    a[1:3, 1] <- a[4:6, 2] <- 1.3
    dat <- simdata(a, matrix(rnorm(J)), 500, '2PL', sigma = matrix(c(1, .5, .5, 1), 2))
    # log-likelihood when a parameter is fixed at the limit
    profile <- function(mod, parnum, value, ...){
        sv <- mod2values(mod)
        sv$value[parnum] <- value
        sv$est[parnum] <- FALSE
        logLik(mirt(dat, extract.mirt(mod, 'model'), pars = sv, verbose = FALSE, TOL = 1e-5, ...))
    }
    crit <- function(mod) logLik(mod) - qchisq(.95, 1) / 2

    mod <- mirt(dat, 1, verbose = FALSE, TOL = 1e-5)
    ci <- PLCI.mirt(mod, parnum = 1:2, verbose = FALSE)
    expect_true(all(ci$lower_conv, ci$upper_conv))
    for(i in 1:2){
        expect_equal(profile(mod, i, ci$lower_2.5[i]), crit(mod), tolerance = 1e-6)
        expect_equal(profile(mod, i, ci$upper_97.5[i]), crit(mod), tolerance = 1e-6)
    }
    ci2 <- PLCI.mirt(mod, parnum = 2, verbose = FALSE, search_bound = FALSE)
    expect_equal(ci2[, 6:7], ci[2, 6:7], tolerance = 1e-3, ignore_attr = TRUE)
    # both limits, though these are approximate
    nm <- PLCI.mirt(mod, parnum = 1, verbose = FALSE, NealeMiller = TRUE)
    expect_equal(nm[, 6:7], ci[1, 6:7], tolerance = .02, ignore_attr = TRUE)

    # correlations, where the search can move beyond 1
    mod2 <- mirt(dat, 'F1 = 1-3
                       F2 = 4-6
                       COV = F1*F2', quadpts = 15, verbose = FALSE)
    sv <- mod2values(mod2)
    pick <- sv$parnum[sv$parname == 'COV_21']
    ci <- PLCI.mirt(mod2, parnum = pick, verbose = FALSE)
    expect_true(ci$lower_conv && ci$upper_conv)
    expect_true(ci$lower_2.5 < sv$value[pick] && ci$upper_97.5 > sv$value[pick] &&
                    ci$upper_97.5 < 1)
    expect_equal(profile(mod2, pick, ci$upper_97.5, quadpts = 15), crit(mod2), tolerance = 1e-5)
})

test_that('PLCI.mirt() supports equality constraints', {
    dat <- expand.table(LSAT7)
    con <- mirt(dat, 'F = 1-5
                      CONSTRAIN = (1-5, a1)', verbose = FALSE, TOL = 1e-6)
    rasch <- mirt(dat, 1, 'Rasch', verbose = FALSE, TOL = 1e-6)
    ci <- PLCI.mirt(con, parnum = 1, verbose = FALSE)
    sv <- mod2values(rasch)
    ci2 <- PLCI.mirt(rasch, parnum = sv$parnum[sv$parname == 'COV_11'], verbose = FALSE)
    # the latent variance in the Rasch model is the squared slope
    expect_equal(unlist(ci[, 6:7])^2, unlist(ci2[, 6:7]), tolerance = 1e-3)
})
