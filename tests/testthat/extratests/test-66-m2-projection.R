# M2() by its definition, with the inverse of the full orthogonal complement matrix
test_that('the projected M2 statistic matches the definition', {
    set.seed(1)
    m <- 40
    Xi2 <- crossprod(matrix(rnorm(m^2 * 2), ncol = m)) / m
    delta <- matrix(rnorm(m * 6), m) %*% diag(10^(-2:3))
    delta <- cbind(delta, delta[, 1] + delta[, 2]) # rank deficient
    r <- rnorm(m)
    qrd <- qr(delta, tol = 1e-12)
    expect_equal(qrd$rank, 6)
    Dc <- qr.Q(qrd, complete = TRUE)[, -(1:6)]
    definition <- t(r) %*% Dc %*% solve(t(Dc) %*% Xi2 %*% Dc) %*% t(Dc) %*% r
    expect_equal(mirt:::M2_projected(r, delta, Xi2, qrd), definition)
    # singular matrices are left to the original computations
    Xi2[1, ] <- Xi2[, 1] <- 0
    expect_null(mirt:::M2_projected(r, delta, Xi2, qrd))
})

test_that('C2 item derivatives match numerical derivatives', {
    set.seed(1)
    J <- 6
    dat <- matrix(sample(0:3, 400 * J, TRUE), 400, J,
                  dimnames = list(NULL, paste0('Item.', 1:J)))
    for(itemtype in c('graded', 'gpcm', 'nominal', 'gpcmIRT', 'ggum', '2PLNRM')){
        key <- if(itemtype == '2PLNRM') rep(1, J) else NULL
        mod <- mirt(dat, 1, itemtype = itemtype, key = key, TOL = NaN, verbose = FALSE)
        x <- extract.item(mod, 2)
        Theta <- mod@Model$Theta
        Prior <- mod@Internals$Prior[[1]]
        old <- t(sapply(mirt:::numDeriv_dP2(x, Theta), function(dP) colSums(dP * Prior)))
        new <- mirt:::M2_dP(x, Theta, Prior)
        expect_equal(new[, x@est], old[, x@est], tolerance = 1e-6, info = itemtype)
    }
    # priors are not part of the derivatives
    prior <- mirt(dat, 'F = 1-6
                        PRIOR = (1-6, a1, lnorm, .2, .3)', itemtype = 'graded', TOL = NaN,
                  verbose = FALSE)
    x <- x2 <- extract.item(prior, 2)
    x2@any.prior <- FALSE
    expect_equal(mirt:::M2_dP(x, Theta, Prior), mirt:::M2_dP(x2, Theta, Prior))
})

test_that('M2 for nominal items agrees with the equivalent gpcm', {
    set.seed(1)
    J <- 6
    a <- matrix(seq(.8, 1.6, length.out = J))
    d <- matrix(c(0, .5, -.3), J, 3, byrow = TRUE)
    dat <- simdata(a, d, 500, itemtype = 'gpcm')
    gpcm <- mirt(dat, 1, itemtype = 'gpcm', TOL = 1e-6, verbose = FALSE)
    # scoring coefficients fixed at 0, 1, 2
    sv <- mirt(dat, 1, itemtype = 'nominal', pars = 'values')
    pick <- sv$parname %in% c('a1', 'd1', 'd2')
    sv$value[pick] <- mod2values(gpcm)$value[pick]
    sv$value[sv$parname == 'ak1'] <- 1
    sv$est[sv$parname == 'ak1'] <- FALSE
    nominal <- mirt(dat, 1, itemtype = 'nominal', pars = sv, TOL = NaN, verbose = FALSE)
    expect_equal(logLik(nominal), logLik(gpcm), tolerance = 1e-8)
    expect_equal(M2(nominal), M2(gpcm), tolerance = 1e-6)

    x <- extract.item(nominal, 2)
    Theta <- nominal@Model$Theta
    expect_equal(mirt:::dP(x, Theta)[, x@est], mirt:::numDeriv_dP(x, Theta)[, x@est],
                 tolerance = 1e-6)
})

test_that('M2 is the same when gpcm_mats repeats the default gpcm scores', {
    set.seed(1)
    a <- cbind(c(.8, 1, 1.2, 1.4, 0, 0, 0, 0), c(0, 0, 0, 0, .8, 1, 1.2, 1.4))
    d <- matrix(c(0, .5, -.3), 8, 3, byrow = TRUE)
    dat <- simdata(a, d, 500, itemtype = 'gpcm', sigma = matrix(c(1, .4, .4, 1), 2))
    model <- 'F1 = 1-4
              F2 = 5-8
              COV = F1*F2'
    mats <- list(gpcm_mats = replicate(8, cbind(0:2, 0:2), simplify = FALSE))
    gpcm <- mirt(dat, model, itemtype = 'gpcm', verbose = FALSE)
    sv <- mirt(dat, model, itemtype = 'gpcm', item_args = mats, pars = 'values')
    sv$value[!grepl('^ak', sv$parname)] <- with(mod2values(gpcm), value[!grepl('^ak', parname)])
    gpcm.mats <- mirt(dat, model, itemtype = 'gpcm', item_args = mats, pars = sv, TOL = NaN, verbose = FALSE)
    expect_equal(logLik(gpcm.mats), logLik(gpcm), tolerance = 1e-8)
    expect_equal(M2(gpcm.mats), M2(gpcm), tolerance = 1e-6)
})
