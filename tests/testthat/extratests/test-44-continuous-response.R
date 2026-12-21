crm_data <- function(){
    set.seed(4321)
    N <- 1000
    theta <- rnorm(N)
    a <- c(1, 1.5, 2, .8, 3); b <- c(-.5, 0, .5, 1, -1); alpha <- c(1, .8, 1.2, .5, .7)
    z <- sapply(1:5, function(j) alpha[j] * (theta - b[j]) + rnorm(N, 0, alpha[j] / a[j]))
    dat <- 100 * plogis(z)
    colnames(dat) <- paste0('Item_', 1:5)
    as.data.frame(dat)
}

crm_bounds <- function(dat)
    setNames(rep(list(list(bounds = c(0, 100))), ncol(dat)), colnames(dat))

test_that('crm matches Wang and Zeng EM estimates (EstCRM)', {
    dat <- crm_data()
    mod <- mirt(dat, 1, 'crm', item_args = crm_bounds(dat), verbose = FALSE, TOL = 1e-7)
    cf <- coef(mod, simplify = TRUE)$items
    expect_equal(colnames(cf), c('a1', 'b', 'alpha'))
    # EstCRM::EstCRMitem(dat, rep(100, 5), rep(0, 5), max.EMCycle = 1000, converge = 1e-6)
    EstCRM <- matrix(c(0.9991323868, -0.54158177138, 0.9632429993,
                       1.5777282459, -0.01245129754, 0.7991415433,
                       2.0500617655,  0.50855672909, 1.1940094333,
                       0.7974058643,  1.04478695847, 0.4770158453,
                       2.8812850527, -1.02028871706, 0.6842548271), 5, byrow = TRUE)
    expect_equal(unname(cf), EstCRM, tolerance = 2e-3)
    expect_equal(logLik(mod), -19904.2568, tolerance = 1e-6)
    expect_true(is.nan(extract.mirt(mod, 'df')))
    expect_true(is.nan(extract.mirt(mod, 'G2')))
    # a / alpha > 2.51 (density above 1) is recovered
    expect_equal(unname(cf[5, ]), c(2.881, -1.021, 0.684), tolerance = 1e-3)
})

test_that('crm bounds, transform, and standard errors', {
    dat <- crm_data()
    mod <- mirt(dat, 1, 'crm', item_args = crm_bounds(dat), verbose = FALSE, SE = TRUE)
    # the bounds only shift the log-likelihood by the Jacobian of the rescaling
    mod01 <- mirt(dat / 100, 1, 'crm', verbose = FALSE, SE = TRUE)
    expect_equal(coef(mod, simplify = TRUE)$items, coef(mod01, simplify = TRUE)$items,
                 tolerance = 1e-4)
    expect_equal(logLik(mod01) - logLik(mod), nrow(dat) * ncol(dat) * log(100), tolerance = 1e-4)
    modR <- mirt(dat, 1, 'crm', item_args = crm_bounds(dat), verbose = FALSE, SE = TRUE,
                 SE.type = 'Richardson')
    expect_equal(sqrt(diag(vcov(mod))), sqrt(diag(vcov(modR))), tolerance = 1e-3)
    irt <- coef(mod, IRTpars = TRUE, printSE = TRUE)
    expect_equal(colnames(irt$Item_1), c('a', 'b', 'alpha'))
    expect_equal(unname(irt$Item_1['par', ]), unname(coef(mod)$Item_1['par', ]))
    expect_error(mirt(dat, 1, 'crm', verbose = FALSE), 'outside its bounds')
    dat2 <- dat
    dat2[1, 1] <- 100
    ia <- crm_bounds(dat)
    ia$Item_1$squeeze <- TRUE
    mod2 <- mirt(dat2, 1, 'crm', item_args = ia, verbose = FALSE)
    expect_equal(coef(mod2, simplify = TRUE)$items[2:5, ], coef(mod, simplify = TRUE)$items[2:5, ],
                 tolerance = 1e-2)
    expect_error(mirt(dat, 1, 'crm', item_args = list(Item_1 = list(bounds = c(1, 0))),
                      verbose = FALSE), 'lower < upper')
})

test_that('crm mixed with discrete items, missing data, and groups', {
    set.seed(99)
    N <- 1200
    theta <- rnorm(N)
    z <- sapply(1:3, function(j) (theta - c(0, .5, -.5)[j]) + rnorm(N, 0, .6))
    d2 <- sapply(1:5, function(j) rbinom(N, 1, plogis(1.2 * theta + c(-1, -.5, 0, .5, 1)[j])))
    dat <- cbind(plogis(z), d2)
    colnames(dat) <- c(paste0('C', 1:3), paste0('D', 1:5))
    dat[sample(length(dat), 400)] <- NA
    it <- c(rep('crm', 3), rep('2PL', 5))
    mod <- mirt(dat, 1, it, verbose = FALSE)
    cf <- coef(mod, simplify = TRUE)$items
    expect_equal(unname(cf[1:3, 'alpha']), c(1, 1, 1), tolerance = .1)
    expect_equal(unname(cf[4:8, 'a1']), rep(1.2, 5), tolerance = .2)
    # rows are not collapsed, and their order does not matter
    ord <- sample(N)
    mod_ord <- mirt(dat[ord, ], 1, it, verbose = FALSE)
    expect_equal(logLik(mod), logLik(mod_ord), tolerance = 1e-6)
    group <- rep(c('A', 'B'), each = N / 2)
    mg <- multipleGroup(dat, 1, group = group, itemtype = it, verbose = FALSE,
                        invariance = c(colnames(dat), 'free_means', 'free_var'))
    expect_equal(nrow(coef(mg, simplify = TRUE)$B$items), 8L)
    expect_true(logLik(mg) >= logLik(mod))
})

test_that('crm with MH-RM agrees with EM', {
    dat <- crm_data()
    em <- mirt(dat, 1, 'crm', item_args = crm_bounds(dat), verbose = FALSE, SE = TRUE)
    mh <- mirt(dat, 1, 'crm', item_args = crm_bounds(dat), verbose = FALSE, method = 'MHRM',
               SE = TRUE, SE.type = 'FMHRM')
    expect_equal(coef(mh, simplify = TRUE)$items, coef(em, simplify = TRUE)$items,
                 tolerance = .03)
    # marginal log-likelihood is computed by quadrature (no Monte Carlo error)
    expect_equal(mh@Fit$SElogLik, 0)
    expect_equal(logLik(mh), logLik(em), tolerance = 1e-4)
    expect_equal(sqrt(diag(vcov(mh))), sqrt(diag(vcov(em))), tolerance = .15)
    # mixed item types, missing data, and multiple groups
    set.seed(99)
    N <- 1200
    theta <- rnorm(N, rep(c(0, .5), each = N / 2))
    z <- sapply(1:3, function(j) (theta - c(0, .5, -.5)[j]) + rnorm(N, 0, .6))
    d2 <- sapply(1:5, function(j) rbinom(N, 1, plogis(1.2 * theta + c(-1, -.5, 0, .5, 1)[j])))
    dat <- cbind(plogis(z), d2)
    colnames(dat) <- c(paste0('C', 1:3), paste0('D', 1:5))
    dat[sample(length(dat), 400)] <- NA
    it <- c(rep('crm', 3), rep('2PL', 5))
    group <- rep(c('A', 'B'), each = N / 2)
    inv <- c(colnames(dat), 'free_means')
    em <- multipleGroup(dat, 1, group = group, itemtype = it, invariance = inv, verbose = FALSE)
    mh <- multipleGroup(dat, 1, group = group, itemtype = it, invariance = inv, verbose = FALSE,
                        method = 'MHRM')
    expect_equal(coef(mh, simplify = TRUE)$B$items[, 1:4], coef(em, simplify = TRUE)$B$items[, 1:4],
                 tolerance = .1)
    expect_equal(coef(mh, simplify = TRUE)$B$means, coef(em, simplify = TRUE)$B$means,
                 tolerance = .1)
})

test_that('crm errors for unsupported inputs', {
    dat <- crm_data() / 100
    mod <- mirt(dat, 1, 'crm', verbose = FALSE)
    expect_error(mirt(dat, 1, 'crm', method = 'QMCEM', verbose = FALSE), 'only supported')
    expect_error(mirt(dat, 2, 'crm', verbose = FALSE), 'unidimensional')
    expect_error(fscores(mod), 'not yet supported')
    expect_error(M2(mod), 'not yet supported')
    expect_error(itemfit(mod), 'not yet supported')
    expect_error(residuals(mod), 'not yet supported')
    expect_error(plot(mod), 'not yet supported')
    expect_error(simdata(model = mod, N = 10), 'not yet supported')
    expect_error(probtrace(extract.item(mod, 1), matrix(0)), 'not defined')
})
