crm_sim <- function(N = 1000, seed = 4321){
    set.seed(seed)
    theta <- rnorm(N)
    a <- c(1, 1.5, 2, .8, 3); b <- c(-.5, 0, .5, 1, -1); alpha <- c(1, .8, 1.2, .5, .7)
    z <- sapply(1:5, function(j) alpha[j] * (theta - b[j]) + rnorm(N, 0, alpha[j] / a[j]))
    dat <- 100 * plogis(z)
    colnames(dat) <- paste0('Item_', 1:5)
    list(dat = dat, theta = theta)
}

crm_bounds100 <- function(dat)
    setNames(rep(list(list(bounds = c(0, 100))), ncol(dat)), colnames(dat))

test_that('crm fscores match closed-form results', {
    sim <- crm_sim()
    dat <- sim$dat
    mod <- mirt(dat, 1, 'crm', item_args = crm_bounds100(dat), verbose = FALSE)
    cf <- coef(mod, simplify = TRUE)$items
    N <- nrow(dat)
    # z | theta ~ N(alpha (theta - b), (alpha / a)^2): the ML estimate is the information
    # weighted mean of b + z / alpha (Wang and Zeng, 1998; EstCRM::EstCRMperson() before its
    # standardization) and the posterior under N(0, 1) is normal
    zz <- qlogis(as.matrix(dat) / 100)
    I <- sum(cf[, 'a1']^2)
    ml <- as.vector((sweep(zz, 2, cf[, 'alpha'], '/') +
                     matrix(cf[, 'b'], N, 5, byrow = TRUE)) %*% cf[, 'a1']^2) / I
    fs <- fscores(mod, method = 'ML', full.scores.SE = TRUE)
    expect_equal(unname(fs[, 1]), ml, tolerance = 1e-6)
    expect_equal(unname(fs[, 2]), rep(1 / sqrt(I), N), tolerance = 1e-6)
    fs <- fscores(mod, method = 'WLE', full.scores.SE = TRUE)
    expect_equal(unname(fs[, 1]), ml, tolerance = 1e-6)
    for(m in c('MAP', 'EAP')){
        fs <- fscores(mod, method = m, full.scores.SE = TRUE)
        expect_equal(unname(fs[, 1]), ml * I / (I + 1), tolerance = 1e-6)
        expect_equal(unname(fs[, 2]), rep(1 / sqrt(I + 1), N), tolerance = 1e-6)
    }
    expect_equal(cor(fs[, 1], sim$theta), .97, tolerance = .02)
    expect_equal(unname(fscores(mod, returnER = TRUE)), I / (I + 1), tolerance = .02)
    acov <- fscores(mod, return.acov = TRUE)
    expect_equal(length(acov), N)
    expect_equal(acov[[1]][1, 1], 1 / (I + 1), tolerance = 1e-6)
    tab <- fscores(mod, full.scores = FALSE, verbose = FALSE)
    expect_equal(dim(tab), c(N, 7L))
    expect_equal(unname(tab[, 1:5]), unname(as.matrix(dat)))
    set.seed(1)
    pv <- fscores(mod, plausible.draws = 2)
    expect_equal(length(pv), 2L)
    expect_equal(var(pv[[1]][, 1]), 1, tolerance = .1)
    pv <- fscores(mod, plausible.draws = 1, plausible.type = 'MH')
    expect_equal(mean(pv[, 1] - fs[, 1]), 0, tolerance = .05)
    expect_equal(sd(pv[, 1] - fs[, 1]), 1 / sqrt(I + 1), tolerance = .1)
    # new raw response patterns use the estimation bounds
    rp <- fscores(mod, response.pattern = dat[1:3, ], method = 'ML')
    expect_equal(unname(rp[, 1]), ml[1:3], tolerance = 1e-6)
    expect_error(fscores(mod, method = 'EAPsum'), 'not supported')
})

test_that('crm fscores with discrete items, missing data, groups, and MI', {
    set.seed(99)
    N <- 1000
    theta <- rnorm(N, rep(c(0, .5), each = N / 2))
    z <- sapply(1:3, function(j) (theta - c(0, .5, -.5)[j]) + rnorm(N, 0, .6))
    d2 <- sapply(1:5, function(j) rbinom(N, 1, plogis(1.2 * theta + c(-1, -.5, 0, .5, 1)[j])))
    dat <- cbind(plogis(z), d2)
    colnames(dat) <- c(paste0('C', 1:3), paste0('D', 1:5))
    dat[sample(length(dat), 300)] <- NA
    dat[5, ] <- NA
    it <- c(rep('crm', 3), rep('2PL', 5))
    mod <- suppressWarnings(mirt(dat, 1, it, verbose = FALSE, SE = TRUE))
    # patterns without continuous responses give the usual discrete-item estimates
    sv <- mod2values(mod)
    sv2 <- suppressWarnings(mirt(dat[, 4:8], 1, pars = 'values'))
    for(p in c('a1', 'd'))
        sv2$value[sv2$parname == p & sv2$item %in% colnames(dat)[4:8]] <-
            sv$value[sv$parname == p & sv$item %in% colnames(dat)[4:8]]
    sv2$est <- FALSE
    mod2 <- suppressWarnings(mirt(dat[, 4:8], 1, pars = sv2, verbose = FALSE))
    rp <- dat[c(1:4, 6:12), ]
    rp[, 1:3] <- NA
    for(m in c('EAP', 'MAP', 'ML', 'WLE')){
        f1 <- fscores(mod, response.pattern = rp, method = m)
        f2 <- fscores(mod2, response.pattern = rp[, 4:8], method = m)
        fin <- is.finite(f1[, 1])
        expect_equal(is.finite(f2[, 1]), fin)
        expect_equal(unname(f1[fin, 1:2]), unname(f2[fin, 1:2]), tolerance = 1e-4)
    }
    fs <- suppressWarnings(fscores(mod, full.scores.SE = TRUE))
    expect_equal(dim(fs), c(N, 2L))
    expect_true(all(is.na(fs[5, ])))
    set.seed(1)
    fsMI <- suppressWarnings(fscores(mod, MI = 5, full.scores.SE = TRUE))
    expect_equal(cor(fsMI[, 1], fs[, 1], use = 'pair'), 1, tolerance = .01)
    expect_equal(mean(fsMI[, 2], na.rm = TRUE), mean(fs[, 2], na.rm = TRUE), tolerance = .1)
    group <- rep(c('A', 'B'), each = N / 2)
    mg <- suppressWarnings(multipleGroup(dat, 1, group = group, itemtype = it, verbose = FALSE,
                                         invariance = c(colnames(dat), 'free_means', 'free_var')))
    fs <- suppressWarnings(fscores(mg))
    expect_equal(nrow(fs), N)
    means <- tapply(fs[, 1], group, mean, na.rm = TRUE)
    expect_equal(unname(means[2] - means[1]), unname(coef(mg, simplify = TRUE)$B$means[1]),
                 tolerance = .05)
    imp <- imputeMissing(mod, fscores(mod, method = 'MAP'))
    expect_equal(sum(is.na(imp)), 8L)
    expect_true(all(imp[!is.na(imp[, 1]), 1] > 0 & imp[!is.na(imp[, 1]), 1] < 1))
    expect_true(all(imp[-5, 4:8] %in% 0:1))
})

test_that('crm information, expected responses, and plots', {
    sim <- crm_sim(500)
    dat <- sim$dat
    mod <- mirt(dat, 1, 'crm', item_args = crm_bounds100(dat), verbose = FALSE, SE = TRUE)
    cf <- coef(mod, simplify = TRUE)$items
    Theta <- matrix(c(-1, 0, 1))
    item <- extract.item(mod, 2)
    expect_equal(iteminfo(item, Theta), rep(cf[2, 'a1']^2, 3))
    expect_equal(testinfo(mod, Theta), rep(sum(cf[, 'a1']^2), 3))
    E <- expected.item(item, Theta, include.var = TRUE)
    ref <- sapply(Theta[, 1], function(t)
        integrate(function(z) 100 * plogis(z) * dnorm(z, cf[2, 'alpha'] * (t - cf[2, 'b']),
                                                       cf[2, 'alpha'] / cf[2, 'a1']),
                  -Inf, Inf)$value)
    expect_equal(E$E, ref, tolerance = 1e-6)
    # conditional median of the response
    expect_equal(mirt:::crm_quantile(item, Theta, .5),
                 100 * plogis(cf[2, 'alpha'] * (Theta[, 1] - cf[2, 'b'])))
    expect_true(all(E$VAR > 0))
    et <- expected.test(mod, Theta, individual = TRUE)
    expect_equal(et[, 2], ref, tolerance = 1e-6)
    expect_equal(expected.test(mod, Theta), rowSums(et))
    expect_equal(marginal_rxx(mod), sum(cf[, 'a1']^2) / (sum(cf[, 'a1']^2) + 1),
                 tolerance = 1e-4)
    expect_error(areainfo(mod, c(-1, 1)), 'infinite')
    for(type in c('score', 'info', 'SE', 'infoSE', 'rxx', 'itemscore', 'infotrace'))
        expect_s3_class(plot(mod, type = type), 'trellis')
    expect_error(plot(mod, type = 'trace'), 'itemscore')
    for(type in c('trace', 'score', 'info', 'SE', 'infoSE'))
        expect_s3_class(itemplot(mod, 1, type = type), 'trellis')
    set.seed(1)
    expect_s3_class(itemplot(mod, 1, type = 'score', CE = TRUE), 'trellis')
    expect_error(itemplot(mod, 1, type = 'threshold'), 'not supported')
    expect_error(probtrace(mod, Theta), 'expected.item')
})

test_that('crm simdata and latent regression', {
    set.seed(1)
    pl <- list(c(1.5, 0, 1), c(2, .5, .8), c(1, -.5, 1.2), NULL, NULL, NULL)
    it <- c(rep('crm', 3), rep('2PL', 3))
    ia <- list(Item_1 = list(bounds = c(0, 100)))
    dat <- simdata(a = c(NA, NA, NA, 1, 1.5, 1), d = c(NA, NA, NA, 0, .5, -1), N = 2000,
                   itemtype = it, par.list = pl, item_args = ia)
    expect_true(all(dat[, 1] > 0 & dat[, 1] < 100))
    expect_true(all(dat[, 2:3] > 0 & dat[, 2:3] < 1))
    expect_true(all(dat[, 4:6] %in% 0:1))
    mod <- mirt(dat, 1, it, item_args = ia, verbose = FALSE)
    cf <- coef(mod, simplify = TRUE)$items
    expect_equal(unname(cf[1:3, c('a1', 'b', 'alpha')]), do.call(rbind, pl[1:3]),
                 tolerance = .15)
    expect_equal(unname(extract.mirt(mod, 'data')), unname(dat))
    dat2 <- simdata(model = mod, N = 2000)
    mod2 <- mirt(dat2, 1, it, item_args = ia, verbose = FALSE)
    expect_equal(coef(mod2, simplify = TRUE)$items[1:3, 1:3], cf[1:3, 1:3], tolerance = .15)
    expect_error(simdata(a = 1, d = 0, N = 10, itemtype = 'crm'), 'par.list')

    # latent regression: the M-step uses the continuous densities
    N <- 1000
    X <- rnorm(N)
    theta <- .5 * X + rnorm(N)
    z <- sapply(1:4, function(j) (theta - c(0, .5, -.5, 0)[j]) + rnorm(N, 0, .6))
    dat <- plogis(z)
    colnames(dat) <- paste0('I', 1:4)
    lr <- mirt(dat, 1, 'crm', covdata = data.frame(X = X), formula = ~ X, verbose = FALSE)
    # compare to the slope from the true thetas (residual SD fixed to 1 in the model)
    ols <- lm(theta ~ X)
    expect_equal(coef(lr, simplify = TRUE)$lr.betas[2, 1],
                 unname(coef(ols)[2]) / summary(ols)$sigma, tolerance = .05)
    fs <- fscores(lr)
    expect_equal(cor(fs[, 1], theta), .96, tolerance = .02)
})

test_that('crm with mixedmirt', {
    set.seed(1)
    N <- 600
    J <- 4
    group <- factor(rep(paste0('G', 1:20), each = N / 20))
    u <- rnorm(20, 0, .5)
    X <- rnorm(N)
    theta <- rnorm(N)
    a <- c(1.5, 2, 1, 1.2); b <- c(0, .5, -.5, .2); alpha <- c(1, .8, 1.2, 1)
    z <- sapply(1:J, function(j) alpha[j] * (theta - b[j]) + .4 * X + u[group] +
                    rnorm(N, 0, alpha[j] / a[j]))
    dat <- plogis(z)
    colnames(dat) <- paste0('I', 1:J)
    covdata <- data.frame(group = group, X = X)

    # item-level fixed effect on the logit scale; derivatives match numerical ones
    item <- extract.item(mirt(dat, 1, 'crm', verbose = FALSE), 1)
    x <- new('crm', par = c(.3, item@par), est = rep(TRUE, 4), nfixedeffects = 1L,
             parnames = c('X', 'a1', 'b', 'alpha'), nfact = 2L, ncat = 3L, any.prior = FALSE,
             itemclass = 9L, prior.type = rep(0L, 4), fixed.design = matrix(X),
             lbound = rep(-Inf, 4), ubound = rep(Inf, 4), prior_1 = rep(NaN, 4),
             prior_2 = rep(NaN, 4), bounds = c(0, 1), z = item@z, logjac = item@logjac)
    ot <- rnorm(N, 0, .2)
    LL <- function(p){
        x@par <- p
        sum(mirt:::crm_logdens_person(x, matrix(theta), offterm = ot))
    }
    d <- mirt:::Deriv(x, matrix(theta), estHess = TRUE, offterm = ot)
    expect_equal(d$grad, numerical_deriv(x@par, LL), tolerance = 1e-5)
    expect_equal(d$hess, numerical_deriv(x@par, LL, gradient = FALSE), tolerance = 1e-4)

    mod <- mixedmirt(dat, covdata, 1, fixed = ~ X, random = ~ 1|group, itemtype = 'crm',
                     verbose = FALSE, SE = FALSE)
    cf <- coef(mod, simplify = TRUE)
    expect_equal(unname(cf$items['I1', 'X']), .4, tolerance = .15)
    expect_equal(unname(cf$group[1, 1]), var(u), tolerance = .5)
    expect_true(is.finite(logLik(mod)) && mod@Fit$SElogLik < .5)
    re <- randef(mod, ndraws = 100)
    # the group effect is confounded with the group's mean latent trait, so the
    # predictions are only moderately related to the generating effects
    expect_true(cor(re$group[, 1], u) > .2)

    # without random effects the log-likelihood is exact (matches EM latent regression)
    m4 <- mixedmirt(dat, covdata, 1, lr.fixed = ~ X, itemtype = 'crm', verbose = FALSE,
                    SE = FALSE)
    em4 <- mirt(dat, 1, 'crm', covdata = covdata, formula = ~ X, verbose = FALSE)
    expect_equal(logLik(m4), logLik(em4), tolerance = 1e-3)
    expect_error(fscores(mod), 'randef')
})
