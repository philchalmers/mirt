tech <- list(NCYCLES=60, BURNIN=100, SEMCYCLES=20, warn=FALSE, message=FALSE)

test_that('numeric covariates are kept without an intercept', {
    set.seed(1)
    covdata <- data.frame(x=rnorm(nrow(Science)), g=gl(2, 1, nrow(Science), labels=c('a', 'b')))
    fit <- function(fixed) mixedmirt(Science, covdata, 1, fixed=fixed, itemtype='graded',
                                     verbose=FALSE, SE=FALSE, technical=tech)
    expect_true('x' %in% colnames(coef(fit(~ 0 + x))[[1L]]))
    nms <- colnames(coef(fit(~ 0 + x + g))[[1L]])
    expect_true(all(c('x', 'gb') %in% nms) && !('ga' %in% nms))
    expect_true(all(c('x') %in% colnames(coef(fit(~ x))[[1L]])))
})

test_that('coef() with IRTpars and simplify', {
    set.seed(2)
    N <- 400
    x <- rnorm(N); theta <- rnorm(N)
    dat <- sapply(c(-1, 0, .5, 1), function(b) rbinom(N, 1, plogis(1.3 * theta + .5 * x - b)))
    colnames(dat) <- paste0('i', 1:4)
    mod <- mixedmirt(dat, data.frame(x=x), 1, fixed=~ 0 + items + x, itemtype='2PL',
                     verbose=FALSE, technical=list(NCYCLES=200, warn=FALSE, message=FALSE))
    cfs <- coef(mod, simplify=TRUE)
    expect_equal(names(cfs), c('items', 'means', 'cov'))
    irt <- coef(mod, simplify=TRUE, IRTpars=TRUE)
    expect_equal(irt$items[, 'a'], cfs$items[, 'a1'])
    expect_equal(irt$items[, 'b'], -cfs$items[, 'd'] / cfs$items[, 'a1'])
    expect_equal(irt$items[, 'x'], cfs$items[, 'x'])

    out <- coef(mod, IRTpars=TRUE, printSE=TRUE)$i1
    V <- vcov(mod)
    V <- V[2:3, 2:3] # a1 and d of the first item
    grad <- c(cfs$items[1, 'd'] / cfs$items[1, 'a1']^2, -1 / cfs$items[1, 'a1'])
    expect_equal(unname(out['SE', 'b']), sqrt(c(grad %*% V %*% grad)), tolerance=1e-4)
})

test_that('count itemtypes with item intercepts', {
    set.seed(3)
    N <- 300
    x <- rnorm(N)
    eta <- .5 * rnorm(N) + .3 * x
    dat <- sapply(c(.3, 0, .6, .3), function(d) rpois(N, exp(eta + d)))
    colnames(dat) <- paste0('i', 1:4)
    mod <- mixedmirt(dat, data.frame(x=x), 1, fixed=~ 0 + items + x, itemtype='negbin',
                     verbose=FALSE, SE=FALSE, technical=tech)
    cfs <- coef(mod, simplify=TRUE)$items
    expect_equal(cfs[1L, 'x'], .3, tolerance=.4)
    expect_true(all(cfs[, 'd'] != 0))
    dat[] <- pmin(dat, 5)
    mod <- mixedmirt(dat, data.frame(x=x), 1, fixed=~ 0 + items + x, itemtype='btm',
                     verbose=FALSE, SE=FALSE, technical=tech)
    expect_true(all(coef(mod, simplify=TRUE)$items[, 'd'] != 0))
})

test_that('negative binomial log-probabilities', {
    eta <- seq(-10, 5, length.out=30)
    for(alpha in c(.01, .5, 3)){
        lP <- mirt:::count_kernel_negbin(eta, alpha, 20L, FALSE)$lP
        expect_equal(lP, outer(eta, 0:19, function(e, k)
            dnbinom(k, size=1/alpha, mu=exp(e), log=TRUE)))
    }
})

test_that('survey weights are not ignored', {
    expect_error(mixedmirt(Science, data.frame(x=rnorm(392)), 1, fixed=~ x,
                           survey.weights=rep(1, 392)), 'survey.weights')
})
