# itemdesign input for the gpcmIRT and rsm itemtypes. The predictors explain the location of the
# items, and the b values are only used as deviations from their mean
jacobian <- function(f, x, h=1e-5)
    sapply(seq_along(x), function(i){
        dx <- replace(numeric(length(x)), i, h)
        as.vector(f(x + dx) - f(x - dx)) / (2 * h)
    })

design <- data.frame(item=factor(1:4), x=c(0, 1, 0, 1), row.names=colnames(Science))
fit <- function(itemtype, formula=NULL, itemdesign=design, data=Science, TOL=1e-6, ...){
    if(is.null(formula)) itemdesign <- NULL
    mirt(data, 1, itemtype=itemtype, itemdesign=itemdesign, item.formula=formula, TOL=TOL,
         verbose=FALSE, ...)
}
# trace lines of all items, with the design added
trace <- function(mod){
    Theta <- matrix(seq(-3, 3, length.out=7))
    do.call(cbind, lapply(seq_len(extract.mirt(mod, 'nitems')), function(i){
        item <- extract.item(mod, i)
        unname(mirt:::ProbTrace(item, mirt:::add_item_design(item, Theta)))
    }))
}

for(itemtype in c('gpcmIRT', 'rsm')) test_that(paste('one predictor for each item:', itemtype), {
    # the same model as without the design
    mod <- fit(itemtype)
    mod1 <- fit(itemtype, ~ 0 + item, SE=TRUE)
    mod2 <- fit(itemtype, ~ item)
    # only for the last three items, and only the first three
    part <- droplevels(design[2:4, ])
    mod3 <- fit(itemtype, ~ 0 + item, part)
    mod4 <- fit(itemtype, ~ item, droplevels(design[1:3, ]))
    for(m in list(mod1, mod2, mod3, mod4)){
        expect_equal(logLik(m), logLik(mod), tolerance=1e-6)
        expect_equal(extract.mirt(m, 'df'), extract.mirt(mod, 'df'))
        expect_equal(trace(m), trace(mod), tolerance=1e-3)
    }
    expect_true(extract.mirt(mod1, 'secondordertest'))

    # step difficulties of the usual parameterization
    cfs <- coef(mod, simplify=TRUE)$items
    cfs1 <- coef(mod1, simplify=TRUE)$items
    b <- cfs[, c('b1', 'b2', 'b3')] - cfs[, 'c'] / cfs[, 'a1']
    b1 <- cfs1[, c('b1', 'b2', 'b3')]
    expect_equal(unname(b1[, 'b1']), rep(0, 4))
    expect_equal(b1 - rowMeans(b1) - rowSums(cfs1[, paste0('item', 1:4)]) / cfs1[, 'a1'], b,
                 tolerance=1e-3)

    # functions that use the fitted model
    set.seed(1)
    Theta <- matrix(-2:2)
    for(method in c('EAP', 'MAP', 'WLE', 'EAPsum'))
        expect_equal(fscores(mod1, method=method), fscores(mod, method=method), tolerance=1e-3,
                     info=method)
    expect_equal(M2(mod1, type='C2')$X2, M2(mod, type='C2')$X2, tolerance=1e-3)
    expect_equal(itemfit(mod1)$S_X2, itemfit(mod)$S_X2, tolerance=1e-3)
    expect_equal(personfit(mod1), personfit(mod), tolerance=1e-3)
    expect_equal(testinfo(mod1, Theta), testinfo(mod, Theta), tolerance=1e-3)
    expect_equal(marginal_rxx(mod1), marginal_rxx(mod), tolerance=1e-3)
    expect_equal(extract.mirt(mod1, 'CFI'), extract.mirt(mod, 'CFI'), tolerance=1e-3)
})

for(itemtype in c('gpcmIRT', 'rsm')) test_that(paste('derivatives:', itemtype), {
    mod <- fit(itemtype, ~ x, TOL=NaN)
    item <- extract.item(mod, 2)
    np <- length(item@par)
    item@par[] <- c(.4, -.7, 1.3, .2, 1, 2.5, .3)
    Theta <- mirt:::add_item_design(item, matrix(seq(-2, 2, length.out=9)))
    expect_equal(ncol(Theta), 3)
    set.seed(1)
    item@dat <- matrix(runif(9 * 4), 9)
    item@any.prior <- FALSE
    P <- function(par){
        item@par[] <- par
        mirt:::ProbTrace(item, Theta)
    }
    grad <- function(par){
        item@par[] <- par
        mirt:::Deriv(item, Theta)$grad
    }
    dP <- jacobian(P, item@par)
    dat <- as.vector(item@dat)
    expect_equal(grad(item@par), colSums(dP * dat / as.vector(P(item@par))), tolerance=1e-6)
    expect_equal(mirt:::Deriv(item, Theta, estHess=TRUE)$hess, jacobian(grad, item@par),
                 tolerance=1e-6, ignore_attr=TRUE)
    expect_equal(mirt:::dP(item, Theta), jacobian(function(par) P(par) %*% 0:3, item@par),
                 tolerance=1e-6, ignore_attr=TRUE)
    expect_equal(mirt:::DerivTheta(item, Theta), mirt:::numDeriv_DerivTheta(item, Theta),
                 tolerance=1e-4, ignore_attr=TRUE)
})

test_that('two categories give the LLTM', {
    dat <- expand.table(LSAT7)
    D <- data.frame(x=c(0, 1, 0, 1, 1))
    for(types in list(c('2PL', 'gpcmIRT'), c('Rasch', 'rsm'))){
        mod <- fit(types[1], ~ x, D, dat)
        mod2 <- fit(types[2], ~ x, D, dat)
        expect_equal(logLik(mod2), logLik(mod), tolerance=1e-6)
        pick <- c('(Intercept)', 'x', 'a1')
        expect_equal(coef(mod2, simplify=TRUE)$items[, pick], coef(mod, simplify=TRUE)$items[, pick],
                     tolerance=1e-3)
        Theta <- matrix(-2:2)
        expect_equal(testinfo(mod2, Theta), testinfo(mod, Theta), tolerance=1e-3)
        expect_equal(fscores(mod2, method='WLE'), fscores(mod, method='WLE'), tolerance=1e-3)
    }
    # the items in the design do not have to be the last ones
    D <- data.frame(x=c(0, 1, .5), row.names=colnames(dat)[1:3])
    first <- fit('Rasch', ~ x, D, dat)
    last <- fit('Rasch', ~ x, D[3:1, , drop=FALSE], dat[, 5:1])
    expect_equal(logLik(first), logLik(last), tolerance=1e-6)
    expect_equal(coef(first, simplify=TRUE)$items, coef(last, simplify=TRUE)$items[5:1, ],
                 tolerance=1e-3)

    # information and WLE scores of the other itemtypes use the design
    mod <- fit('2PL', data=dat)
    mod2 <- fit('2PL', ~ 0 + item, data.frame(item=factor(1:5)), dat)
    expect_equal(testinfo(mod2, Theta), testinfo(mod, Theta), tolerance=1e-3)
    expect_equal(fscores(mod2, method='WLE'), fscores(mod, method='WLE'), tolerance=1e-3)
})

test_that('parameter recovery', {
    set.seed(42)
    J <- 10
    N <- 3000
    D <- data.frame(x=rep(0:1, J/2), z=seq(-1, 1, length.out=J), row.names=paste0('I', 1:J))
    beta <- c(.4, -.8, .6)
    loc <- as.vector(cbind(1, as.matrix(D)) %*% beta)
    tau <- c(-.9, .1, .8)
    theta <- rnorm(N)
    sim <- function(a)
        sapply(seq_len(J), function(j){
            z <- cbind(0, sapply(1:3, function(k) k * (a[j] * theta + loc[j]) - a[j] * sum(tau[1:k])))
            P <- exp(z) / rowSums(exp(z))
            rowSums(runif(N) > t(apply(P, 1, cumsum)))
        })
    dat <- sim(rep(1, J))
    colnames(dat) <- rownames(D)
    mod <- fit('rsm', ~ x + z, D, dat, TOL=1e-5, SE=TRUE)
    cfs <- coef(mod, printSE=TRUE)[[1]]
    expect_true(all(abs(cfs['par', 1:3] - beta) < 3 * cfs['SE', 1:3]))
    expect_equal(unname(cfs['par', c('b2', 'b3')]), tau[2:3] - tau[1], tolerance=.1)
    expect_equal(coef(mod, simplify=TRUE)$cov[1], 1, tolerance=.1)
    # the restrictions hold in the population
    expect_gt(anova(mod, fit('rsm', data=dat, TOL=1e-5))$p[2], .01)

    # different slopes, and with items that have two categories
    a <- seq(.8, 1.5, length.out=J)
    dat <- sim(a)
    dat[, 6:10] <- dat[, 6:10] > 1
    colnames(dat) <- rownames(D)
    itemtype <- rep(c('gpcmIRT', '2PL'), each=5)
    mod <- fit(itemtype, ~ x + z, D[1:5, ], dat, TOL=1e-5)
    items <- coef(mod, simplify=TRUE)$items
    expect_equal(unname(items[1:5, 'a1']), a[1:5], tolerance=.15)
    expect_equal(unname(items[1:5, 1:3] %*% c(1, 1, 1))[, 1], loc[1:5], tolerance=.15)
    expect_true(all(items[6:10, 'd'] != 0))
    mod <- fit(itemtype, ~ x + z, D, dat, TOL=1e-5)
    expect_equal(unname(coef(mod, simplify=TRUE)$items[6:10, 'd']), rep(0, 5))
})

test_that('other estimation methods and functions', {
    mod <- fit('rsm', ~ x)
    set.seed(1)
    mh <- fit('rsm', ~ x, method='MHRM', TOL=NULL)
    expect_equal(as.numeric(logLik(mh)), as.numeric(logLik(mod)), tolerance=1e-3)

    group <- rep(c('A', 'B'), length.out=nrow(Science))
    mg <- multipleGroup(Science, 1, group, itemtype='rsm', itemdesign=design, item.formula=~ x,
                        invariance=c('slopes', 'intercepts'), verbose=FALSE, TOL=1e-6)
    expect_equal(coef(mg, simplify=TRUE)$A$items[, 'x'], coef(mg, simplify=TRUE)$B$items[, 'x'])

    # missing responses are imputed with the design
    dat <- Science
    dat[1:20, 1] <- NA
    mod <- fit('gpcmIRT', ~ x, data=dat)
    imp <- imputeMissing(mod, fscores(mod), warn=FALSE)
    expect_false(anyNA(imp))
})

test_that('unsupported input', {
    expect_error(fit('gpcm', ~ x), "polytomous items with the itemtypes 'gpcmIRT' and 'rsm'")
    expect_error(fit(NULL, ~ x), 'only supported for dichotomous')
    expect_error(fit(c('rsm', 'rsm', 'rsm', 'graded'), ~ x), 'only supported for dichotomous')
})
