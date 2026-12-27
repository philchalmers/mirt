set.seed(1234)
N <- 600
theta <- matrix(rnorm(N))
a <- matrix(rlnorm(6, .2, .2))
dat <- simdata(a, matrix(rnorm(6)), itemtype='2PL', Theta=theta)
pol <- simdata(a, matrix(c(2.5, 0, -2.5), 6, 3, byrow=TRUE), itemtype='graded', Theta=theta)

test_that('personfit() with missing data equals the shorter test', {
    mod <- mirt(dat, 1, verbose=FALSE)
    dat2 <- dat
    dat2[1:5, 4:6] <- NA
    sv <- mod2values(mod)
    sv$est <- FALSE
    modNA <- mirt(dat2, 1, pars=sv, TOL=NaN, verbose=FALSE)
    short <- mirt(dat[ ,1:3], 1, pars=sv2 <- {
        tmp <- mirt(dat[ ,1:3], 1, pars='values')
        tmp$value <- c(sv$value[sv$item %in% colnames(dat)[1:3]], 0, 1)
        tmp$est <- FALSE
        tmp
    }, TOL=NaN, verbose=FALSE)
    Theta <- matrix(seq(-1, 1, length.out=N))
    stats <- c('outfit', 'z.outfit', 'infit', 'z.infit', 'Zh')
    expect_equal(personfit(modNA, Theta=Theta)[1:5, stats], personfit(short, Theta=Theta)[1:5, stats])
})

test_that('X2 and G2 use mincell.X2', {
    mod <- mirt(pol, 1, verbose=FALSE)
    for(min in c(0, 2, 10)){
        tab <- itemfit(mod, 'X2', which.items=1, return.tables=TRUE, mincell.X2=min)
        fit <- itemfit(mod, c('X2', 'G2'), which.items=1, mincell.X2=min)
        X2 <- sum(sapply(tab, function(x) sum(x$z.Residual^2)))
        expect_equal(fit$X2, X2)
        expect_equal(fit$df.X2, sum(sapply(tab, nrow) - 1) - 4)
        # no observations are lost when categories are combined
        expect_equal(sum(sapply(tab, function(x) sum(x$Observed))), N)
        expect_equal(sum(sapply(tab, function(x) sum(x$Expected))), N)
        expect_true(min(unlist(lapply(tab, function(x) x$Expected))) >= min)
    }
})

test_that('itemfit() inputs reach multiple-group models', {
    group <- rep(c('A', 'B'), N/2)
    mod <- multipleGroup(dat, 1, group, verbose=FALSE)
    fit <- itemfit(mod, which.items=c(2, 5))
    all <- itemfit(mod)
    expect_equal(fit$A$item, colnames(dat)[c(2, 5)])
    expect_equal(fit$B$S_X2, all$B$S_X2[c(2, 5)])
    p1 <- itemfit(mod, 'X2*', which.items=1, ETrange=c(-1, 1), ETpoints=5, boot=2)
    expect_equal(nrow(p1$A), 1)
})

test_that('extract.group() keeps the constraints within a group', {
    group <- rep(c('A', 'B'), N/2)
    mod <- multipleGroup(dat, 'F = 1-6\nCONSTRAIN = (1-6, a1)', group, verbose=FALSE)
    for(g in c('A', 'B')){
        ext <- extract.group(mod, g)
        single <- mirt(dat[group == g, ], 'F = 1-6\nCONSTRAIN = (1-6, a1)', verbose=FALSE)
        expect_equal(extract.mirt(ext, 'df'), extract.mirt(single, 'df'))
        expect_equal(extract.mirt(ext, 'constrain'), extract.mirt(single, 'constrain'), ignore_attr=TRUE)
        expect_equal(logLik(ext), logLik(single), tolerance=1e-4)
    }
})

test_that('JSI with items that have no single slope', {
    mod <- mirt(pol[ ,1:4], 1, itemtype=c('graded', 'graded', 'graded', 'gsequential'), verbose=FALSE)
    JSI <- residuals(mod, type='JSI', verbose=FALSE)
    expect_true(all(is.na(JSI[4, 1:3])))
    expect_true(all(is.finite(JSI[1, 2:3])))
})
