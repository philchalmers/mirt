# latent means in rotated solutions, and rotation criteria containing log(loadings^2)

set.seed(1)
a <- cbind(c(1.5, 1.2, 1, 1.4, .2, 0, 0, .3), c(0, .2, .3, 0, 1.5, 1, 1.3, 1.1))
d <- matrix(rnorm(8))
dat <- rbind(simdata(a, d, 1000, 'dich'),
             simdata(a, d, 1000, 'dich', mu=c(.8, -.4), sigma=diag(c(1.5, 1))))
group <- rep(c('A', 'B'), each=1000)
mod <- multipleGroup(dat, 2, group, SE=TRUE, verbose=FALSE, quadpts=21,
                     invariance=c('slopes', 'intercepts', 'free_means', 'free_var'))

test_that('rotated means give the same model', {
    cf0 <- coef(mod, simplify=TRUE)$B
    for(rotate in c('oblimin', 'varimax', 'promax')){
        cf <- coef(mod, simplify=TRUE, rotate=rotate, verbose=FALSE)
        # E(a'theta + d) and VAR(a'theta) do not depend on the rotation
        expect_equal(cf$B$items[, 1:2] %*% cf$B$means, cf0$items[, 1:2] %*% cf0$means,
                     tolerance=1e-6)
        expect_equal(cf$B$items[, 1:2] %*% cf$B$cov %*% t(cf$B$items[, 1:2]),
                     cf0$items[, 1:2] %*% cf0$cov %*% t(cf0$items[, 1:2]), tolerance=1e-6)
        # reference group
        expect_equal(as.vector(cf$A$means), c(0, 0))
    }
})

test_that('standard errors of the rotated means', {
    pars <- mod@ParObjects$pars[[2L]]@ParObjects$pars
    acov <- vcov(mod)
    num <- as.integer(sub('.*\\.', '', colnames(acov)))
    F0 <- mirt:::Lambdas(pars, 1:8)
    R0 <- mirt:::Rotate(F0, 'oblimin')
    fn <- function(pars){
        F <- mirt:::Lambdas(pars, 1:8)
        R <- mirt:::Rotate(F, 'oblimin', Tmat=R0$Th, eps=1e-8)
        s <- sign(colSums(unclass(R$loadings) * unclass(R0$loadings)))
        gp <- mirt:::ExtractGroupPars(pars[[9L]])
        s * R$signs * as.vector(t(R$Th) %*% (gp$gmeans / sqrt(diag(gp$gcov))))
    }
    h <- 1e-4
    jac <- sapply(num, function(n){
        up <- down <- pars
        for(i in seq_along(pars)){
            pick <- which(pars[[i]]@parnum == n)
            up[[i]]@par[pick] <- up[[i]]@par[pick] + h
            down[[i]]@par[pick] <- down[[i]]@par[pick] - h
        }
        (fn(up) - fn(down)) / (2*h)
    })
    gpars <- coef(mod, rotate='oblimin', printSE=TRUE, verbose=FALSE)
    expect_equal(unname(gpars$B$GroupPars['par', 1:2]), fn(pars), tolerance=1e-4)
    expect_equal(unname(gpars$B$GroupPars['SE', 1:2]), sqrt(diag(jac %*% acov %*% t(jac))),
                 tolerance=.005)
    expect_true(all(is.na(gpars$A$GroupPars['SE', 1:2])))
})

test_that('fscores() uses the latent means in exploratory multiple-group models', {
    mB <- extract.group(mod, 'B')
    fs0 <- fscores(mB, rotate='none', quadpts=61, theta_lim=c(-8, 8))
    fs1 <- fscores(mB, rotate='oblimin', quadpts=61, theta_lim=c(-8, 8))
    cf0 <- coef(mB, simplify=TRUE)
    cf1 <- coef(mB, simplify=TRUE, rotate='oblimin', verbose=FALSE)
    # EAP scores give the same linear predictor with any rotation
    expect_equal(fs1 %*% t(cf1$items[, 1:2]), fs0 %*% t(cf0$items[, 1:2]), tolerance=1e-3)
    # average of the EAP scores is close to the latent mean
    expect_equal(as.vector(colMeans(fs0)), as.vector(cf0$means), tolerance=.05)
    expect_equal(as.vector(colMeans(fs1)), as.vector(cf1$means), tolerance=.05)
})

test_that('fscores() in exploratory latent regression models and for sum scores', {
    set.seed(2)
    x <- rnorm(800)
    dat2 <- simdata(a, d, itemtype='dich', Theta=cbind(x + rnorm(800), rnorm(800)))
    lr <- mirt(dat2, 2, covdata=data.frame(x=x), formula=~x, verbose=FALSE, quadpts=21)
    linear <- function(rotate, ...){
        items <- coef(lr, simplify=TRUE, rotate=rotate, verbose=FALSE)$items
        fs <- fscores(lr, rotate=rotate, quadpts=61, theta_lim=c(-8, 8), ...)
        fs[, 1:2] %*% t(items[, 1:2])
    }
    expect_equal(linear('oblimin'), linear('none'), tolerance=1e-3)
    expect_equal(linear('oblimin', method='MAP'), linear('none', method='MAP'), tolerance=1e-3)
    expect_equal(linear('oblimin', method='EAPsum'), linear('none', method='EAPsum'),
                 tolerance=1e-3)
    # new response patterns
    fs <- fscores(lr)
    expect_equal(unname(fscores(lr, response.pattern=dat2[1:3, ],
                                covdata=data.frame(x=x[1:3]))[, 1:2]),
                 unname(fs[1:3, ]), tolerance=1e-6)

    mB <- extract.group(mod, 'B')
    items <- function(rotate) coef(mB, simplify=TRUE, rotate=rotate, verbose=FALSE)$items[, 1:2]
    fs0 <- fscores(mB, method='EAPsum', rotate='none', quadpts=61, theta_lim=c(-8, 8))
    fs1 <- fscores(mB, method='EAPsum', rotate='oblimin', quadpts=61, theta_lim=c(-8, 8))
    expect_equal(fs1 %*% t(items('oblimin')), fs0 %*% t(items('none')), tolerance=1e-3)
})

test_that('infomax and McCammon rotations', {
    mA <- extract.group(mod, 'A')
    h2 <- as.vector(summary(mA, rotate='none', verbose=FALSE)$h2)
    F0 <- mirt:::Lambdas(mA@ParObjects$pars, 1:8)
    for(rotate in c('infomaxT', 'infomaxQ', 'mccammon')){
        so <- summary(mA, rotate=rotate, verbose=FALSE)
        L <- unclass(so$rotF)
        expect_equal(as.vector(rowSums((L %*% unclass(so$fcor)) * L)), h2, tolerance=1e-6)
        R <- mirt:::Rotate(F0, rotate)
        expect_true(R$convergence)
        # same minimum from a random start
        set.seed(2)
        R2 <- mirt:::Rotate(F0, rotate, Tmat=GPArotation::Random.Start(2))
        expect_equal(tail(R$Table[, 2], 1), tail(R2$Table[, 2], 1), tolerance=1e-6)
    }
})
