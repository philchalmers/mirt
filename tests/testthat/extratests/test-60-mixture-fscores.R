# class-specific posterior moments on the unrotated metric
mix_post <- function(mod){
    pis <- extract.mirt(mod, 'pis')
    class(mod) <- 'SingleGroupClass'
    mirt:::mixture_posterior(mod, pis=pis)
}

set.seed(1234)
N <- 600
a <- cbind(rep(c(1.8, 0), each=4), rep(c(0, 1.8), each=4))
d <- matrix(seq(-1.5, 1.5, length.out=8))
dat2 <- rbind(simdata(a, d, N, '2PL'), simdata(a, -d, N, '2PL'))
mod2 <- multipleGroup(dat2, 2, dentype='mixture-2', verbose=FALSE,
                      quadpts=15, TOL=.001)

dat1 <- expand.table(LSAT7)
set.seed(1)
mod1 <- multipleGroup(dat1, 1, dentype='mixture-2', verbose=FALSE)

test_that('exploratory mixture rotations', {
    smod <- mod2
    class(smod) <- 'SingleGroupClass'
    so <- summary(mod2, rotate='oblimin', verbose=FALSE)
    rots <- mirt:::mixture_rotations(smod, 'oblimin')
    L1 <- unclass(so[[1]]$rotF)
    for(g in 1:2){
        # slopes and traits are transformed so that the linear predictors do not change
        A <- coef(mod2, simplify=TRUE, rotate='none')[[g]]$items[,1:2]
        M <- rots[[g]]
        L <- A %*% solve(M)
        L <- L / 1.702
        L <- L / sqrt(1 + rowSums((A / 1.702)^2))
        # same loadings as summary(), up to the order and sign of the factors
        phi <- abs(crossprod(L, unclass(so[[g]]$rotF)))
        ord <- apply(phi, 1, which.max)
        expect_equal(sort(ord), 1:2, ignore_attr=TRUE)
        expect_equal(abs(L), abs(unclass(so[[g]]$rotF))[,ord], tolerance=1e-4,
                     ignore_attr=TRUE)
        # factors match those in the first class
        expect_true(all(diag(crossprod(L1, L)) > 0))
        expect_equal(cov2cor(M %*% t(M)), unclass(so[[g]]$fcor)[ord, ord] *
                         outer(sign(diag(crossprod(L, unclass(so[[g]]$rotF)[,ord]))),
                               sign(diag(crossprod(L, unclass(so[[g]]$rotF)[,ord])))),
                     tolerance=1e-4, ignore_attr=TRUE)
    }
    expect_null(mirt:::mixture_rotations(smod, 'none'))
    expect_equal(mirt:::match_columns(rbind(c(.1,.9,.2), c(.2,.1,.8), c(.7,.3,.1))),
                 c(2, 3, 1))
})

test_that('exploratory mixture scores', {
    smod <- mod2
    class(smod) <- 'SingleGroupClass'
    post <- mix_post(mod2)
    for(rotate in c('none', 'oblimin', 'varimax')){
        rots <- mirt:::mixture_rotations(smod, rotate)
        if(is.null(rots)) rots <- list(diag(2), diag(2))
        mus <- lapply(1:2, function(g) post$mus[[g]] %*% t(rots[[g]]))
        fs <- fscores(mod2, rotate=rotate, full.scores.SE=TRUE, verbose=FALSE)
        expect_equal(post$pclass[,1] * mus[[1]] + post$pclass[,2] * mus[[2]],
                     fs[,1:2], tolerance=1e-5, ignore_attr=TRUE)
        acov <- fscores(mod2, rotate=rotate, return.acov=TRUE, verbose=FALSE)
        expect_equal(sqrt(t(sapply(acov, diag))), fs[,3:4], tolerance=1e-5,
                     ignore_attr=TRUE)
    }

    # first class agrees with scoring the extracted single-group model
    cls1 <- fscores(extract.group(mod2, 'MIXTURE_1'), rotate='oblimin', verbose=FALSE)
    rots <- mirt:::mixture_rotations(smod, 'oblimin')
    expect_equal(post$mus[[1]] %*% t(rots[[1]]), unclass(cls1), tolerance=.02,
                 ignore_attr=TRUE)

    fs <- fscores(mod2, verbose=FALSE)
    expect_equal(fscores(mod2, response.pattern=dat2[1:3,])[,1:2], fs[1:3,],
                 tolerance=1e-5, ignore_attr=TRUE)
    expect_equal(c(fscores(mod2, response.pattern=dat2[2,])[,1:2]), c(fs[2,]),
                 tolerance=1e-5, ignore_attr=TRUE)
    sums <- fscores(mod2, method='EAPsum', verbose=FALSE)
    expect_equal(dim(sums), c(2*N, 2L))
    expect_true(all(is.finite(sums)))
    cls <- fscores(mod2, method='classify', verbose=FALSE)
    expect_equal(unname(cls), post$pclass, tolerance=1e-5, ignore_attr=TRUE)
})

test_that('plausible values for exploratory mixtures', {
    fs <- fscores(mod2, full.scores.SE=TRUE, verbose=FALSE)
    for(type in c('normal', 'MH')){
        set.seed(1)
        pv <- fscores(mod2, plausible.draws=20, plausible.type=type, verbose=FALSE)
        expect_equal(length(pv), 20L)
        expect_equal(dim(pv[[1]]), c(2*N, 2L))
        pvs <- simplify2array(pv)
        expect_equal(colMeans(apply(pvs, 1:2, mean) - fs[,1:2]), c(0, 0),
                     tolerance=.03, ignore_attr=TRUE)
        expect_equal(sqrt(mean(apply(pvs, 1:2, var)) / mean(fs[,3:4]^2)), 1, tolerance=.05)
        expect_true(all(diag(cor(apply(pvs, 1:2, mean), fs[,1:2])) > .95))
    }
})

test_that('Metropolis-Hastings plausible values for mixtures', {
    pat <- unique(dat1)
    n <- 2000
    big <- pat[rep(seq_len(nrow(pat)), each=n), ]
    id <- rep(seq_len(nrow(pat)), each=n)
    for(wt in list(rep(1, 5), c(1, .5, 1, 2, 1))){
        fs <- fscores(mod1, response.pattern=pat, item_weights=wt)
        set.seed(2)
        pv <- fscores(mod1, response.pattern=big, plausible.draws=1, plausible.type='MH',
                      item_weights=wt)
        expect_equal(dim(pv), c(nrow(big), 1L))
        z <- (tapply(pv[,1], id, mean) - fs[,1]) / (fs[,2] / sqrt(n))
        expect_lt(max(abs(z)), 4.5)
        expect_equal(range(tapply(pv[,1], id, sd) / fs[,2]), c(1, 1), tolerance=.1)
    }
    # reproducible, and accepts the sampler controls
    ctrl <- list(BURNIN=20, MHDRAWS=2, MHcand=1)
    set.seed(3)
    pv1 <- fscores(mod1, plausible.draws=2, plausible.type='MH', technical=ctrl)
    set.seed(3)
    pv2 <- fscores(mod1, plausible.draws=2, plausible.type='MH', technical=ctrl)
    expect_equal(pv1, pv2)
    expect_error(fscores(mod1, plausible.draws=1, plausible.type='other'), 'not supported')

    # empty response vectors are returned as NA
    miss <- dat1
    miss[c(3, 10), ] <- NA
    modm <- suppressWarnings(multipleGroup(miss, 1, dentype='mixture-2', verbose=FALSE,
                                           technical=list(removeEmptyRows=TRUE)))
    pv <- fscores(modm, plausible.draws=1, plausible.type='MH')
    expect_equal(nrow(pv), nrow(dat1))
    expect_equal(which(is.na(pv[,1])), c(3L, 10L), ignore_attr=TRUE)
})

test_that('mixture scores for lone response patterns', {
    rp <- rbind(c(1, NA, 0, 1, 1), c(0, 1, 1, NA, 0))
    both <- fscores(mod1, response.pattern=rp)
    expect_equal(fscores(mod1, response.pattern=rp[1,]), both[1, , drop=FALSE],
                 tolerance=1e-6, ignore_attr=TRUE)
    expect_equal(fscores(mod1, response.pattern=rp[2,]), both[2, , drop=FALSE],
                 tolerance=1e-6, ignore_attr=TRUE)
    # one row of plausible values per supplied pattern
    expect_equal(dim(fscores(mod1, response.pattern=rp, plausible.draws=1)), c(2L, 1L))
    pv <- fscores(mod1, response.pattern=rp[1,], plausible.draws=3, plausible.type='MH')
    expect_equal(sapply(pv, nrow), c(1L, 1L, 1L))
})
