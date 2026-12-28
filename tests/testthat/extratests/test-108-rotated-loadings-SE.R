# delta method standard errors for rotated loadings, slopes, and factor correlations

# reference: repeat the rotation after shifting each parameter
brute_SE <- function(mod, rotate, ...){
    pars <- mod@ParObjects$pars
    J <- length(pars) - 1L
    acov <- vcov(mod)
    num <- as.integer(sub('.*\\.', '', colnames(acov)))
    F0 <- mirt:::Lambdas(pars, 1:J)
    R0 <- mirt:::Rotate(F0, rotate, ...)
    fn <- function(pars){
        F <- mirt:::Lambdas(pars, 1:J)
        # strict tolerance; GPArotation warns when it cannot be reached exactly
        R <- suppressWarnings(mirt:::Rotate(F, rotate, Tmat=R0$Th, eps=1e-7, maxit=1000, ...))
        L <- unclass(R$loadings)
        s <- sign(colSums(L * unclass(R0$loadings)))
        L <- t(t(L) * s)
        a <- L / sqrt(1 - rowSums(F^2)) / mirt:::Lambdas_scale(pars, ncol(F)) * 1.702
        c(L, a, s * t(s * unclass(R$Phi)))
    }
    h <- 1e-3
    jac <- sapply(num, function(n){
        up <- down <- pars
        for(i in 1:J){
            pick <- which(pars[[i]]@parnum == n)
            up[[i]]@par[pick] <- up[[i]]@par[pick] + h
            down[[i]]@par[pick] <- down[[i]]@par[pick] - h
        }
        (fn(up) - fn(down)) / (2*h)
    })
    ses <- sqrt(rowSums((jac %*% acov) * jac))
    n <- J * ncol(F0)
    list(SE.F=ses[1:n], SE.a=ses[n + 1:n], SE.fcor=ses[-(1:(2*n))])
}

set.seed(1234)
a <- cbind(c(1.5, 1.2, 1, 1.4, .2, 0, 0, .3), c(0, .2, .3, 0, 1.5, 1, 1.3, 1.1))
d <- cbind(rnorm(8), NA, NA)
d[2, ] <- c(1.5, 0, -1.5)
d[6, ] <- c(0, .5, -.5)
itemtype <- rep('dich', 8)
itemtype[2] <- 'graded'
itemtype[6] <- 'gpcm'
dat <- simdata(a, d, 1000, itemtype, sigma=matrix(c(1, .4, .4, 1), 2))
itemtype[itemtype == 'dich'] <- '2PL'
mod <- mirt(dat, 2, itemtype, SE=TRUE, verbose=FALSE, quadpts=21)

test_that('rotated standard errors match repeated rotations', {
    Target <- cbind(rep(c(.6, 0), each=4), rep(c(0, .6), each=4))
    configs <- list(list('oblimin'), list('varimax'), list('geominQ'),
                    list('oblimin', normalize=TRUE), list('geominQ', delta=.05),
                    list('targetQ', Target=Target), list('targetT', Target=-Target))
    for(cfg in configs){
        so <- do.call(mirt:::rotated_solution, c(list(mod, cfg[[1L]]), cfg[-1L]))
        ref <- do.call(brute_SE, c(list(mod), cfg))
        expect_equal(as.vector(so$SE.F), ref$SE.F, tolerance=.005)
        expect_equal(as.vector(so$SE.a), ref$SE.a, tolerance=.005)
        if(grepl('T$|varimax', cfg[[1L]])) expect_null(so$SE.fcor)
        else expect_equal(so$SE.fcor[2, 1], ref$SE.fcor[2], tolerance=.005)
    }
})

test_that('standard errors do not depend on the starting orientation', {
    # quartimin and oblimin with gam = 0 are the same criterion
    so1 <- summary(mod, rotate='oblimin', verbose=FALSE)
    so2 <- summary(mod, rotate='quartimin', verbose=FALSE)
    expect_equal(so1$SE.F, so2$SE.F, tolerance=1e-4)
    so3 <- summary(mod, rotate='oblimin', Tmat=matrix(c(0, 1, 1, 0), 2), verbose=FALSE)
    expect_equal(unname(unclass(so1$SE.F))[, 2:1], unname(unclass(so3$SE.F)), tolerance=1e-3)
})

test_that('promax standard errors', {
    # similar to the oblimin solution for these data
    so <- summary(mod, rotate='promax', verbose=FALSE)
    expect_equal(dim(so$SE.F), c(8L, 2L))
    expect_true(all(so$SE.F > 0 & so$SE.F < .3))
    expect_true(so$SE.fcor[2, 1] > 0 && so$SE.fcor[2, 1] < .3)
    expect_equal(as.vector(so$SE.F),
                 as.vector(summary(mod, rotate='oblimin', verbose=FALSE)$SE.F), tolerance=.2)
})

test_that('summary() and coef() output', {
    so <- summary(mod, verbose=FALSE)
    expect_equal(colnames(so$SE.F), c('SE.F1', 'SE.F2'))
    expect_output(summary(mod), 'Standard errors of the factor correlations')
    expect_null(summary(mod, SE=FALSE, verbose=FALSE)$SE.F)

    cfs <- coef(mod, rotate='oblimin', printSE=TRUE, verbose=FALSE)
    expect_equal(rownames(cfs[[1L]]), c('par', 'SE'))
    expect_equal(unname(cfs$GroupPars['SE', 'COV_21']), so$SE.fcor[2, 1], tolerance=1e-6)
    cfs0 <- coef(mod, printSE=TRUE)
    # intercepts are not affected by the rotation
    expect_equal(cfs[[2L]][, c('d1', 'd2', 'd3')], cfs0[[2L]][, c('d1', 'd2', 'd3')])
    CIs <- coef(mod, rotate='oblimin', verbose=FALSE)
    expect_equal(unname(CIs[[3L]]['CI_97.5', 'a1'] - CIs[[3L]]['par', 'a1']),
                 unname(cfs[[3L]]['SE', 'a1']) * qnorm(.975))

    # without an information matrix
    mod0 <- mirt(dat, 2, itemtype, verbose=FALSE, quadpts=21)
    expect_null(summary(mod0, verbose=FALSE)$SE.F)
    expect_equal(rownames(coef(mod0, rotate='oblimin', verbose=FALSE)[[1L]]), 'par')
})

test_that('no standard errors when the rotation is not unique', {
    # with two factors any rotation satisfies the bifactorT criterion
    so <- summary(mod, rotate='bifactorT', verbose=FALSE)
    expect_null(so$SE.F)
    expect_output(summary(mod, rotate='bifactorT'), 'Standard errors not available')
})

test_that('exploratory multiple-group and mixture models', {
    group <- rep(c('G1', 'G2'), 500)
    mg <- multipleGroup(dat, 2, group, itemtype=itemtype, SE=TRUE, verbose=FALSE, quadpts=15,
                        invariance=c('slopes', 'intercepts'))
    so <- summary(mg, verbose=FALSE)
    expect_equal(so[[1L]]$SE.F, so[[2L]]$SE.F)
    # all parameters are equal across the groups, so this is the single group model
    so1 <- summary(mirt(dat, 2, itemtype, SE=TRUE, verbose=FALSE, quadpts=15), verbose=FALSE)
    expect_equal(as.vector(so[[1L]]$SE.F), as.vector(so1$SE.F), tolerance=.01)
    cfs <- coef(mg, rotate='oblimin', printSE=TRUE, verbose=FALSE)
    expect_equal(unname(cfs[[2L]]$GroupPars['SE', 'COV_21']), so[[2L]]$SE.fcor[2, 1],
                 tolerance=1e-6)

    # the class proportion is not replaced by the factor correlations
    mix <- mirt(dat[, c(1, 3:5, 7, 8)], 2, dentype='mixture-2', verbose=FALSE, quadpts=9,
                technical=list(NCYCLES=10, warn=FALSE, message=FALSE))
    expect_no_warning(cfs <- coef(mix, rotate='oblimin', verbose=FALSE))
    expect_equal(cfs[[1L]]$GroupPars[, 'PI'], coef(mix)[[1L]]$GroupPars[, 'PI'])
})
