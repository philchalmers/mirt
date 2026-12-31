# standard errors of the unrotated loadings in summary(), and extract.mirt(mod, 'F') for mixtures

# closed form for one factor, where F = u / sqrt(1.702^2 + u^2) and u = a * sqrt(v)
loading_SE <- function(mod, group, items){
    V <- vcov(mod)
    nums <- lapply(strsplit(colnames(V), '\\.'), function(x) as.integer(x[-1L]))
    column <- function(num) which(sapply(nums, function(x) num %in% x))
    vals <- mod2values(mod)
    vals <- vals[vals$group == group, ]
    v <- vals[vals$parname == 'COV_11', ]
    sapply(items, function(item){
        a <- vals[vals$item == item & vals$parname == 'a1', ]
        u <- a$value * sqrt(v$value)
        g <- numeric(ncol(V))
        g[column(a$parnum)] <- sqrt(v$value)
        if(v$est) g[column(v$parnum)] <- a$value / (2 * sqrt(v$value))
        g <- g * 1.702^2 / (1.702^2 + u^2)^1.5
        sqrt(as.vector(g %*% V %*% g))
    }, USE.NAMES=FALSE)
}

set.seed(1)
a <- matrix(c(1, 1.5, .8, 1.2, 2, 1))
d <- matrix(c(0, .5, -.5, 1, -1, 0))
dat <- rbind(simdata(a, d, 500, 'dich'),
             simdata(a, d, 500, 'dich', mu=.5, sigma=matrix(1.5)))
group <- rep(c('A', 'B'), each=500)

test_that('multiple-group models', {
    mod <- multipleGroup(dat, 1, group, SE=TRUE, verbose=FALSE,
                         invariance=c('slopes', 'intercepts', 'free_means', 'free_var'))
    so <- summary(mod, verbose=FALSE)
    for(g in 1:2){
        expect_equal(as.vector(so[[g]]$SE.F), loading_SE(mod, c('A', 'B')[g], colnames(dat)),
                     tolerance=1e-5)
        expect_equal(dimnames(so[[g]]$SE.F), list(colnames(dat), 'SE.F1'))
    }
    expect_output(summary(mod), 'SE.F1')
    expect_null(summary(mod, SE=FALSE, verbose=FALSE)[[1L]]$SE.F)

    # independent groups are the same as separate models
    mod2 <- multipleGroup(dat, 1, group, SE=TRUE, verbose=FALSE)
    modB <- mirt(dat[group == 'B', ], 1, SE=TRUE, verbose=FALSE)
    expect_equal(as.vector(summary(mod2, verbose=FALSE)[[2L]]$SE.F),
                 as.vector(summary(modB, verbose=FALSE)$SE.F), tolerance=.01)

    # exploratory, without a rotation
    mod3 <- multipleGroup(dat, 2, group, SE=TRUE, verbose=FALSE, quadpts=15, TOL=1e-3,
                          invariance=c('slopes', 'intercepts'))
    so3 <- summary(mod3, rotate='none', verbose=FALSE)
    expect_equal(dim(so3[[1L]]$SE.F), c(6L, 2L))
    expect_equal(so3[[1L]]$SE.F, so3[[2L]]$SE.F)
})

test_that('single group models', {
    # the same model identified with the latent variance or with the first slope
    mod1 <- mirt(dat, 1, SE=TRUE, verbose=FALSE, TOL=1e-8, quadpts=61)
    mod2 <- mirt(dat, mirt.model('F = 1-6
                                  START = (1, a1, 1.7)
                                  FIXED = (1, a1)
                                  FREE = (GROUP, COV_11)'),
                 SE=TRUE, verbose=FALSE, TOL=1e-8, quadpts=61)
    so1 <- summary(mod1, verbose=FALSE)
    so2 <- summary(mod2, verbose=FALSE)
    expect_equal(as.vector(so1$rotF), as.vector(so2$rotF), tolerance=1e-3)
    expect_equal(so1$SE.F[-1L], so2$SE.F[-1L], tolerance=1e-3)
    expect_true(is.na(so2$SE.F[1L]))

    # the loadings of an item with two slopes depend on both slopes
    mod <- mirt(dat, mirt.model('F1 = 1-4
                                 F2 = 4-6'), SE=TRUE, verbose=FALSE, quadpts=21)
    so <- summary(mod, verbose=FALSE)
    pars <- mod2values(mod)
    pars <- pars[pars$item == 'Item_4' & pars$parname %in% c('a1', 'a2'), ]
    pick <- match(paste0(pars$parname, '.', pars$parnum), colnames(vcov(mod)))
    V <- vcov(mod)[pick, pick]
    x <- pars$value / 1.702
    J <- (diag(2) - outer(x, x) / (1 + sum(x^2))) / sqrt(1 + sum(x^2)) / 1.702
    expect_equal(unname(so$SE.F[4L, ]), sqrt(diag(J %*% V %*% t(J))), tolerance=1e-5)
    expect_true(all(is.na(so$SE.F[1:3, 2L])))
})

test_that('product terms', {
    mod <- mirt(dat, mirt.model('F = 1-6
                                 (F*F) = 5-6'), SE=TRUE, verbose=FALSE)
    so <- summary(mod, verbose=FALSE)
    expect_equal(is.na(unname(so$SE.F)), cbind(rep(FALSE, 6), rep(c(TRUE, FALSE), c(4, 2))))
})

test_that('mixture models', {
    set.seed(1)
    cls <- rbinom(2000, 1, .4)
    Theta <- matrix(ifelse(cls == 1, rnorm(2000, 1.5, .6), rnorm(2000)))
    mdat <- simdata(a, d, 2000, 'dich', Theta=Theta)
    mod <- multipleGroup(mdat, 1, dentype='mixture-2', SE=TRUE, verbose=FALSE,
                         invariance=c(colnames(mdat), 'free_means', 'free_var'),
                         technical=list(NCYCLES=5000))
    so <- summary(mod, verbose=FALSE)
    classes <- extract.mirt(mod, 'groupNames')
    F <- extract.mirt(mod, 'F')
    expect_length(F, 2L)
    for(g in 1:2){
        expect_equal(F[[g]], so[[g]]$rotF)
        expect_equal(as.vector(so[[g]]$SE.F), loading_SE(mod, classes[g], colnames(mdat)),
                     tolerance=1e-5)
    }
    expect_length(extract.mirt(mod, 'Frot'), 2L)
})
