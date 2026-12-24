# numerical gradient of the observed log-likelihood for the estimated parameters
LL_grad <- function(mod, pick, fit, h = 1e-3){
    sv <- mod2values(mod)
    LL <- function(i, x){
        sv$value[i] <- sv$value[i] + x
        logLik(fit(pars=sv, TOL=NaN))
    }
    sapply(which(sv$parname %in% pick & sv$est), function(i) (LL(i, h) - LL(i, -h)) / (2*h))
}

test_that('mixture models with product terms', {
    set.seed(3)
    N <- 1000
    a <- cbind(c(1,1.4,1.2,1,1.3,1.1), c(.6,.6,0,0,0,0))
    d <- c(-1.5, 0, 1.5, .75, -.75, 0)
    gen <- function(theta, d)
        sapply(1:6, function(j) rbinom(N, 1, plogis(a[j,1]*theta + a[j,2]*theta^2 + d[j])))
    dat <- rbind(gen(rnorm(N), d), gen(rnorm(N), -d))
    colnames(dat) <- paste0('Item_', 1:6)
    model <- mirt.model('F = 1-6
                        (F*F) = 1-2
                        PRIOR = (1-6, a1, lnorm, .2, .3), (1-2, a2, norm, 0, .5)')
    mod <- multipleGroup(dat, model, dentype='mixture-2', verbose=FALSE)
    expect_true(extract.mirt(mod, 'converged'))

    # likelihood and scores computed by hand
    Theta <- mod@Model$Theta[,1]
    cfs <- coef(mod, simplify=TRUE, digits=Inf)
    joint <- lapply(1:2, function(g){
        its <- cfs[[g]]$items
        eta <- sapply(1:6, function(j) its[j,1]*Theta + its[j,2]*Theta^2 + its[j,3])
        L <- exp(plogis(eta, log.p=TRUE) %*% t(dat) + plogis(-eta, log.p=TRUE) %*% t(1 - dat))
        t(L * as.vector(mod@Internals$Prior[[g]]))
    })
    total <- rowSums(joint[[1]]) + rowSums(joint[[2]])
    expect_equal(sum(log(total)), logLik(mod), tolerance=1e-6)
    eap <- as.vector((joint[[1]] + joint[[2]]) %*% Theta / total)
    fs <- fscores(mod, verbose=FALSE)
    expect_equal(as.vector(fs), eap, tolerance=1e-6)
    expect_equal(as.vector(fscores(mod, method='classify', verbose=FALSE)[,1]),
                 rowSums(joint[[1]]) / total, tolerance=1e-6)
    expect_gt(cor(fscores(mod, method='EAPsum', verbose=FALSE), fs)[1], .95)
    for(type in c('normal', 'MH')){
        set.seed(1)
        pv <- fscores(mod, plausible.draws=20, plausible.type=type, verbose=FALSE)
        expect_lt(abs(mean(rowMeans(do.call(cbind, pv)) - eap)), .03)
    }
})

test_that('product terms with estimated latent distribution parameters', {
    set.seed(3)
    dat <- simdata(matrix(1, 5), matrix(rnorm(5)), 1000, '2PL')
    group <- rep(c('a', 'b'), 500)
    model <- mirt.model('F = 1-5
                        (F*F) = 1-2')
    inv <- c('slopes', 'intercepts', 'free_means', 'free_var')
    fit <- function(...) multipleGroup(dat, model, group=group, invariance=inv,
                                       verbose=FALSE, ...)
    mod <- fit(TOL=1e-5)
    expect_true(extract.mirt(mod, 'converged'))
    expect_equal(LL_grad(mod, c('MEAN_1', 'COV_11'), fit), c(0, 0), tolerance=.05)

    # latent interaction with correlated factors
    a <- cbind(rep(1:0, each=4), rep(0:1, each=4))
    dat <- simdata(a, matrix(0, 8), 1000, '2PL', sigma=matrix(c(1, .5, .5, 1), 2))
    model <- mirt.model('F1 = 1-4
                        F2 = 5-8
                        (F1*F2) = 1,5
                        COV = F1*F2')
    fit <- function(...) mirt(dat, model, verbose=FALSE, quadpts=21, ...)
    mod <- fit(TOL=1e-6, SE=TRUE, technical=list(NCYCLES=2000))
    expect_equal(coef(mod, simplify=TRUE)$cov[2,1], .5, tolerance=.35)
    expect_equal(LL_grad(mod, 'COV_21', fit), 0, tolerance=.1)
    expect_true(all(is.finite(sqrt(diag(vcov(mod))))))
})

test_that('plausible values for lone response patterns', {
    dat <- expand.table(LSAT7)
    mod <- mirt(dat, 1, verbose=FALSE)
    rp <- rbind(c(1, NA, 0, 1, 1), c(0, 1, 1, NA, 0), c(1, 1, 1, 1, 1))
    for(type in c('normal', 'MH')){
        for(i in 1:3){
            pv <- fscores(mod, response.pattern=rp[i,], plausible.draws=1, plausible.type=type)
            expect_equal(dim(pv), c(1L, 1L))
            fs <- fscores(mod, response.pattern=rp[i,])
            set.seed(i)
            pv <- unlist(fscores(mod, response.pattern=rp[i,], plausible.draws=2000,
                                 plausible.type=type))
            expect_equal(length(pv), 2000L)
            expect_lt(abs(mean(pv) - fs[1]), .12)
            expect_equal(sd(pv), unname(fs[2]), tolerance=.12)
        }
        expect_equal(dim(fscores(mod, response.pattern=rp, plausible.draws=1,
                                 plausible.type=type)), c(3L, 1L))
    }
    expect_equal(dim(fscores(mod, response.pattern=rp[1,], method='plausible')), c(1L, 1L))

    # latent regression
    set.seed(1)
    X <- data.frame(X=rnorm(500))
    datlr <- simdata(matrix(1, 8), matrix(rnorm(8)), 500, '2PL', Theta=matrix(X$X + rnorm(500)))
    modlr <- mirt(datlr, 1, 'Rasch', covdata=X, formula=~X, verbose=FALSE)
    pv <- fscores(modlr, response.pattern=datlr[1,], covdata=X[1, , drop=FALSE],
                  plausible.draws=1000)
    fs <- fscores(modlr, response.pattern=datlr[1,], covdata=X[1, , drop=FALSE])
    expect_equal(dim(pv[[1]]), c(1L, 1L))
    expect_lt(abs(mean(unlist(pv)) - fs[1]), .12)
})

test_that('return.acov with few multidimensional response patterns', {
    set.seed(1)
    a <- cbind(rep(1:0, each=4), rep(0:1, each=4))
    dat <- simdata(a, matrix(0, 8), 500, '2PL')
    mod <- mirt(dat, 'F1 = 1-4
                      F2 = 4-8', verbose=FALSE, quadpts=21)
    full <- fscores(mod, return.acov=TRUE, quadpts=21)
    for(n in 1:5)
        expect_equal(fscores(mod, response.pattern=dat[seq_len(n), , drop=FALSE],
                             return.acov=TRUE, quadpts=21),
                     full[seq_len(n)], tolerance=1e-6, ignore_attr=TRUE)
    uni <- mirt(dat, 1, verbose=FALSE)
    SE <- fscores(uni, response.pattern=dat[1,])[2]
    expect_equal(sqrt(fscores(uni, response.pattern=dat[1,], return.acov=TRUE)[[1]][1]),
                 SE, tolerance=1e-5, ignore_attr=TRUE)
})
