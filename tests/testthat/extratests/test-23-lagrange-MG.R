test_that('lagrange() DIF score tests match an independent computation', {
    set.seed(42)
    n <- 4; N <- 400
    a <- matrix(c(1, 1.2, .8, 1.5)); d <- matrix(c(-.5, 0, .5, 1)); d2 <- d
    d2[1] <- d[1] + .3
    dat <- rbind(simdata(a, d, N, '2PL'), simdata(a, d2, N, '2PL', mu=.3))
    colnames(dat) <- paste0('Item_', 1:n)
    group <- rep(c('G1', 'G2'), each=N)
    mod <- multipleGroup(dat, 1, group, verbose=FALSE, TOL=1e-8,
                         invariance=c(colnames(dat), 'free_means', 'free_var'))
    v <- mod2values(mod)
    pd <- v$parnum[v$item == 'Item_1' & v$parname == 'd' & v$group == 'G2']
    pa <- v$parnum[v$item == 'Item_1' & v$parname == 'a1' & v$group == 'G2']

    # each element of a parnum list is its own hypothesis
    joint <- lagrange(mod, list(pa, pd))
    expect_equal(joint$X2, c(lagrange(mod, pa)$X2, lagrange(mod, pd)$X2), tolerance=1e-6)

    # independent score test for item 1's G2 intercept: hand-coded marginal
    # likelihood, numerical gradient/Hessian, and the constrained parameterization
    cf <- coef(mod, simplify=TRUE)
    th <- seq(-6, 6, length.out=61)
    LLg <- function(A, D, mu, s2, X){
        w <- dnorm(th, mu, sqrt(s2)) / sum(dnorm(th)) # as scaled in mirt
        P <- plogis(outer(th, A) + matrix(D, length(th), length(D), byrow=TRUE))
        L <- X %*% t(log(P)) + (1 - X) %*% t(log(1 - P))
        sum(log(exp(L) %*% w))
    }
    X1 <- dat[group == 'G1', ]; X2 <- dat[group == 'G2', ]
    # free parameters: a(1:4) shared, d(2:4) shared, d1 for G1, d1 for G2, G2 mean/var
    p0 <- c(cf$G1$items[,'a1'], cf$G1$items[2:4,'d'], cf$G1$items[1,'d'],
            cf$G2$items[1,'d'], cf$G2$means, cf$G2$cov)
    LL <- function(p) LLg(p[1:4], c(p[8], p[5:7]), 0, 1, X1) +
        LLg(p[1:4], c(p[9], p[5:7]), p[10], p[11], X2)
    expect_equal(LL(p0), extract.mirt(mod, 'logLik'), tolerance=1e-6)
    g <- numerical_deriv(p0, LL)
    H <- numerical_deriv(p0, LL, gradient=FALSE)
    # d1 in G1 and G2 were equated, so both gradients are non-zero (and sum to zero)
    expect_equal(g[8], -g[9], tolerance=1e-3)
    S <- replace(numeric(length(g)), 8:9, g[8:9])
    score <- drop(S %*% solve(-H) %*% S)
    expect_equal(joint$X2[2], score, tolerance=1e-3)
})
