# Thissen and Steinberg (1984) multiple-choice model (itemtype = 'mcm')

simMCM <- function(N, key, seed){
    set.seed(seed)
    J <- length(key); K <- 4L
    dat0 <- data.frame(matrix(sample(1:K, 100*J, TRUE), 100))
    sv <- mirt(dat0, 1, itemtype='mcm', key=key, pars='values')
    for(j in 1:J){
        ak <- c(0, runif(K, 1, 2.5)); ak[key[j] + 1L] <- K
        sv$value[sv$item == paste0('X', j)] <- c(rlnorm(1, log(.7), .2), ak,
                                                 c(0, rnorm(K, -1, .5)), c(0, rnorm(K-1, 0, .5)))
    }
    gen <- mirt(dat0, 1, itemtype='mcm', key=key, pars=sv, TOL=NaN, verbose=FALSE)
    list(dat=simdata(model=gen, N=N), gen=gen)
}

add_mcm_priors <- function(sv){
    pick <- grepl('^[td][0-9]+$', sv$parname) & sv$est
    sv$prior.type[pick] <- 'norm'
    sv$prior_1[pick] <- 0
    sv$prior_2[pick] <- ifelse(substr(sv$parname[pick], 1, 1) == 't', 1, 2)
    sv
}

test_that('mcm analytic derivatives match numerical derivatives', {
    set.seed(1)
    dat <- data.frame(matrix(sample(1:4, 400, TRUE), 100))
    for(nfact in 1:2){
        mod <- mirt(dat, nfact, itemtype='mcm', TOL=NaN, verbose=FALSE)
        x <- extract.item(mod, 1)
        x@est[] <- TRUE
        x@est[nfact + c(1L, 6L, 7L)] <- FALSE # ak0, d0, and t1 identify the model
        x@par[x@est] <- rnorm(sum(x@est), sd=.5)
        Theta <- as.matrix(expand.grid(replicate(nfact, seq(-3, 3, length.out=5), simplify=FALSE)))
        x@dat <- matrix(rpois(nrow(Theta) * 4, 5), nrow(Theta), 4)
        d <- mirt:::Deriv(x, Theta, estHess=TRUE)
        ng <- mirt:::numerical_deriv(x@par[x@est], mirt:::EML, obj=x, Theta=Theta)
        nh <- mirt:::numerical_deriv(x@par[x@est], mirt:::EML, obj=x, Theta=Theta, gradient=FALSE)
        expect_equal(d$grad[x@est], ng, tolerance=1e-6)
        expect_equal(d$hess[x@est, x@est], nh, tolerance=1e-5)

        dt <- mirt:::DerivTheta(x, Theta)
        P <- function(th, k) mirt:::ProbTrace(x, matrix(th, 1L))[k]
        for(k in 1:4){
            g <- mirt:::numerical_deriv(Theta[2L, , drop=FALSE], P, k=k)
            h <- mirt:::numerical_deriv(Theta[2L, , drop=FALSE], P, k=k, gradient=FALSE)
            expect_equal(dt$grad[[k]][2L, ], as.vector(g), tolerance=1e-6)
            expect_equal(dt$hess[[k]][2L, ], diag(as.matrix(h)), tolerance=1e-5)
        }
        dp <- mirt:::dP(x, Theta[2:3, , drop=FALSE])
        ndp <- mirt:::numDeriv_dP(x, Theta[2:3, , drop=FALSE])
        expect_equal(dp[, x@est], ndp[, x@est], tolerance=1e-6)
    }
})

test_that('mcm fits, recovers trace lines, and converts to IRTpars', {
    key <- c(1, 4, 2, 3, 1, 2)
    s <- simMCM(N=2000, key=key, seed=10)
    sv <- add_mcm_priors(mirt(s$dat, 1, itemtype='mcm', key=key, pars='values'))
    expect_equal(sum(sv$prior.type == 'norm'), length(key) * 7)
    expect_equal(sv$value[sv$item == 'X2' & sv$parname == 'ak4'], 4)
    expect_false(sv$est[sv$item == 'X2' & sv$parname == 'ak4'])
    mod <- mirt(s$dat, 1, itemtype='mcm', key=key, pars=sv, verbose=FALSE)
    expect_true(extract.mirt(mod, 'converged'))
    expect_equal(extract.mirt(mod, 'nest'), length(key) * 11)

    Theta <- matrix(seq(-3, 3, length.out=61))
    w <- dnorm(Theta) / sum(dnorm(Theta))
    rmse <- sapply(seq_along(key), function(j){
        P1 <- probtrace(extract.item(mod, j), Theta)
        P0 <- probtrace(extract.item(s$gen, j), Theta)
        sqrt(sum(w * rowSums((P1 - P0)^2)))
    })
    # the DK parameters are weakly determined, so trace lines are only recovered roughly
    # at this N; the starting values should reach the same mode as starting at the truth
    expect_true(mean(rmse) < .12)
    sv2 <- sv
    sv2$value <- mod2values(s$gen)$value
    mod2 <- mirt(s$dat, 1, itemtype='mcm', key=key, pars=sv2, verbose=FALSE)
    LP <- function(m) as.numeric(logLik(m)) + extract.mirt(m, 'logPrior')
    expect_true(LP(mod) > LP(mod2) - 5)

    # traditional parameterization reproduces the trace lines
    cfs <- coef(mod, IRTpars=TRUE, simplify=TRUE)$items
    K <- 4
    as <- cfs[1, paste0('a', 0:K)]
    cs <- cfs[1, paste0('c', 0:K)]
    ds <- cfs[1, paste0('d', 1:K)]
    expect_equal(sum(as), 0, tolerance=1e-8)
    expect_equal(sum(cs), 0, tolerance=1e-8)
    expect_equal(sum(ds), 1, tolerance=1e-8)
    Z <- exp(outer(Theta[,1], as) + matrix(cs, nrow(Theta), K+1, byrow=TRUE))
    P <- (Z[, -1] + outer(Z[, 1], ds)) / rowSums(Z)
    expect_equal(unname(P), unname(probtrace(extract.item(mod, 1), Theta)), tolerance=1e-8)

    # standard errors via the delta method
    modSE <- mirt(s$dat, 1, itemtype='mcm', key=key, pars=mod2values(mod), TOL=NaN,
                  SE=TRUE, SE.type='Oakes', verbose=FALSE)
    cfSE <- coef(modSE, IRTpars=TRUE, printSE=TRUE)[[1]]
    expect_true(all(is.finite(cfSE['SE', ])))

    fs <- fscores(mod, method='EAP')
    expect_equal(dim(fs), c(nrow(s$dat), 1L))
    expect_true(cor(fs[,1], rowSums(key2binary(s$dat, key))) > .8)
    ii <- iteminfo(extract.item(mod, 1), Theta)
    expect_true(all(ii >= 0))
})

test_that('mcm null model gives the independence log-likelihood', {
    key <- c(1, 4, 2)
    s <- simMCM(N=500, key=key, seed=20)
    mod <- mirt(s$dat, 1, itemtype='mcm', key=key, verbose=FALSE,
                technical=list(NULL.MODEL=TRUE))
    LL <- sum(apply(s$dat, 2, function(x){ n <- table(x); sum(n * log(n / sum(n))) }))
    expect_equal(as.numeric(logLik(mod)), LL, tolerance=1e-4)
    expect_equal(extract.mirt(mod, 'nest'), length(key) * 3)
})

test_that('mcm uses the modal option as anchor when no key is given', {
    dat <- data.frame(X1=c(rep(1, 10), rep(2, 30), rep(3, 20)),
                      X2=rep(c(1, 2, 3), 20), X3=rep(c(3, 3, 1, 2), 15))
    sv <- mirt(dat, 1, itemtype='mcm', pars='values')
    fixed_ak <- subset(sv, grepl('^ak[1-9]', parname) & !est)
    expect_equal(fixed_ak$parname, c('ak2', 'ak1', 'ak3'))
    sv2 <- mirt(dat, 1, itemtype='mcm', key=c(3, 3, NA), pars='values')
    fixed_ak <- subset(sv2, grepl('^ak[1-9]', parname) & !est)
    expect_equal(fixed_ak$parname, c('ak3', 'ak3', 'ak3'))
})
