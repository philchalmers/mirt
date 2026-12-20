# Inverse binomial model (Spray, 1990): itemtype = 'ibm'

expect_class <- function(x, class) expect_true(inherits(x, class))

check_item_derivs <- function(x, Theta){
    x@dat <- matrix(rpois(nrow(Theta) * x@ncat, 4), nrow(Theta), x@ncat)
    d <- mirt:::Deriv(x, Theta, estHess=TRUE)
    expect_equal(d$grad, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=Theta),
                 tolerance=1e-6)
    expect_equal(d$hess, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=Theta,
                                                gradient=FALSE), tolerance=1e-5)
    dt <- mirt:::DerivTheta(x, Theta)
    nd <- mirt:::numDeriv_DerivTheta(x, Theta)
    expect_equal(dt$grad, nd$grad, tolerance=1e-6)
    expect_equal(dt$hess, nd$hess, tolerance=1e-5)
    expect_equal(mirt:::dP(x, Theta), mirt:::numDeriv_dP(x, Theta), tolerance=1e-6)
}

size <- c(3, 5, 2, 4, 6, 3)
a <- matrix(c(1, 1.2, .8, 1, .9, 1.1))
d <- matrix(c(2, 2.5, 1.5, 2, 3, 1.8))
ibm_args <- setNames(lapply(size, function(r) list(size = r)), paste0('Item_', seq_along(size)))

test_that('ibm trace lines and derivatives', {
    set.seed(1)
    dat <- simdata(a, d, N=500, itemtype='ibm', item_args=ibm_args)
    mod <- suppressWarnings(mirt(dat, 1, 'ibm', item_args=ibm_args, TOL=NaN, verbose=FALSE))
    x <- extract.item(mod, 2)
    expect_class(x, 'ibm')
    expect_equal(x@size, 5)
    expect_equal(x@ncat, max(dat[,2]) + 2L)
    Theta <- matrix(seq(-1.5, 1.5, length.out=9))
    x@par[] <- c(1.2, 0.4)
    x@ncat <- 9L
    # exact negative binomial pmf for the observed counts, tail in the last category
    P <- mirt:::ProbTrace(x, Theta)
    p <- plogis(1.2 * Theta[,1] + 0.4)
    m <- x@ncat - 1L
    expect_equal(unname(P[, 1:m]), outer(p, 0:(m-1), function(p, k) dnbinom(k, size=5, prob=p)))
    expect_equal(unname(P[, m + 1L]), pnbinom(m - 1L, size=5, prob=p, lower.tail=FALSE))
    expect_equal(rowSums(P), rep(1, nrow(Theta)))

    x@ncat <- 6L # tail category with appreciable probability
    check_item_derivs(x, Theta)
})

test_that('ibm estimation, scoring, and simulation', {
    set.seed(1234)
    dat <- simdata(a, d, N=2000, itemtype='ibm', item_args=ibm_args)
    mod <- suppressWarnings(mirt(dat, 1, 'ibm', item_args=ibm_args, verbose=FALSE, SE=TRUE))
    cfs <- coef(mod, simplify=TRUE)$items
    expect_equal(unname(cfs[, 'a1']), as.vector(a), tolerance=.1)
    expect_equal(unname(cfs[, 'd']), as.vector(d), tolerance=.1)
    irt <- coef(mod, IRTpars=TRUE, printSE=TRUE)$Item_1
    expect_equal(unname(irt['par', 'b']), unname(-cfs[1, 'd'] / cfs[1, 'a1']))
    expect_true(all(is.finite(irt['SE', ])))
    expect_true(all(is.finite(fscores(mod, method='MAP', full.scores=FALSE)[, 'F1'])))
    expect_equal(dim(simdata(model=mod, N=10)), c(10L, length(size)))

    # one-parameter version (slopes fixed to 1, latent variance freed)
    model <- 'F = 1-6
              START = (1-6, a1, 1)
              FIXED = (1-6, a1)
              FREE = (GROUP, COV_11)'
    mod1 <- suppressWarnings(mirt(dat, model, 'ibm', item_args=ibm_args, verbose=FALSE))
    expect_true(logLik(mod1) < logLik(mod))
    expect_equal(extract.mirt(mod1, 'nest'), extract.mirt(mod, 'nest') - 5L)
})

test_that('ibm counts are censored at the cap', {
    set.seed(42)
    ia <- list(Item_1=list(size=2))
    dat <- simdata(matrix(1.5), matrix(-.5), N=1000, itemtype='ibm', item_args=ia)
    expect_true(max(dat) > 25)
    for(cap in c(25, Inf)){
        ia$Item_1$cap <- cap
        dat2 <- cbind(dat, simdata(matrix(1), matrix(1), N=1000, itemtype='graded'))
        colnames(dat2) <- c('Item_1', 'Item_2')
        mod <- mirt(dat2, 1, c('ibm', '2PL'), item_args=ia, verbose=FALSE, TOL=NaN)
        x <- extract.item(mod, 1)
        expect_equal(x@ncat, as.integer(min(max(dat) + 1, cap) + 1))
        expect_equal(max(extract.mirt(mod, 'data')[,1]), min(max(dat), cap))
        # log-likelihood of item 1 at fixed Theta: exact pmf below the cap, survivor beyond
        Theta <- matrix(c(-1, 0, 1))
        p <- plogis(as.vector(Theta %*% x@par[1]) + x@par[2])
        y <- c(3, 24, 26)
        P <- mirt:::ProbTrace(x, Theta)
        ll <- log(P[cbind(1:3, pmin(y, cap) + 1)])
        exact <- ifelse(y < cap, dnbinom(y, 2, p, log=TRUE),
                        pnbinom(cap - 1, 2, p, lower.tail=FALSE, log.p=TRUE))
        expect_equal(ll, exact)
    }
    expect_error(mirt(dat, 1, 'ibm', item_args=list(Item_1=list(size=2, cap=0)),
                      verbose=FALSE), 'cap')
})

test_that('ibm input checks', {
    set.seed(1)
    dat <- simdata(a, d, N=200, itemtype='ibm', item_args=ibm_args)
    expect_error(mirt(dat, 1, 'ibm', verbose=FALSE), 'requires the number of required successes')
    bad <- ibm_args
    bad$Item_1 <- list(size = -1)
    expect_error(mirt(dat, 1, 'ibm', item_args=bad, verbose=FALSE), 'positive')
    dat[1, 1] <- -1
    expect_error(mirt(dat, 1, 'ibm', item_args=ibm_args, verbose=FALSE), 'non-negative')
})
