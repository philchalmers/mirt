# Continuation ratio models via the sequential itemtypes: item_args link/direction and
# itemtype = 'gsequential'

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

all_items <- function(data, ...) setNames(rep(list(list(...)), ncol(data)), colnames(data))

start_item <- function(data, itemtype, model = 1, item = 1, ...){
    mod <- suppressWarnings(mirt(data, model, itemtype=itemtype, TOL=NaN,
                                 verbose=FALSE, ...))
    extract.item(mod, item)
}

test_that('analytic derivatives for each link and direction', {
    set.seed(1234)
    Theta <- matrix(seq(-2.4, 2.6, length.out=13))
    Theta2 <- as.matrix(expand.grid(seq(-2, 2, length.out=4), seq(-2, 2, length.out=4)))
    for(link in c('logit', 'probit', 'cloglog')){
        for(direction in c('forward', 'backward')){
            ia <- all_items(Science, link=link, direction=direction)
            x <- start_item(Science, 'sequential', item_args=ia)
            expect_equal(c(x@link, x@direction), c(link, direction))
            x@par[] <- c(1.2, 0.8, 0.1, -0.6)
            check_item_derivs(x, Theta)
            x <- start_item(Science, 'gsequential', item_args=ia)
            expect_class(x, 'gsequential')
            x@par[] <- c(1.2, 0.7, 0.9, 0.8, 0.1, -0.6)
            check_item_derivs(x, Theta)
        }
    }
    ia <- all_items(Science, link='cloglog', direction='backward')
    x <- start_item(Science, 'gsequential', model=2, item_args=ia)
    expect_equal(x@parnames, c('a1_1', 'a2_1', 'a1_2', 'a2_2', 'a1_3', 'a2_3', 'd1', 'd2', 'd3'))
    x@par[] <- c(1.2, 0.3, 0.7, 0.5, 0.9, 0.2, 0.8, 0.1, -0.6)
    check_item_derivs(x, Theta2)
})

test_that('trace lines match the continuation ratio definitions', {
    ia <- list(Comfort=list(link='cloglog', direction='backward'))
    x <- start_item(Science, 'sequential', item_args=ia)
    x@par[] <- c(1.1, 0.5, -0.2, -1)
    Theta <- matrix(c(-1, 0, 1.5))
    Fz <- 1 - exp(-exp(outer(as.vector(Theta) * 1.1, c(0.5, -0.2, -1), '+')))
    # backward: P(x = k) = F(z_k) prod_{j > k} (1 - F(z_j))
    P <- cbind((1 - Fz[,1]) * (1 - Fz[,2]) * (1 - Fz[,3]),
               Fz[,1] * (1 - Fz[,2]) * (1 - Fz[,3]),
               Fz[,2] * (1 - Fz[,3]), Fz[,3])
    expect_equal(unname(mirt:::ProbTrace(x, Theta)), P)

    x <- start_item(Science, 'sequential', item_args=list(Comfort=list(link='probit')))
    x@par[] <- c(1.1, 0.5, -0.2, -1)
    Fz <- pnorm(outer(as.vector(Theta) * 1.1, c(0.5, -0.2, -1), '+'))
    P <- cbind(1 - Fz[,1], Fz[,1] * (1 - Fz[,2]), Fz[,1] * Fz[,2] * (1 - Fz[,3]),
               Fz[,1] * Fz[,2] * Fz[,3])
    expect_equal(unname(mirt:::ProbTrace(x, Theta)), P)
})

test_that('default sequential model is unchanged and equivalences hold', {
    mod <- mirt(Science, 1, 'sequential', verbose=FALSE)
    expect_equal(logLik(mod), -1609.768, tolerance=1e-4)
    cfs <- coef(mod, IRTpars=TRUE, simplify=TRUE)$items
    raw <- coef(mod, simplify=TRUE)$items
    expect_equal(unname(cfs[,'b2']), unname(-raw[,'d2'] / raw[,'a1']))

    # symmetric links: the backward model equals the forward model on the reversed scale
    rev <- 5 - Science
    for(link in c('logit', 'probit')){
        bmod <- mirt(Science, 1, 'sequential', verbose=FALSE,
                     item_args=all_items(Science, link=link, direction='backward'))
        fmod <- mirt(rev, 1, 'sequential', verbose=FALSE,
                     item_args=all_items(Science, link=link))
        expect_equal(logLik(bmod), logLik(fmod), tolerance=1e-3)
    }

    # forward and backward cloglog CR models differ, and gsequential nests sequential
    cf <- mirt(Science, 1, 'sequential', verbose=FALSE,
               item_args=all_items(Science, link='cloglog'))
    cb <- mirt(Science, 1, 'sequential', verbose=FALSE,
               item_args=all_items(Science, link='cloglog', direction='backward'))
    expect_true(logLik(cf) != logLik(cb))
    gmod <- mirt(Science, 1, 'gsequential', verbose=FALSE, SE=TRUE)
    expect_true(logLik(gmod) >= logLik(mod) - 1e-3)
    expect_equal(extract.mirt(gmod, 'nest'), 8L + extract.mirt(mod, 'nest'))
    ib <- coef(gmod, IRTpars=TRUE, printSE=TRUE)$Comfort
    expect_equal(unname(ib['par', 'b2']), unname(-coef(gmod)$Comfort[1, 'd2'] /
                                                     coef(gmod)$Comfort[1, 'a1_2']))
    expect_true(all(is.finite(ib['SE', ])))
    expect_true(all(is.finite(fscores(gmod, method='MAP', full.scores=FALSE)[, 'F1'])))
    expect_class(itemfit(cb), 'data.frame')
    expect_equal(extract.mirt(cb, 'item_args')$Comfort$direction, 'backward')

    # multiple-group models keep the options, including in extract.group()
    group <- rep(c('G1', 'G2'), length.out=nrow(Science))
    mg <- multipleGroup(Science, 1, group=group, itemtype='sequential', verbose=FALSE,
                        item_args=all_items(Science, link='cloglog', direction='backward'),
                        invariance=c('slopes', 'intercepts'))
    expect_equal(logLik(mg), logLik(cb), tolerance=1e-3)
    expect_equal(extract.item(extract.group(mg, 2), 1)@link, 'cloglog')
})

test_that('simdata and parameter recovery', {
    set.seed(42)
    nitems <- 8
    pl <- lapply(seq_len(nitems), function(i)
        c(runif(3, .8, 1.8), sort(rnorm(3, 0, .7), decreasing=TRUE)))
    ia <- rep(list(list(link='cloglog')), nitems)
    dat <- simdata(N=4000, itemtype='gsequential', par.list=pl, item_args=ia)
    expect_equal(dim(dat), c(4000L, nitems))
    mod <- mirt(dat, 1, 'gsequential', verbose=FALSE, TOL=1e-5,
                item_args=setNames(ia, colnames(dat)))
    est <- do.call(rbind, coef(mod)[1:nitems])
    expect_true(cor(as.vector(t(est)), unlist(pl)) > .95)
    expect_true(mean(abs(as.vector(t(est)) - unlist(pl))) < .15)

    # simdata(model=) uses the stored link and direction
    dat2 <- simdata(model=mod, N=10)
    expect_equal(dim(dat2), c(10L, nitems))
})

test_that('item_args input checks', {
    expect_error(mirt(Science, 1, 'sequential', verbose=FALSE,
                      item_args=list(Comfort=list(link='logistic'))), 'link')
    expect_error(mirt(Science, 1, 'sequential', verbose=FALSE,
                      item_args=list(Comfort=list(order='backward'))), 'Invalid item_args')
    expect_error(mirt(Science, 1, 'sequential', verbose=FALSE,
                      item_args=list(Item1=list(link='probit'))), 'do not match')
    expect_error(mirt(Science, 1, 'graded', verbose=FALSE,
                      item_args=list(Comfort=list(link='probit'))), 'not supported')
    expect_error(mirt(Science, 1, 'sequential', verbose=FALSE,
                      item_args=list(list(link='probit'))), 'named')
})
