# PCgraded with product terms, and with one or three factors

# items 1-5 load on F1, items 6-10 on F2, and item 11 on F1, F2, and their product
set.seed(1234)
N <- 3000
Theta <- matrix(rnorm(2 * N), N)
Theta <- cbind(Theta, Theta[,1] * Theta[,2])
sim <- function(a, d){
    PS <- sapply(d, function(x) apply(sapply(which(a != 0),
        function(f) plogis(a[f] * Theta[,f] + x)), 1L, prod))
    rowSums(runif(N) < PS)
}
d <- c(1.5, 0, -1.5)
dat <- cbind(replicate(5, sim(c(1.5, 0, 0), d)), replicate(5, sim(c(0, 1.5, 0), d)),
             sim(c(1.2, 1.2, 1.5), c(2.5, 1, 0)))
colnames(dat) <- paste0('Item_', 1:11)
bin <- ifelse(dat > 1, 1, 0)
s <- 'F1 = 1-5,11
      F2 = 6-11'
s_prod <- paste0(s, '\n(F1*F2) = 11')
itemtype <- rep(c('graded', 'PCgraded'), c(10, 1))

test_that('product terms', {
    mod <- mirt(dat, s_prod, itemtype, verbose=FALSE, quadpts=15, TOL=1e-4)
    expect_true(extract.mirt(mod, 'converged'))
    expect_equal(extract.mirt(mod, 'nest'), 10*4 + 12)
    mod0 <- mirt(dat, s, itemtype, verbose=FALSE, quadpts=15, TOL=1e-4)
    expect_gt(logLik(mod), logLik(mod0) + 20)
    expect_equal(unname(coef(mod)[[11]]['par', 1:4]), c(1.2, 1.2, 1.5, 2.5), tolerance=.25)
    expect_named(coef(mod)[[11]]['par', ], c('a1', 'a2', 'a3', 'd1_1', 'log.d2_1', 'log.d3_1',
        'd1_2', 'log.d2_2', 'log.d3_2', 'd1_3', 'log.d2_3', 'log.d3_3'))
    fs <- fscores(mod, full.scores.SE=TRUE)
    expect_equal(dim(fs), c(N, 4L))
    expect_gt(cor(fs[,1], Theta[,1]), .6)

    # the probabilities are the product of the three components
    cfs <- coef(mod)[[11]]['par', ]
    Th <- c(.5, -.3, .5 * -.3)
    d <- apply(matrix(cfs[4:12], 3), 2, function(x) x[1] - c(0, cumsum(exp(x[-1]))))
    PS <- apply(plogis(t(t(d) + cfs[1:3] * Th)), 1, prod)
    expect_equal(as.vector(probtrace(extract.item(mod, 11), matrix(Th, 1))),
                 -diff(c(1, PS, 0)), tolerance=1e-8)

    # derivatives
    item <- extract.item(mod, 11)
    item@dat <- matrix(c(1, 2, 3, 4, 4, 1, 2, 3, 2, 3, 1, 5), 3)
    ThP <- cbind(c(-1, .2, .8), c(.5, -.4, 1))
    ThP <- cbind(ThP, ThP[,1] * ThP[,2])
    LL <- function(par){
        item@par <- par
        sum(item@dat * log(mirt:::ProbTrace(item, ThP)))
    }
    an <- mirt:::Deriv(item, ThP, estHess=TRUE)
    expect_equal(as.vector(an$grad), as.vector(numerical_deriv(item@par, LL, type='Richardson')),
                 tolerance=1e-5)
    expect_equal(unname(an$hess), unname(numerical_deriv(item@par, LL, type='Richardson',
                 gradient=FALSE)), tolerance=1e-4)
})

test_that('IRTpars with product terms', {
    mod <- mirt(dat, s_prod, 'PCgraded', TOL=NaN)
    cfs <- coef(mod)[[11]]['par', ]
    irt <- coef(mod, IRTpars=TRUE)[[11]]['par', ]
    expect_equal(length(irt), 12L)
    expect_equal(unname(irt[c('b1_1', 'b1_2', 'b1_3')]),
                 unname(-cfs[c('d1_1', 'd1_2', 'd1_3')] / cfs[1:3]))
    mod <- mirt(bin, s_prod, '2PL', TOL=NaN)
    cfs <- coef(mod)[[1]]['par', ]
    irt <- coef(mod, IRTpars=TRUE)[[1]]['par', ]
    expect_equal(unname(irt), unname(c(cfs[1:3], -cfs['d'] / cfs['a1'], 0, 1)))
    expect_named(irt, c('a1', 'a2', 'a3', 'b', 'g', 'u'))
})

test_that('same as PC2PL for two categories', {
    for(model in c(s, s_prod)){
        m1 <- mirt(bin, model, 'PC2PL', TOL=NaN)
        m2 <- mirt(bin, model, 'PCgraded', TOL=NaN)
        expect_equal(extract.mirt(m1, 'nest'), extract.mirt(m2, 'nest'))
        # same values for both models
        v1 <- mod2values(m1)
        v2 <- mod2values(m2)
        k <- sum(v1$item == 'Item_1' & grepl('^a', v1$parname))
        for(i in colnames(bin)){
            pick1 <- which(v1$item == i)[seq_len(2*k)]
            pick2 <- which(v2$item == i)
            expect_equal(v1$est[pick1], v2$est[pick2])
            v2$value[pick2] <- v1$value[pick1]
        }
        m2 <- mirt(bin, model, 'PCgraded', pars=v2, TOL=NaN)
        expect_equal(logLik(m1), logLik(m2), tolerance=1e-8)
    }
})

test_that('only the intercepts of the factors that are used are estimated', {
    mod <- mirt(dat, s, 'PCgraded', verbose=FALSE, quadpts=15, TOL=1e-4, SE=TRUE)
    expect_equal(extract.mirt(mod, 'nest'), 10*4 + 8)
    expect_true(extract.mirt(mod, 'secondordertest'))
    expect_true(all(coef(mod, printSE=TRUE)[[1]]['par', c('d1_2', 'log.d2_2', 'log.d3_2')] == 0))
    mod2 <- mirt(dat, s, itemtype, verbose=FALSE, quadpts=15, TOL=1e-4)
    expect_equal(logLik(mod), logLik(mod2), tolerance=1e-5)
    expect_equal(extract.mirt(mod, 'nest'), extract.mirt(mod2, 'nest'))
})

test_that('one and three factors', {
    mod <- mirt(dat, 1, 'PCgraded', verbose=FALSE, quadpts=15, TOL=1e-4)
    mod2 <- mirt(dat, 1, 'graded', verbose=FALSE, quadpts=15, TOL=1e-4)
    expect_equal(logLik(mod), logLik(mod2), tolerance=1e-5)
    expect_equal(extract.mirt(mod, 'nest'), extract.mirt(mod2, 'nest'))
    sv <- mirt(dat, 'F1 = 1-5,11
                     F2 = 6-11
                     F3 = 1,6,11', 'PCgraded', pars='values')
    expect_equal(sum(sv$est[sv$item == 'Item_1']), 2*4)
    expect_equal(sum(sv$est[sv$item == 'Item_2']), 4)
    expect_equal(sum(sv$est[sv$item == 'Item_11']), 3*4)
})
