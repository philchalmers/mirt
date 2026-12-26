test_that('PLCI.mirt when a guessing parameter is estimated at 0', {
    set.seed(1)
    dat <- simdata(matrix(rep(1.2, 6)), seq(-1, 1, length.out=6), 1000, itemtype='3PL',
                   guess=c(0, .2, .2, 0, .2, .2))
    mod <- mirt(dat, 1, '3PL', verbose=FALSE, technical=list(NCYCLES=2000))
    expect_lt(coef(mod, simplify=TRUE)$items['Item_4', 'g'], .01)
    sv <- mod2values(mod)
    pick <- sv$parnum[sv$item == 'Item_4' & sv$parname == 'a1']
    ci <- PLCI.mirt(mod, parnum=pick)

    # best fit with the slope fixed at each limit, starting from interior guessing parameters
    deviance_at <- function(value){
        sv2 <- sv
        sv2$value[sv2$parname == 'g'] <- pmax(sv2$value[sv2$parname == 'g'], .1)
        sv2$value[sv2$parnum == pick] <- value
        sv2$est[sv2$parnum == pick] <- FALSE
        fit <- mirt(dat, 1, '3PL', pars=sv2, verbose=FALSE, technical=list(NCYCLES=2000))
        2 * (extract.mirt(mod, 'logLik') - extract.mirt(fit, 'logLik'))
    }
    dev <- sapply(as.numeric(ci[1, c('lower_2.5', 'upper_97.5')]), deviance_at)
    expect_equal(dev, rep(qchisq(.95, 1), 2), tolerance=.02)
})
