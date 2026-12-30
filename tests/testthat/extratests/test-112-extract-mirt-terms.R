dat <- expand.table(LSAT7)
group <- rep(c('G1', 'G2'), 500)
quiet <- list(warn=FALSE, message=FALSE)
mod <- mirt(dat, 1, SE=TRUE, verbose=FALSE)
mgmod <- multipleGroup(dat, 1, group, invariance=c('slopes', 'intercepts', 'free_means', 'free_var'),
                       verbose=FALSE)

test_that('estimation settings and fit terms', {
    expect_equal(extract.mirt(mod, 'N'), 1000L)
    expect_equal(extract.mirt(mod, 'SElogLik'), 0)
    expect_equal(extract.mirt(mod, 'logPost'), extract.mirt(mod, 'logLik'))
    expect_true(is.call(extract.mirt(mod, 'Call')))
    expect_equal(extract.mirt(mod, 'optimizer'), 'BFGS')
    expect_equal(extract.mirt(mod, 'accelerate'), 'Ramsay')
    expect_equal(extract.mirt(mod, 'TOL'), 1e-4)
    expect_equal(extract.mirt(mod, 'NCYCLES'), 500L)
    expect_equal(extract.mirt(mod, 'SE.type'), 'Oakes')
    expect_null(extract.mirt(mgmod, 'SE.type'))
    expect_equal(extract.mirt(mod, 'quadpts'), 61)
    expect_equal(extract.mirt(mod, 'theta_lim'), c(-6, 6))
    expect_true(is.list(extract.mirt(mod, 'technical')))
    expect_error(extract.mirt(mod, 'not_a_term'), 'Could not extract element')

    pmod <- mirt(dat, 'F = 1-5
                       PRIOR = (1-5, a1, lnorm, 0, .5)', verbose=FALSE)
    expect_false(extract.mirt(pmod, 'logPrior') == 0)
    expect_equal(extract.mirt(pmod, 'logPost'),
                 extract.mirt(pmod, 'logLik') + extract.mirt(pmod, 'logPrior'))
})

test_that('quadrature terms', {
    Theta <- extract.mirt(mod, 'Theta')
    prior <- extract.mirt(mod, 'Prior')[[1L]]
    Etable <- extract.mirt(mod, 'Etable')
    expect_equal(nrow(Theta), length(prior))
    expect_equal(range(Theta), c(-6, 6))
    expect_named(Etable, 'all')
    # the expected counts in the categories of each item sum to the observed counts
    observed <- colSums(extract.mirt(mod, 'fulldatalong')[[1L]])
    expect_equal(colSums(Etable$all$r1), unname(observed), tolerance=1e-6)
    expect_named(extract.mirt(mgmod, 'Etable'), c('G1', 'G2'))

    # marginal probabilities of the patterns are reproduced from the nodes and weights
    itemtrace <- do.call(cbind, lapply(1:5, function(i) probtrace(extract.item(mod, i), Theta)))
    L <- exp(log(itemtrace) %*% t(extract.mirt(mod, 'tabdatalong')))
    expect_equal(as.vector(prior %*% L), extract.mirt(mod, 'exp_resp'), tolerance=1e-3)

    qmc <- mirt(dat, 1, method='QMCEM', quadpts=50, TOL=.01, verbose=FALSE, technical=quiet)
    expect_equal(dim(extract.mirt(qmc, 'Theta')), c(50L, 1L))
    aq <- mirt(dat, 1, method='AQEM', TOL=.01, verbose=FALSE, technical=quiet)
    expect_equal(nrow(extract.mirt(aq, 'Theta')), nrow(extract.mirt(aq, 'Etable')[[1L]]$r1))
})

test_that('latent moments', {
    expect_equal(extract.mirt(mod, 'means'), c(F1=0))
    expect_equal(extract.mirt(mod, 'cov'), matrix(1, 1, 1, dimnames=list('F1', 'F1')))
    cfs <- coef(mgmod, simplify=TRUE, digits=Inf)
    expect_equal(extract.mirt(mgmod, 'means'), lapply(cfs, function(x) x$means), tolerance=1e-6)
    expect_equal(extract.mirt(mgmod, 'cov')$G2, cfs$G2$cov, tolerance=1e-6)
    expect_equal(extract.mirt(extract.group(mgmod, 2), 'means'), extract.mirt(mgmod, 'means')$G2)

    # product terms are not latent dimensions
    pmod <- mirt(Science, 'F1 = 1-2
                           F2 = 3-4
                           (F1*F2) = 1
                           COV = F1*F2', quadpts=15, TOL=.05, verbose=FALSE, technical=quiet)
    expect_named(extract.mirt(pmod, 'means'), c('F1', 'F2'))
    expect_equal(dim(extract.mirt(pmod, 'cov')), c(2L, 2L))
    expect_equal(extract.mirt(pmod, 'cov')[1, 2],
                 coef(pmod)$GroupPars['par', 'COV_21'], tolerance=1e-6)

    lca <- mdirt(dat, 2, TOL=.05, verbose=FALSE, technical=quiet)
    expect_null(extract.mirt(lca, 'means'))
    expect_null(extract.mirt(lca, 'cov'))
    expect_equal(nrow(extract.mirt(lca, 'Theta')), 2L)

    mix <- multipleGroup(dat, 1, itemtype='Rasch', dentype='mixture-2', TOL=.05, quadpts=15,
                         verbose=FALSE, technical=quiet)
    expect_named(extract.mirt(mix, 'cov'), c('MIXTURE_1', 'MIXTURE_2'))
    expect_equal(dim(extract.mirt(mix, 'cov')[[1L]]), c(1L, 1L))
})

test_that('latent regression and stochastic estimation terms', {
    set.seed(1)
    covdata <- data.frame(x=rnorm(1000), id=factor(rep(1:20, 50)))
    lr <- mirt(dat, 1, 'Rasch', covdata=covdata, formula=~x, quadpts=15, TOL=.01, verbose=FALSE)
    expect_equal(extract.mirt(lr, 'lr.betas'), coef(lr)$lr.betas, ignore_attr=TRUE, tolerance=1e-6)
    expect_length(extract.mirt(lr, 'lrformulas'), 1L)
    expect_null(extract.mirt(mod, 'lr.betas'))
    expect_null(extract.mirt(mod, 'lrformulas')) # previously an error
    expect_equal(extract.mirt(mgmod, 'nfixedeffects'), 0L) # previously an error

    tech <- c(quiet, list(RANDSTART=5, BURNIN=10, SEMCYCLES=5, NCYCLES=20, logLik_if_converged=FALSE))
    mixed <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items, lr.random = ~ 1|id, SE=FALSE,
                       draws=20, verbose=FALSE, technical=tech)
    expect_null(extract.mirt(mixed, 'Theta'))
    expect_null(extract.mirt(mixed, 'Etable'))
    expect_length(extract.mirt(mixed, 'lr.random'), 1L)
    expect_gt(extract.mirt(mixed, 'SElogLik'), 0)
    expect_true(all(extract.mirt(mixed, 'MHcand') > 0))
    expect_true(all(extract.mirt(mixed, 'MHaccept') > 0 & extract.mirt(mixed, 'MHaccept') < 1))
    expect_null(extract.mirt(mod, 'MHaccept'))
})
