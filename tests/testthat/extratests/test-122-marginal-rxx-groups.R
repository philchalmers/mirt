set.seed(1234)
N <- 500
a <- matrix(rlnorm(8, .2, .2))
d <- matrix(rnorm(8))
dat <- rbind(simdata(a, d, N, itemtype='2PL'),
             simdata(a, d, N, itemtype='2PL', mu=.5, sigma=matrix(2)))
group <- rep(c('A', 'B'), each=N)

test_that('marginal_rxx() returns one estimate for each group', {
    mod <- multipleGroup(dat, 1, group, invariance=c(colnames(dat), 'free_means', 'free_var'),
                         verbose=FALSE)
    rxx <- marginal_rxx(mod)
    expect_named(rxx, c('A', 'B'))
    expect_equal(unname(rxx['B']), marginal_rxx(extract.group(mod, 'B')))
    # by hand, from the parameters of each group
    ref <- sapply(coef(mod, simplify=TRUE), function(cfs){
        mu <- cfs$means[1]
        v <- cfs$cov[1]
        integrate(function(theta){
            P <- plogis(outer(theta, cfs$items[ ,'a1']) + rep(cfs$items[ ,'d'], each=length(theta)))
            TI <- as.vector((P * (1 - P)) %*% cfs$items[ ,'a1']^2)
            TI / (TI + 1/v) * dnorm(theta, mu, sqrt(v))
        }, mu - 10*sqrt(v), mu + 10*sqrt(v))$value
    })
    expect_equal(rxx, ref, tolerance=1e-4)
    expect_gt(rxx['B'], rxx['A'])
    # density arguments are used in every group
    expect_equal(unname(marginal_rxx(mod, mean=0, sd=1)['B']),
                 marginal_rxx(extract.group(mod, 'B'), mean=0, sd=1))
})

test_that('separately estimated groups match the single-group models', {
    mod <- multipleGroup(dat, 1, group, verbose=FALSE)
    sep <- sapply(c(A='A', B='B'), function(g)
        marginal_rxx(mirt(dat[group == g, ], 1, verbose=FALSE)))
    expect_equal(marginal_rxx(mod), sep, tolerance=1e-3)
})
