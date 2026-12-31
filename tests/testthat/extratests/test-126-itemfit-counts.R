# itemfit() for items with counts, where some of the counts are rare or were not observed

set.seed(1234)
N <- 500
theta <- matrix(rnorm(N))
dat <- simdata(matrix(rep(.5, 5)), matrix(c(0, .5, 1, 1.5, 1.5)), Theta=theta, itemtype='poisson')
colnames(dat) <- paste0('C', 1:5)
mod <- mirt(dat, 1, 'poisson', verbose=FALSE)

test_that('S_X2 for count items with unobserved counts', {
    expect_true(any(apply(dat, 2, function(x) length(unique(x)) < max(x) + 1L)))
    fit <- itemfit(mod)
    expect_true(all(is.finite(fit$S_X2)))
    expect_true(all(fit$p.S_X2 > .01))

    # tables agree with the reported values, and every cell is large enough
    for(min in c(1, 5)){
        fit <- itemfit(mod, which.items=4, mincell=min)
        tab <- itemfit(mod, which.items=4, mincell=min, return.tables=TRUE)
        O <- tab$O[[1]]; E <- tab$E[[1]]
        expect_gte(min(E, na.rm=TRUE), min)
        expect_true(all(rowSums(!is.na(E)) >= 2))
        expect_equal(rowSums(O), rowSums(E, na.rm=TRUE), tolerance=1e-6)
        expect_equal(sum(O), sum(rowSums(dat) > 0))
        expect_equal(fit$S_X2, sum((O - E)^2 / E, na.rm=TRUE))
        expect_equal(fit$df.S_X2, sum(!is.na(E)) - nrow(E) - 2)
    }

    # observed table, including the gaps
    tab <- itemfit(mod, which.items=4, return.tables=TRUE)$O.org[[1]]
    total <- rowSums(dat)
    obs <- table(factor(total, 1:max(total)), factor(dat[,4], colnames(tab)))
    expect_equal(unname(tab), unname(unclass(obs)), ignore_attr=TRUE)
})

test_that('expected S_X2 tables are exact for Poisson counts', {
    # without a latent trait, a count given the total is binomial
    sv <- mirt(dat, 1, 'poisson', pars='values')
    sv$value[sv$parname == 'a1'] <- 0
    sv$est[sv$parname == 'a1'] <- FALSE
    m0 <- mirt(dat, 1, 'poisson', pars=sv, verbose=FALSE)
    E <- itemfit(m0, which.items=2, return.tables=TRUE)$E.org[[1]]
    mu <- exp(coef(m0, simplify=TRUE)$items[, 'd'])
    tot <- rowSums(dat)
    for(s in c(3, 8, 25))
        expect_equal(unname(E[s, 1:4] / sum(tot == s)),
                     dbinom(0:3, s, mu[2] / sum(mu)), tolerance=1e-6)
})

test_that('misfitting count items are detected', {
    bad <- dat
    set.seed(1)
    bad[,3] <- rnbinom(N, size=2, mu=exp(.5 * theta + 1))
    m <- mirt(bad, 1, 'poisson', verbose=FALSE)
    expect_lt(itemfit(m, which.items=3)$p.S_X2, .001)
    m <- mirt(bad, 1, c('poisson', 'poisson', 'negbin', 'poisson', 'poisson'), verbose=FALSE)
    expect_gt(itemfit(m, which.items=3)$p.S_X2, .01)
})

test_that('parametric bootstrap statistics for count items', {
    set.seed(1)
    fit <- itemfit(mod, 'X2*', which.items=1:2, boot=3)
    expect_true(all(is.finite(fit$X2_star)) && all(is.finite(fit$p.X2_star)))
    fit <- itemfit(mod, 'PV_Q1*', which.items=1, boot=2, pv_draws=2)
    expect_true(is.finite(fit$p.PV_Q1_star))

    # number of trials, and inverse binomial items with and without a cap that was reached
    set.seed(2)
    btm <- sapply(1:4, function(i) rbinom(N, 12, plogis(theta - 2.5)))
    ibm <- sapply(1:4, function(i) rnbinom(N, 3, plogis(theta + .5)))
    colnames(btm) <- colnames(ibm) <- paste0('I', 1:4)
    size <- function(...) setNames(rep(list(list(size=3, ...)), 4), colnames(ibm))
    mods <- list(mirt(btm, 1, 'btm', verbose=FALSE),
                 mirt(ibm, 1, 'ibm', item_args=size(), verbose=FALSE),
                 mirt(ibm, 1, 'ibm', item_args=size(cap=6), verbose=FALSE))
    for(m in mods){
        expect_true(all(is.finite(itemfit(m)$S_X2)))
        expect_true(is.finite(itemfit(m, 'X2*', which.items=1, boot=2)$X2_star))
    }
})

test_that('count items in other models', {
    # mixed-format test
    set.seed(3)
    mix <- cbind(dat[,1:3], simdata(matrix(rep(1, 3)), matrix(c(0, 1, -1)), Theta=theta,
                                    itemtype='2PL'))
    colnames(mix) <- paste0('M', 1:6)
    m <- mirt(mix, 1, rep(c('poisson', '2PL'), each=3), verbose=FALSE)
    expect_true(all(is.finite(itemfit(m)$S_X2)))

    group <- rep(c('A', 'B'), each=N/2)
    mg <- multipleGroup(dat, 1, group=group, itemtype='poisson', verbose=FALSE)
    fit <- itemfit(mg)
    expect_true(all(is.finite(c(fit$A$S_X2, fit$B$S_X2))))

    mx <- mirt(dat, 1, 'poisson', dentype='mixture-2', verbose=FALSE, TOL=1e-3,
               technical=list(warn=FALSE))
    expect_true(all(is.finite(itemfit(mx)$S_X2)))

    expect_s3_class(itemfit(mod, S_X2.plot=2), 'trellis')
    expect_s3_class(itemfit(mod, S_X2.plot=2, S_X2.plot_raw.score=FALSE), 'trellis')
})
