# DIF(scheme = 'add') starts the refits from the fitted model. The results must be the same as
# refitting from the default starting values
set.seed(1)
J <- 8
group <- rep(c('g1', 'g2'), each = 500)
a <- matrix(rlnorm(J, .2, .2))
d <- seq(-1, 1, length.out = J)
dich <- rbind(simdata(a, matrix(d), 500, itemtype = '2PL'),
              simdata(a, matrix(d + rep(c(0, .5), c(J - 1, 1))), 500, itemtype = '2PL', mu = .3))
ds <- cbind(d + 1.2, d, d - 1.2)
poly <- rbind(simdata(a, ds, 500, itemtype = 'graded'),
              simdata(a, ds, 500, itemtype = 'graded', mu = .3))

expect_same_refit <- function(dat, which.par, item, itemtype){
    invariance <- c(colnames(dat)[1:4], 'free_means', 'free_var')
    mod <- multipleGroup(dat, 1, group, itemtype = itemtype, invariance = invariance,
                         verbose = FALSE)
    res <- DIF(mod, which.par, items2test = item, verbose = FALSE)
    values <- mod2values(mod)
    constrain <- lapply(which.par, function(x)
        values$parnum[values$item == colnames(dat)[item] & values$parname == x])
    refit <- multipleGroup(dat, 1, group, itemtype = itemtype, invariance = invariance,
                           constrain = constrain, verbose = FALSE)
    expect_true(res$converged)
    expect_equal(res$X2, 2 * (logLik(mod) - logLik(refit)), tolerance = .005)
}

test_that('DIF(scheme = "add") agrees with refits from default starting values', {
    expect_same_refit(dich, c('a1', 'd'), 8, '2PL')
    expect_same_refit(dich, 'd', 8, '2PL')
    expect_same_refit(poly, c('a1', 'd1', 'd2', 'd3'), 6, 'graded')
    # only one of the ordered intercepts
    expect_same_refit(poly, 'd2', 6, 'graded')
    expect_same_refit(poly, c('a1', 'd1', 'd2', 'd3'), 7, 'gpcm')
})

test_that('default starting values are used if the estimates are not suitable', {
    mod <- multipleGroup(poly, 1, group, verbose = FALSE)
    values <- mod2values(mod)
    parnum <- function(x) list(values$parnum[values$item == colnames(poly)[1] &
                                                 values$parname == x])
    sv <- mirt:::DIF_add_values(mod, parnum('d1'))
    pick <- sv$parnum %in% parnum('d1')[[1]]
    expect_equal(sv$value[pick], rep(mean(values$value[pick]), 2))
    expect_equal(sv$value[!pick], values$value[!pick])
    # unordered graded intercepts
    pn <- parnum('d1')[[1]]
    mod@ParObjects$pars[[1]]@ParObjects$pars[[1]]@par[2] <- -10
    expect_null(mirt:::DIF_add_values(mod, list(pn)))
    # model did not converge
    mod <- suppressWarnings(multipleGroup(poly, 1, group, verbose = FALSE,
                                          technical = list(NCYCLES = 2)))
    expect_null(mirt:::DIF_add_values(mod, parnum('d1')))
    # fixed parameters
    mod <- multipleGroup(dich, 1, group, verbose = FALSE)
    values <- mod2values(mod)
    expect_null(mirt:::DIF_add_values(mod, list(values$parnum[values$item == colnames(dich)[1] &
                                                                 values$parname == 'g'])))
})
