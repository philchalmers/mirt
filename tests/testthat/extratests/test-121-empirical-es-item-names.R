set.seed(1234)
N <- 500
a <- matrix(rlnorm(8, .2, .2))
d <- d2 <- matrix(rnorm(8))
d2[6] <- d2[6] + 1
dat <- rbind(simdata(a, d, N, itemtype='2PL'),
             simdata(a, d2, N, itemtype='2PL'))
group <- factor(rep(c('Ref', 'Focal'), each=N), levels=c('Ref', 'Focal'))
mod <- multipleGroup(dat, 1, group, verbose=FALSE,
                     invariance=c(colnames(dat)[1:4], 'free_means', 'free_var'))

test_that('empirical_ES() accepts item names', {
    full <- empirical_ES(mod)
    out <- empirical_ES(mod, focal_items=c('Item_5', 'Item_6'))
    expect_equal(out, empirical_ES(mod, focal_items=5:6))
    expect_equal(as.data.frame(out), as.data.frame(full)[5:6, ])
    expect_equal(empirical_ES(mod, focal_items=c('Item_5', 'Item_6'), DIF=FALSE),
                 empirical_ES(mod, focal_items=5:6, DIF=FALSE))
    expect_error(empirical_ES(mod, focal_items=c('Item_5', 'Item_66')), 'Item_66')
})

test_that('the effect sizes belong to the right item in any order', {
    full <- as.data.frame(empirical_ES(mod))
    expect_equal(as.data.frame(empirical_ES(mod, focal_items=c(6, 2))), full[c(6, 2), ])
    expect_equal(as.data.frame(empirical_ES(mod, focal_items=c('Item_6', 'Item_2'))),
                 full[c(6, 2), ])
})

test_that('plots use the item names and lattice arguments', {
    plt <- empirical_ES(mod, focal_items=c('Item_6', 'Item_2'), plot=TRUE)
    expect_equal(as.character(plt$condlevels[[1]]), c('Item_6', 'Item_2'))
    plt <- empirical_ES(mod, focal_items='Item_6', plot=TRUE, DIF=FALSE, ylim=c(0, 1))
    expect_equal(plt$y.limits, c(0, 1))
})
