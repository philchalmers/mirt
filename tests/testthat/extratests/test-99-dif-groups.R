set.seed(1234)
N <- 300
a <- matrix(rlnorm(8, .2, .2))
d <- matrix(rnorm(8))
d3 <- d
d3[3] <- d3[3] + 1 # DIF in the third group only
theta <- lapply(1:3, function(i) matrix(rnorm(N)))
dat <- rbind(simdata(a, d, itemtype='2PL', Theta=theta[[1]]),
             simdata(a, d, itemtype='2PL', Theta=theta[[2]]),
             simdata(a, d3, itemtype='2PL', Theta=theta[[3]]))
group <- rep(c('A', 'B', 'C'), each=N)
itemnames <- colnames(dat)

test_that('dropping schemes in DIF() only compare groups2test', {
    con <- multipleGroup(dat, 1, group, invariance=c(itemnames, 'free_means', 'free_var'), verbose=FALSE)
    free <- multipleGroup(dat, 1, group, invariance=c(itemnames[-3], 'free_means', 'free_var'),
                          verbose=FALSE)
    AB <- DIF(con, c('a1', 'd'), scheme='drop', items2test=3, groups2test=c('A', 'B'))
    expect_equal(AB$df, 2)
    # model with the item equal in A and B, and free in C
    sv <- mod2values(free)
    pn <- function(par) sv$parnum[sv$item == 'Item_3' & sv$parname == par & sv$group != 'C']
    ref <- multipleGroup(dat, 1, group, invariance=c(itemnames[-3], 'free_means', 'free_var'),
                         constrain=list(pn('a1'), pn('d')), verbose=FALSE)
    expect_equal(AB$X2, anova(ref, free)$X2[2], tolerance=.01)
    # equals the 'add' scheme, which starts from the free model
    add <- DIF(free, c('a1', 'd'), items2test=3, groups2test=c('A', 'B'))
    expect_equal(AB$X2, add$X2, tolerance=.01)
    # all groups are tested as before
    all <- DIF(con, c('a1', 'd'), scheme='drop', items2test=3)
    expect_equal(all$df, 4)
    expect_equal(all$X2, anova(con, free)$X2[2], tolerance=.01)
    AC <- DIF(con, c('a1', 'd'), scheme='drop', items2test=3, groups2test=c('A', 'C'))
    expect_gt(AC$X2, AB$X2)
})

test_that('unknown invariance inputs give a warning', {
    expect_warning(multipleGroup(dat, 1, group, invariance=c('slope', 'intercepts'), verbose=FALSE,
                                 TOL=NaN), 'not recognized.*slope')
    expect_no_warning(multipleGroup(dat, 1, group, invariance=c('slopes', itemnames[1], 'free_var'),
                                    verbose=FALSE, TOL=NaN))
})

test_that('standardized effects in DRF()', {
    mod <- multipleGroup(dat, 1, group, invariance=c(itemnames[-3], 'free_means', 'free_var'),
                         verbose=FALSE)
    AC <- DRF(mod, groups2test=c('A', 'C'))
    moms <- marginal_moments(mod)
    expect_equal(AC$`sDRF*`, AC$sDRF / sqrt(mean(c(moms$A$VAR, moms$C$VAR))))
    foc <- DRF(mod, groups2test=c('A', 'C'), den.type='focal')
    expect_equal(foc$`sDRF*`, foc$sDRF / sqrt(moms$C$VAR))
    ref <- DRF(mod, groups2test=c('A', 'C'), den.type='reference')
    expect_equal(ref$`sDRF*`, ref$sDRF / sqrt(moms$A$VAR))

    # a single item gives the same results as all items
    all <- DRF(mod, groups2test=c('A', 'C'), DIF=TRUE)
    one <- DRF(mod, groups2test=c('A', 'C'), DIF=TRUE, focal_items=3)
    expect_equal(unlist(one[ ,-(1:2)]), unlist(all[3, -(1:2)]))

    # order of the groups
    CA <- DRF(mod, groups2test=c('C', 'A'))
    expect_equal(CA$sDRF, -AC$sDRF)
    expect_equal(CA$uDRF, AC$uDRF)
})

test_that('items with different numbers of categories, and the DTF() percentages', {
    theta2 <- do.call(rbind, theta[1:2])
    pol <- cbind(simdata(a[1:4], matrix(c(1, -1), 4, 2, byrow=TRUE), itemtype='graded', Theta=theta2),
                 simdata(a[5:8], d[5:8], itemtype='2PL', Theta=theta2))
    colnames(pol) <- itemnames
    grp <- group[1:(2*N)]
    mod <- multipleGroup(pol, 1, grp, invariance=c(itemnames[1:2], 'free_means', 'free_var'),
                         verbose=FALSE)
    cats <- DRF(mod, DIF.cats=TRUE)
    expect_equal(cats$item, rep(itemnames, times=rep(3:2, each=4)))
    expect_equal(cats$cat, c(rep(1:3, 4), rep(1:2, 4)))
    # the lowest score does not matter
    mod1 <- multipleGroup(pol + 1, 1, grp, invariance=c(itemnames[1:2], 'free_means', 'free_var'),
                          verbose=FALSE)
    expect_equal(DTF(mod1), DTF(mod), tolerance=1e-4)
    expect_equal(unname(DTF(mod)['sDTF(%).score'] / DTF(mod)['sDTF.score']), 100 / 12)
})

test_that('DIF(), DRF(), and lagrange() for count items', {
    count <- replicate(5, rpois(2*N, exp(.5 * unlist(theta[1:2]) + .3)))
    colnames(count) <- itemnames[1:5]
    grp <- group[1:(2*N)]
    mod <- multipleGroup(count, 1, grp, itemtype='poisson', verbose=FALSE,
                         invariance=c(itemnames[1:4], 'free_means', 'free_var'))
    con <- multipleGroup(count, 1, grp, itemtype='poisson', verbose=FALSE,
                         invariance=c(itemnames[1:5], 'free_means', 'free_var'))
    LR <- anova(con, mod)
    dif <- DIF(mod, c('a1', 'd'), items2test=5)
    expect_equal(c(dif$X2, dif$df), c(LR$X2[2], LR$df[2]), tolerance=.01)
    drf <- DRF(mod, focal_items=5)
    Theta <- matrix(seq(-6, 6, length.out=61))
    expect_true(is.finite(drf$sDRF))
    sv <- mod2values(con)
    lag <- lagrange(con, list(sv$parnum[sv$item == 'Item_5' & sv$group == 'B' & sv$est]))
    expect_equal(lag$X2, LR$X2[2], tolerance=.2)
})

test_that('lagrange() and draw_parameters() with special models', {
    set.seed(5)
    dat <- simdata(matrix(rep(1.2, 5)), matrix(c(-1, -.5, 0, .5, 1)), 300, '2PL')
    mod <- mirt(dat, 1, verbose=FALSE)
    expect_error(lagrange(mod, 3), 'Item_1 \\(g\\)')
    lca <- mdirt(dat, 2, SE=TRUE, verbose=FALSE)
    draws <- draw_parameters(lca, 3)
    expect_equal(nrow(draws), 3)
    expect_true(all(is.finite(draws)))
})
