# weights of 2 must give the same table as each row entered twice
set.seed(1)
J <- 6
dat <- simdata(matrix(rep(1.2, J)), matrix(seq(-1, 1, length.out = J)), 300, itemtype = '2PL')
twice <- dat[rep(1:300, 2), ]
tab <- function(mod) fscores(mod, method = 'EAPsum', full.scores = FALSE, verbose = FALSE)
expect_same_table <- function(x, y){
    expect_equal(as.matrix(x), as.matrix(y), tolerance = 1e-6)
    expect_equal(as.matrix(attr(x, 'fit')), as.matrix(attr(y, 'fit')), tolerance = 1e-6)
}

test_that('EAPsum tables use the survey weights', {
    mod <- mirt(dat, 1, survey.weights = rep(2, 300), verbose = FALSE)
    ref <- mirt(twice, 1, pars = mod2values(mod), TOL = NaN, verbose = FALSE)
    expect_same_table(tab(mod), tab(ref))
    expect_equal(sum(tab(mod)$observed), 600)

    # unequal weights
    w <- rep(1:3, 100)
    mod <- mirt(dat, 1, survey.weights = w, verbose = FALSE)
    ref <- mirt(dat[rep(1:300, w), ], 1, pars = mod2values(mod), TOL = NaN, verbose = FALSE)
    expect_same_table(tab(mod), tab(ref))
})

test_that('EAPsum tables use the survey weights with multiple groups and missing data', {
    group <- rep(c('g1', 'g2'), 150)
    w <- rep(1:3, 100)
    miss <- dat
    miss[c(1, 8, 20), 2] <- NA
    keep <- -c(1, 8, 20)
    mod <- multipleGroup(miss, 1, group, survey.weights = w, verbose = FALSE)
    ref <- multipleGroup(miss[keep, ][rep(1:297, w[keep]), ], 1,
                         group[keep][rep(1:297, w[keep])], pars = mod2values(mod), TOL = NaN,
                         verbose = FALSE)
    x <- fscores(mod, method = 'EAPsum', full.scores = FALSE, verbose = FALSE, na.rm = TRUE)
    y <- tab(ref)
    for(g in 1:2) expect_same_table(x[[g]], y[[g]])
})
