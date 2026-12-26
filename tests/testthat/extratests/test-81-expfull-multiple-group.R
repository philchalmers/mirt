patterns <- function(x, J) apply(x[ ,seq_len(J)], 1, paste, collapse = '/')

# the tables for all response patterns must agree with those for the observed patterns
expect_same_tables <- function(mod, n){
    J <- extract.mirt(mod, 'nitems')
    full <- residuals(mod, type = 'expfull')
    observed <- residuals(mod, type = 'exp')
    expect_identical(names(full), extract.mirt(mod, 'groupNames'))
    for(g in names(full)){
        expect_equal(nrow(full[[g]]), prod(extract.mirt(mod, 'K')))
        expect_equal(sum(full[[g]]$exp), n[[g]], tolerance = 1e-3)
        expect_equal(sum(full[[g]]$freq), n[[g]])
        # patterns that were observed in this group
        obs <- as.data.frame(observed[[g]])
        obs <- obs[obs$freq > 0, ]
        pick <- match(patterns(obs, J), patterns(full[[g]], J))
        expect_equal(full[[g]]$freq[pick], obs$freq)
        expect_equal(full[[g]]$exp[pick], obs$exp, tolerance = 1e-3)
        expect_equal(full[[g]]$res[pick], obs$std.res, tolerance = 1e-2)
    }
}

set.seed(1)
J <- 5
group <- rep(c('g1', 'g2', 'g1'), 200)
n <- table(group)
d <- cbind(seq(0, 2, length.out = J), seq(-2, 0, length.out = J))

test_that('residuals(type = "expfull") works with multiple groups', {
    dat <- simdata(matrix(rep(1.2, J)), d[ ,1, drop = FALSE], 600, itemtype = '2PL')
    mod <- multipleGroup(dat, 1, group, verbose = FALSE,
                         invariance = c(colnames(dat)[1:3], 'free_means', 'free_var'))
    expect_same_tables(mod, n)

    # graded items, where one group never uses the highest category of the first item
    dat <- simdata(matrix(rep(1.2, J)), d, 600, itemtype = 'graded')
    dat[group == 'g2' & dat[ ,1] == 2, 1] <- 1
    mod <- multipleGroup(dat, 1, group, verbose = FALSE,
                         invariance = c(colnames(dat), 'free_means', 'free_var'))
    expect_same_tables(mod, n)
})

test_that('residuals(type = "expfull") works with multiple-group bifactor models', {
    a <- cbind(1.2, rep(c(1, 0), each = 3), rep(c(0, 1), each = 3))
    dat <- simdata(a, seq(-1, 1, length.out = 6), 600, itemtype = '2PL')
    mod <- bfactor(dat, rep(1:2, each = 3), group = group, quadpts = 15, verbose = FALSE,
                   invariance = c('slopes', 'intercepts'))
    expect_same_tables(mod, n)
})
