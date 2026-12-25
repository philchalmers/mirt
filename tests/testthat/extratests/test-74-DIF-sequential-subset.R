# Sequential DIF schemes when only some of the items are tested, and when no item displays DIF
# after the first pass
set.seed(1)
J <- 10
group <- rep(c('g1', 'g2'), each = 1000)
a <- matrix(rep(1.2, J))
d <- matrix(seq(-1, 1, length.out = J))
d2 <- d
d2[9] <- d2[9] + 1
dat <- rbind(simdata(a, d, 1000, itemtype = '2PL'), simdata(a, d2, 1000, itemtype = '2PL'))
items <- colnames(dat)
fit <- function(invariance)
    multipleGroup(dat, 1, group, invariance = c(invariance, 'free_means', 'free_var'),
                  verbose = FALSE)

# items with slopes and intercepts that are equal across the groups
constrained <- function(mod){
    cfs <- coef(mod, simplify = TRUE)
    items[apply(abs(cfs$g1$items[ , c('a1', 'd')] - cfs$g2$items[ , c('a1', 'd')]) < 1e-10, 1, all)]
}

test_that('sequential schemes update the items in items2test', {
    mod <- fit(items[1:5])
    res <- DIF(mod, c('a1', 'd'), scheme = 'add_sequential', items2test = 6:10, verbose = FALSE)
    expect_equal(rownames(res), items[9])
    final <- DIF(mod, c('a1', 'd'), scheme = 'add_sequential', items2test = 6:10,
                 return_seq_model = TRUE, verbose = FALSE)
    expect_equal(constrained(final), items[-9])
    # same as testing the item in the model with the remaining items constrained
    direct <- DIF(fit(items[-9]), c('a1', 'd'), items2test = 9, verbose = FALSE)
    expect_equal(res$X2, direct$X2, tolerance = .01)

    full <- fit(items)
    final <- DIF(full, c('a1', 'd'), scheme = 'drop_sequential', items2test = 6:10,
                 return_seq_model = TRUE, verbose = FALSE)
    expect_equal(constrained(final), items[-9])
    res <- DIF(full, c('a1', 'd'), scheme = 'drop_sequential', items2test = 6:10, verbose = FALSE)
    expect_equal(rownames(res), items[9])
})

test_that('sequential schemes can end without items that display DIF', {
    set.seed(213)
    dat <- simdata(matrix(rep(1.2, 6)), matrix(seq(-1, 1, length.out = 6)), 1000,
                   itemtype = '2PL')
    mod <- multipleGroup(dat, 1, rep(c('g1', 'g2'), each = 500), verbose = FALSE,
                         invariance = c('Item_1', 'free_means', 'free_var'))
    # one item is flagged in the first pass only
    first <- DIF(mod, 'd', items2test = 2:6, verbose = FALSE)
    expect_equal(sum(first$AIC < 0), 1)
    res <- DIF(mod, 'd', scheme = 'add_sequential', items2test = 2:6, seq_stat = 'AIC',
               verbose = FALSE)
    expect_equal(nrow(res), 0)
    final <- DIF(mod, 'd', scheme = 'add_sequential', items2test = 2:6, seq_stat = 'AIC',
                 return_seq_model = TRUE, verbose = FALSE)
    cfs <- coef(final, simplify = TRUE)
    expect_equal(cfs$g1$items[ , 'd'], cfs$g2$items[ , 'd'])
})
