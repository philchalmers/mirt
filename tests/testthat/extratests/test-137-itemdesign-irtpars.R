library(mirt)

test_that('coef(IRTpars = TRUE) supports models with an itemdesign', {
    set.seed(1)
    x <- seq(-1, 1, length.out=8)
    dat <- simdata(matrix(1.2, 8), x, 800, itemtype='2PL')
    design <- data.frame(x=x, row.names=colnames(dat))
    mod <- mirt(dat, 1, '2PL', itemdesign=design, item.formula = ~ x, SE=TRUE, verbose=FALSE)
    nofix <- mirt(dat, 1, '2PL', itemdesign=design, item.formula = ~ x, verbose=FALSE)
    for(i in c(1L, 8L)){
        org <- coef(mod, printSE=TRUE)[[i]]
        irt <- coef(mod, IRTpars=TRUE, printSE=TRUE)[[i]]
        fixed <- colnames(org)[1:2]
        expect_equal(colnames(irt), c(fixed, 'a', 'b', 'g', 'u'))
        expect_equal(irt[, fixed], org[, fixed])
        expect_equal(irt[, 'a'], org[, 'a1'])
        expect_equal(unname(irt['par', c('b', 'g', 'u')]), c(-org['par', 'd'] / org['par', 'a1'], 0, 1),
                     ignore_attr=TRUE)
    }
    items <- coef(nofix, IRTpars=TRUE, simplify=TRUE)$items
    expect_equal(colnames(items), c(fixed, 'a', 'b', 'g', 'u'))
    expect_equal(items[, 'a'], coef(nofix, simplify=TRUE)$items[, 'a1'])

    # items without a design have a free intercept, and so a location with a standard error
    part <- mirt(dat, 1, '2PL', itemdesign=design[1:5, , drop=FALSE], item.formula = ~ 0 + x,
                 SE=TRUE, verbose=FALSE)
    org <- coef(part)[[8L]]
    irt <- coef(part, IRTpars=TRUE, printSE=TRUE)[[8L]]
    expect_equal(irt['par', 'b'], -org['par', 'd'] / org['par', 'a1'])
    expect_true(irt['SE', 'b'] > 0)

    rasch <- mirt(dat, 1, 'Rasch', itemdesign=design, item.formula = ~ 0 + x, verbose=FALSE)
    expect_equal(unname(coef(rasch, IRTpars=TRUE, simplify=TRUE)$items[, 'a']), rep(1, 8))
})
