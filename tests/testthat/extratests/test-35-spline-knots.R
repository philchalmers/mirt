test_that('spline items store their knots', {
    dat <- expand.table(LSAT7)
    for(type in c('spline', 'monospline')){
        mod <- suppressWarnings(mirt(dat, 1, c(type, rep("2PL", 4)), verbose=FALSE))
        x <- extract.item(mod, 1)
        expect_equal(x@sargs$Boundary.knots, c(-6, 6))
        grid <- matrix(seq(-3, 3, length.out=7))
        P <- probtrace(x, grid)
        Psingle <- t(sapply(grid, function(t) probtrace(x, matrix(t))))
        expect_equal(P, Psingle, ignore_attr=TRUE)
        fs <- fscores(mod, method='MAP', full.scores.SE=TRUE,
                      response.pattern=as.matrix(dat[c(1, 1000), ]))
        expect_true(all(is.finite(fs[ ,c('F1', 'SE_F1')])))
    }
})
