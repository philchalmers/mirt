# plots of mixture models that are based on extract.group()
set.seed(1234)
J <- 6
d <- matrix(seq(-1.5, 1.5, length.out = J))
dat <- rbind(simdata(matrix(1, J), d, 300, '2PL'), simdata(matrix(1, J), -d, 300, '2PL'))
mod <- suppressMessages(multipleGroup(dat, 1, itemtype = 'Rasch', dentype = 'mixture-2', verbose = FALSE))

test_that('mixture models can be plotted', {
    for(type in c('score', 'trace', 'itemscore', 'info', 'SE', 'infoSE', 'RE', 'infotrace', 'gen.difficulty'))
        expect_s3_class(plot(mod, type = !!type), 'trellis')
    expect_s3_class(itemplot(mod, 1, type = 'info'), 'trellis')
})

test_that('extract.group() ignores the class label of mixture models', {
    mg <- mod
    class(mg) <- 'MultipleGroupClass'
    for(g in 1:2){
        expected <- extract.group(mod, g)
        expect_s4_class(expected, 'SingleGroupClass')
        expect_equal(coef(extract.group(mg, g)), coef(expected))
    }
})
