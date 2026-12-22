test_that('single response patterns are scored for exploratory models', {
    set.seed(1234)
    a <- cbind(c(1.4, 1.2, 1.0, 1.3, .2, .3, .2, .3),
               c(.2, .3, .2, .3, 1.4, 1.2, 1.0, 1.3))
    d <- matrix(rnorm(8))
    dat <- simdata(a, d, 1000, itemtype = '2PL')
    mod <- mirt(dat, 2, verbose = FALSE, TOL = 1e-4)
    pats <- dat[1:4, ]
    pats[2, 3] <- NA
    for(rotate in c('none', 'oblimin')){
        all <- fscores(mod, rotate = rotate, response.pattern = pats)
        for(i in 1:4){
            one <- fscores(mod, rotate = rotate, response.pattern = pats[i, ])
            expect_equal(dim(one), c(1L, ncol(all)))
            expect_equal(unname(one), unname(all[i, , drop = FALSE]), tolerance = 1e-8)
        }
    }
    # vector input, other methods, and acov
    expect_equal(unname(fscores(mod, rotate = 'none', method = 'MAP', response.pattern = pats[1, ])),
                 unname(fscores(mod, rotate = 'none', method = 'MAP', response.pattern = pats)[1, , drop = FALSE]),
                 tolerance = 1e-6)
    acov <- fscores(mod, rotate = 'none', response.pattern = pats[1, ], return.acov = TRUE)
    expect_equal(length(acov), 1L)
    expect_equal(dim(acov[[1L]]), c(2L, 2L))
    set.seed(1)
    pv <- fscores(mod, rotate = 'none', response.pattern = pats[1, ], plausible.draws = 3)
    expect_equal(length(pv), 3L)
    expect_equal(dim(pv[[1L]]), c(1L, 2L))
})
