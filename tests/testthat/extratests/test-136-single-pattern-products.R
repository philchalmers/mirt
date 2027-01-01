library(mirt)

test_that('scores for one response pattern include the product terms', {
    dat <- expand.table(LSAT7)
    mod <- mirt(dat, 'F = 1-5\n(F*F) = 1-3', itemtype='2PL', TOL=.001,
                technical=list(warn=FALSE), verbose=FALSE)
    rp <- rbind(c(1, 1, 1, 1, 1), c(0, 1, 0, 1, 1), c(NA, 0, 0, 1, 0))
    for(method in c('EAP', 'MAP')){
        all <- fscores(mod, method=method, response.pattern=rp, append_response.pattern=FALSE)
        one <- t(sapply(1:3, function(i)
            fscores(mod, method=method, response.pattern=rp[i, ], append_response.pattern=FALSE)))
        expect_equal(c(one), c(all), tolerance=1e-4, info=method)
    }
    rci <- RCI(mod, predat=rp[2L, ], postdat=rp[1L, ])
    expect_true(all(is.finite(as.matrix(rci))))
    expect_equal(rci$diff, unname(all[1L, 1L] - all[2L, 1L]), tolerance=.1)
})
