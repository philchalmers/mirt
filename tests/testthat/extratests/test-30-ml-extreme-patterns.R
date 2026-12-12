test_that('ML scores of extreme patterns follow the limiting categories', {
    set.seed(1)
    a <- matrix(c(1, 1.2, .8, -1, 1.5)); d <- matrix(c(0, .5, -.5, .2, 0))
    dat <- simdata(a, d, 2000, '2PL')
    m <- mirt(dat, 1, verbose = FALSE)
    pats <- rbind(c(1,1,1,1,1), c(1,1,1,0,1), c(0,0,0,0,0), c(0,0,0,1,0))
    fs <- fscores(m, method = 'ML', response.pattern = pats)
    # item 4 has a negative slope: all-correct and all-incorrect are finite
    ll <- function(th, x) sum(log(probtrace(m, matrix(th))[cbind(1, 2*(1:5) - 1 + x)]))
    for(i in c(1, 3))
        expect_equal(unname(fs[i, 'F1']), optimize(ll, c(-15, 15), x = pats[i, ], maximum = TRUE)$maximum,
                     tolerance = 1e-3)
    # was 20 (the max_theta bound)
    expect_equal(unname(fs[2, 'F1']), Inf)
    expect_equal(unname(fs[4, 'F1']), -Inf)
    expect_true(all(is.na(fs[c(2, 4), 'SE_F1'])))
})
