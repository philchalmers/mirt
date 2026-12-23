test_that('sandwich SEs and case-wise scores for bfactor() models', {
    set.seed(1)
    a <- cbind(rep(1.5, 9), rep(c(1.2, 0, 0), each = 3), rep(c(0, 1.2, 0), each = 3),
               rep(c(0, 0, 1.2), each = 3))
    dat <- simdata(a, matrix(rep(0, 9)), 2000, '2PL')
    bf <- function(...) bfactor(dat, rep(1:3, each = 3), SE = TRUE, verbose = FALSE, ...)
    oakes <- bf()
    B <- crossprod(estfun.AllModelClass(oakes))
    expect_equal(vcov(bf(SE.type = 'sandwich')), vcov(oakes) %*% B %*% vcov(oakes),
                 tolerance = 1e-3, ignore_attr = TRUE)
})
