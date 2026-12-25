# The missing information for the Oakes SEs is computed in one pass over the response patterns.
# technical = list(Norder = 4) uses the older parameter-by-parameter differentiation instead
expect_same_vcov <- function(fit, tolerance = 1e-5){
    new <- vcov(fit())
    old <- vcov(fit(technical = list(Norder = 4)))
    expect_true(nrow(new) > 1 && all(is.finite(new)))
    expect_equal(new, old, tolerance = tolerance)
}

set.seed(1)
J <- 8
a <- matrix(rlnorm(J, .2, .2))
dich <- simdata(a, matrix(seq(-1.5, 1.5, length.out = J)), 800, itemtype = '2PL')
poly <- simdata(a, matrix(c(1.5, 0, -1.5), J, 3, byrow = TRUE), 800, itemtype = 'graded')
miss <- poly
miss[cbind(1:400, rep(1:J, 50))] <- NA

test_that('one-pass Oakes SEs match for one group', {
    types <- c('graded', 'gpcm', 'nominal', 'gpcmIRT', 'sequential', 'graded', 'gpcm', 'nominal')
    expect_same_vcov(function(...) mirt(miss, 1, itemtype = types, SE = TRUE,
                                        verbose = FALSE, ...))
    model <- 'F = 1-8
              PRIOR = (1-8, g, norm, -1.5, .5)
              CONSTRAIN = (1-4, a1)'
    expect_same_vcov(function(...) mirt(dich, model, itemtype = '3PL', SE = TRUE,
                                        verbose = FALSE, ...))
    expect_same_vcov(function(...) mirt(dich, 1, itemtype = 'Rasch', SE = TRUE,
                                        verbose = FALSE, ...))
})

test_that('one-pass Oakes SEs match for multiple groups and factors', {
    group <- rep(c('g1', 'g2'), 400)
    expect_same_vcov(function(...)
        multipleGroup(poly, 1, group, SE = TRUE, verbose = FALSE,
                      invariance = c(colnames(poly)[1:4], 'free_means', 'free_var'), ...))
    model <- 'F1 = 1-4
              F2 = 5-8
              COV = F1*F2'
    a2 <- cbind(c(a[1:4], rep(0, 4)), c(rep(0, 4), a[5:8]))
    two <- simdata(a2, matrix(seq(-1.5, 1.5, length.out = J)), 800, itemtype = '2PL',
                   sigma = matrix(c(1, .4, .4, 1), 2))
    expect_same_vcov(function(...) mirt(two, model, SE = TRUE, quadpts = 15,
                                        verbose = FALSE, ...))
})
