# The missing information for the Oakes SEs of bfactor() models is computed in one pass over the
# response patterns. technical = list(Norder = 4) uses the older parameter-by-parameter
# differentiation instead
expect_same_vcov <- function(fit, tolerance = 1e-5){
    new <- vcov(fit())
    old <- vcov(fit(technical = list(Norder = 4)))
    expect_true(nrow(new) > 1 && all(is.finite(new)))
    expect_equal(new, old, tolerance = tolerance)
}

set.seed(1)
J <- 9
specific <- rep(1:3, each = 3)
a <- matrix(0, J, 4)
a[ , 1] <- 1.3
a[cbind(1:J, specific + 1)] <- 1
d <- seq(-1, 1, length.out = J)
dich <- simdata(a, matrix(d), 1000, itemtype = '2PL')
poly <- simdata(a, cbind(d + 1.2, d, d - 1.2), 1000, itemtype = 'graded')
miss <- poly
miss[cbind(1:900, rep(1:J, 100))] <- NA

test_that('one-pass Oakes SEs match for bfactor() with one group', {
    expect_same_vcov(function(...) bfactor(dich, specific, SE = TRUE, verbose = FALSE, ...))
    expect_same_vcov(function(...) bfactor(miss, specific, SE = TRUE, quadpts = 15,
                                           itemtype = rep(c('graded', 'gpcm', 'graded'), 3),
                                           verbose = FALSE, ...))
    expect_same_vcov(function(...) bfactor(miss, c(1, 1, 1, NA, 2, 2, NA, 2, 2),
                                           SE = TRUE, quadpts = 15, verbose = FALSE, ...))

    # estimated variance of a specific factor, and a specific factor with only fixed items
    sv <- bfactor(dich, specific, 'G = 1-9', pars = 'values')
    pick <- sv$item %in% colnames(dich)[1:3] & sv$parname == 'a2'
    sv$value[pick] <- 1
    sv$est[pick] <- FALSE
    sv$est[sv$parname == 'COV_22'] <- TRUE
    sv$est[sv$item %in% colnames(dich)[7:9]] <- FALSE
    expect_same_vcov(function(...) bfactor(dich, specific, 'G = 1-9', pars = sv, SE = TRUE,
                                           verbose = FALSE, ...))
})

test_that('one-pass Oakes SEs match for bfactor() with multiple groups', {
    group <- rep(c('g1', 'g2'), 500)
    model <- 'G = 1-9
              FREE [g2] = (GROUP, MEAN_1), (GROUP, COV_11)'
    expect_same_vcov(function(...)
        bfactor(poly, specific, model, group = group, SE = TRUE, quadpts = 15, verbose = FALSE,
                invariance = colnames(poly), ...))
})

test_that('one-pass Oakes SEs match for bfactor() with two general factors', {
    a2 <- cbind(c(rep(1.4, 5), rep(0, 4)), c(rep(0, 5), rep(1.4, 4)))
    sigma <- diag(5)
    sigma[1, 2] <- sigma[2, 1] <- .4
    # each general factor crosses the specific factors
    specific2 <- rep(1:3, 3)
    dat <- simdata(cbind(a2, sapply(1:3, function(s) as.numeric(specific2 == s))),
                   matrix(d), 1500, itemtype = '2PL', sigma = sigma)
    model <- 'G1 = 1-5
              G2 = 6-9
              COV = G1*G2'
    expect_same_vcov(function(technical = list())
        bfactor(dat, specific2, model, SE = TRUE, quadpts = 11, verbose = FALSE,
                technical = c(technical, NCYCLES = 2000)))
})
