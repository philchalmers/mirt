## a17: M2() null model (TLI/CFI) for polytomous items depends on item order.
## The null model's Jacobian (delta) is rank deficient for polytomous items, but
## M2 took the orthogonal complement from column ncol(delta) + 1, discarding valid
## directions; which ones depended on the column order.
## Independent check: the statistic must not depend on the order of the items
## (the model is the same), and the null df should be length(p) - rank(delta).
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))
set.seed(42)
a <- matrix(rlnorm(6, .2, .3))
d <- cbind(0, matrix(rnorm(6)), matrix(rnorm(6, -0.5)))
dat <- simdata(a, d, 1000, itemtype = 'gpcm')
perm <- c(4, 2, 6, 1, 5, 3)
res <- NULL
for(itemtype in c('gpcm', 'graded')){
    m1 <- mirt(dat, 1, itemtype, verbose = FALSE)
    m2 <- mirt(dat[, perm], 1, itemtype, verbose = FALSE)
    f1 <- M2(m1); f2 <- M2(m2)
    res <- rbind(res, data.frame(itemtype, order = c('original', 'permuted'),
                                 M2 = c(f1$M2, f2$M2), df = c(f1$df, f2$df),
                                 TLI = c(f1$TLI, f2$TLI), CFI = c(f1$CFI, f2$CFI)))
}
print(res, digits = 7)
## null-model statistic directly
nm <- mirt:::computeNullModel(dat, key = NULL)
nm2 <- mirt:::computeNullModel(dat[, perm], key = NULL)
n1 <- M2(nm, calcNull = FALSE, quadpts = 2)
n2 <- M2(nm2, calcNull = FALSE, quadpts = 2)
cat('null M2 original:', n1$M2, ' df', n1$df, '\nnull M2 permuted:', n2$M2, ' df', n2$df, '\n')
## For the independence null model, M2* and C2 use the same univariate means, and the
## C2 Jacobian is full rank, so the rank-corrected M2* null statistic should equal C2's.
c1 <- M2(nm, type = 'C2', calcNull = FALSE, quadpts = 2)
cat('null C2:', c1$M2, ' df', c1$df, '\n')

## Related: for an identified but ill-conditioned Jacobian (graded, 10 items with 5
## categories, tests/testthat/testdata/rst.rds; condition number ~1.4e9), R's default
## LINPACK qr() (tol = 1e-7) declared rank 48 of 50 and its pivoting left Q[, 1:50]
## not spanning col(delta). The complement from svd(), qr(LAPACK = TRUE) and
## qr(tol = 1e-12) all give M2* = 13.82871; main gave 16.68317.
