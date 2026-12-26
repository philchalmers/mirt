test_that('mixedmirt() standard errors for lr.fixed with correlated factors', {
    set.seed(5)
    N <- 1000
    covdata <- data.frame(x=rnorm(N))
    e <- matrix(rnorm(N*2), N) %*% chol(matrix(c(1, .6, .6, 1), 2))
    a <- matrix(0, 10, 2)
    a[1:5, 1] <- a[6:10, 2] <- 1.3
    dat <- simdata(a, rep(seq(-1, 1, length.out=5), 2), itemtype='2PL',
                   Theta=cbind(.5*covdata$x, .3*covdata$x) + e)
    model <- mirt.model('F1 = 1-5
                         F2 = 6-10
                         COV = F1*F2')
    se <- function(mod) tail(unname(sqrt(diag(vcov(mod)))), 3)
    oakes <- mirt(dat, model, covdata=covdata, formula = ~ x, quadpts=15, SE=TRUE, verbose=FALSE)
    mod <- mixedmirt(dat, covdata, model, fixed = ~ 0 + items, lr.fixed = ~ x, itemtype='2PL',
                     verbose=FALSE, draws=1)
    expect_equal(se(mod), se(oakes), tolerance=.1)
})
