# Oakes SEs of latent regression models with free latent (co)variances, against the numerical
# Hessian of the observed-data log-likelihood
test_that('Oakes SEs with a free residual variance', {
    set.seed(4)
    n <- 500
    covdata <- data.frame(x1 = rnorm(n))
    dat <- simdata(rep(1, 8), rnorm(8), n, itemtype = '2PL',
                   Theta = matrix(.5 * covdata$x1 + rnorm(n)))
    dat[1:20, 2] <- NA
    fit <- function(SE.type) mirt(dat, 1, 'Rasch', covdata = covdata, formula = ~ x1, SE = TRUE,
                                  SE.type = SE.type, TOL = 1e-7, verbose = FALSE)
    expect_equal(vcov(fit('Oakes')), vcov(fit('forward')), tolerance = 1e-3)
})

test_that('Oakes SEs with correlated factors', {
    set.seed(5)
    n <- 600
    covdata <- data.frame(x1 = rnorm(n))
    theta <- cbind(.5 * covdata$x1, -.4 * covdata$x1) +
        matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, .4, .4, 1), 2))
    a <- matrix(0, 6, 2)
    a[1:3, 1] <- a[4:6, 2] <- 1.2
    dat <- simdata(a, seq(-1, 1, length.out = 6), n, itemtype = '2PL', Theta = theta)
    model <- mirt.model('F1 = 1-3
                         F2 = 4-6
                         COV = F1*F2')
    fit <- function(SE.type) mirt(dat, model, covdata = covdata, formula = ~ x1, SE = TRUE,
                                  SE.type = SE.type, quadpts = 21, TOL = 1e-6, verbose = FALSE)
    expect_equal(vcov(fit('Oakes')), vcov(fit('forward')), tolerance = 5e-3)
})
