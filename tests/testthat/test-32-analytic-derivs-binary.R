# Analytic item derivatives checked against Richardson-extrapolated numerical
# derivatives: Deriv() gradient/Hessian, DerivTheta() and dP()

check_item_derivs <- function(x, Theta, tol = 1e-6){
    set.seed(1234)
    x@dat <- matrix(rpois(nrow(Theta) * x@ncat, 5) + 1, nrow(Theta), x@ncat)
    x@any.prior <- FALSE
    x@prior.type[] <- 0L
    est <- x@est
    D <- mirt:::Deriv(x, Theta, estHess=TRUE)
    ng <- mirt:::numerical_deriv(x@par[est], mirt:::EML, obj=x, Theta=Theta,
                                 type='Richardson')
    nh <- mirt:::numerical_deriv(x@par[est], mirt:::EML, obj=x, Theta=Theta,
                                 type='Richardson', gradient=FALSE)
    expect_equal(D$grad[est], ng, tolerance=tol)
    expect_equal(D$hess[est, est, drop=FALSE], as.matrix(nh), tolerance=tol)
    dt <- mirt:::DerivTheta(x, Theta)
    ndt <- mirt:::numDeriv_DerivTheta(x, Theta)
    expect_equal(dt$grad, ndt$grad, tolerance=tol)
    expect_equal(dt$hess, ndt$hess, tolerance=tol)
    expect_equal(mirt:::dP(x, Theta)[ ,est], mirt:::numDeriv_dP(x, Theta)[ ,est],
                 tolerance=tol)
}

start_item <- function(data, itemtype, model = 1, item = 1, ...){
    mod <- suppressWarnings(mirt(data, model, itemtype=itemtype, TOL=NaN,
                                 verbose=FALSE, ...))
    extract.item(mod, item)
}

test_that('analytic derivatives: 5PL, CLL, ULL, ideal', {
    dat <- expand.table(LSAT7)
    Theta <- matrix(seq(-3, 3, length.out=13))

    x <- start_item(dat, c('5PL', rep('2PL', 4)))
    x@par[] <- c(1.3, -0.4, qlogis(.15), qlogis(.9), log(1.7))
    x@est[] <- TRUE
    check_item_derivs(x, Theta)

    x <- start_item(dat, 'CLL')
    x@par[1L] <- -0.3
    check_item_derivs(x, matrix(seq(-3, 1, length.out=13)))

    x <- start_item(Science, 'ULL')
    x@par[] <- c(1.2, log(c(2, 0.8, 0.25)))
    check_item_derivs(x, matrix(seq(0.1, 4, length.out=13)))

    # keep the ideal point away from the theta grid so P stays inside its bounds
    x <- start_item(dat, 'ideal')
    x@par[] <- c(0.6, 1.5)
    check_item_derivs(x, matrix(seq(-1.5, 2, length.out=13)))
    x <- start_item(dat, 'ideal', model=2)
    x@par[] <- c(0.6, -0.4, 2)
    check_item_derivs(x, as.matrix(expand.grid(seq(-1.5, 1.5, length.out=4),
                                               seq(-1.5, 1.5, length.out=4))))
})

test_that('ideal point model estimation with analytic derivatives', {
    dat <- expand.table(LSAT7)
    mod <- mirt(dat, 1, 'ideal', verbose=FALSE, SE=TRUE)
    expect_equal(extract.mirt(mod, 'condnum'), 19.58232, tolerance=1e-3)
    expect_equal(logLik(mod), -2659.454, tolerance=1e-4)
    cfs <- coef(mod, printSE=TRUE)[[1L]]
    expect_equal(as.vector(cfs), c(0.2881, 0.0517, -0.5684, 0.0303), tolerance=1e-2)
})
