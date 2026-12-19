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

test_that('analytic derivatives: polytomous item types', {
    Theta <- matrix(seq(-3, 3, length.out=13))
    Theta2 <- as.matrix(expand.grid(seq(-2, 2, length.out=4), seq(-2, 2, length.out=4)))

    # 'rating' class (no longer created by mirt(); grsm maps to grsmIRT)
    x <- new('rating', par=c(a1=1.2, a2=0.6, d1=1.5, d2=0.3, d3=-1.1, c=0.25),
             est=rep(TRUE, 6L), nfact=2L, ncat=4L, nfixedeffects=0L,
             fixed.design=matrix(0), itemclass=5L, any.prior=FALSE, prior.type=rep(0L, 6L))
    expect_equal(mirt:::dP(x, Theta2), mirt:::numDeriv_dP(x, Theta2), tolerance=1e-6)

    x <- start_item(Science, 'gpcmIRT')
    x@par[] <- c(1.3, -1, 0.2, 1.1, 0.3)
    check_item_derivs(x, Theta)

    x <- start_item(Science, 'grsm')
    x@par[] <- c(1.3, 1.6, 0.2, -1.1, 0.3)
    check_item_derivs(x, Theta)

    x <- start_item(Science, 'sequential')
    x@par[] <- c(1.3, 2, 0.5, -1)
    check_item_derivs(x, Theta)
    x <- start_item(Science, 'sequential', model=2)
    x@par[] <- c(1.3, 0.5, 2, 0.5, -1)
    check_item_derivs(x, Theta2)

    # keep z within the +/- 35 bounds used by the C++ trace lines
    ThetaM <- matrix(seq(-2, 2, length.out=13))
    x <- start_item(Science, 'monopoly')
    x@par[] <- c(-0.3, 0.5, -0.3, 0.8, 0.4, -0.6)[seq_along(x@par)]
    check_item_derivs(x, ThetaM)
    x <- start_item(Science, 'monopoly', monopoly.k=2L)
    x@par[] <- c(-0.5, 0.5, -0.3, 0.8, 0.4, -0.6, -0.2, -1)[seq_along(x@par)]
    check_item_derivs(x, ThetaM)

    x <- start_item(Science, 'ggum')
    x@par[] <- c(1.1, 0.4, -1.2, -0.8, -0.4)
    check_item_derivs(x, Theta + 0.05)
    x <- start_item(Science, 'ggum', model=2)
    x@par[] <- c(1.1, 0.7, 0.4, -0.3, -1.2, -0.8, -0.4)
    check_item_derivs(x, Theta2 + 0.05)

    model <- mirt.model('F1 = 1-4
                         F2 = 1-2')
    x <- start_item(Science, c('PCgraded', rep('graded', 3)), model=model)
    x@par[] <- c(1.1, 0.7, 1.2, log(0.8), log(1.1), 0.5, log(0.6), log(0.9))
    check_item_derivs(x, Theta2)

    for(type in c('galm', 'ghcm', 'gsslm', 'gparalla')){
        x <- start_item(Science, type)
        x@par[] <- c(1.1, 0.3, log(c(0.5, 1.2, 2)))
        check_item_derivs(x, Theta + 0.05)
    }
})
