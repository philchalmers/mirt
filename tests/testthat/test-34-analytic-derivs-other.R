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

test_that('analytic derivatives: nestlogit, partcomp, lca, spline', {
    Theta <- matrix(seq(-3, 3, length.out=13))
    Theta2 <- as.matrix(expand.grid(seq(-2, 2, length.out=4), seq(-2, 2, length.out=4)))

    x <- start_item(SAT12[,1:5], '2PLNRM', key=c(1,4,5,2,3))
    x@par[] <- c(1.2, -0.3, qlogis(0.15), qlogis(0.95), 0.4, -0.2, 0.8, 0.5, 0.1, -0.4)[seq_along(x@par)]
    x@est[] <- TRUE
    check_item_derivs(x, Theta)

    model <- mirt.model('F1 = 1-5
                         F2 = 1-3')
    x <- start_item(expand.table(LSAT7), c('PC2PL', rep('2PL', 4)), model=model)
    x@par[] <- c(1.1, 0.8, 0.5, 1.2, qlogis(0.1), qlogis(0.98))
    x@est[] <- TRUE
    check_item_derivs(x, Theta2)

    x <- extract.item(mdirt(Science, 2, verbose=FALSE, TOL=NaN), 1)
    x@par[] <- c(0.3, -0.5, 1.2, 0.4, 0.8, -0.6)
    ThetaL <- matrix(c(1, 0, 0, 1), 2)
    set.seed(1)
    x@dat <- matrix(rpois(2L * x@ncat, 5) + 1, 2L, x@ncat)
    D <- mirt:::Deriv(x, ThetaL, estHess=TRUE)
    expect_equal(D$grad, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=ThetaL,
                                                type='Richardson'), tolerance=1e-6)
    expect_equal(D$hess, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=ThetaL,
                                                type='Richardson', gradient=FALSE),
                 tolerance=1e-6)
    expect_equal(mirt:::dP(x, ThetaL), mirt:::numDeriv_dP(x, ThetaL), tolerance=1e-6)

    # spline items: the basis knots depend on the Theta grid, so check the theta and
    # dP derivatives with the basis knots held fixed
    dat <- expand.table(LSAT7)
    for(type in c('spline', 'monospline')){
        x <- start_item(dat, c(type, rep('2PL', 4)))
        x@par[] <- c(-1, -0.3, 0.6, 1.5, 0.2, 0.4)[seq_along(x@par)]
        x <- mirt:::loadSplineParsItem(x, Theta)
        set.seed(1)
        x@dat <- matrix(rpois(nrow(Theta) * 2L, 5) + 1, nrow(Theta), 2L)
        D <- mirt:::Deriv(x, Theta, estHess=TRUE)
        expect_equal(D$grad, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=Theta,
                                                    type='Richardson'), tolerance=1e-6)
        expect_equal(D$hess, mirt:::numerical_deriv(x@par, mirt:::EML, obj=x, Theta=Theta,
                                                    type='Richardson', gradient=FALSE),
                     tolerance=1e-6)
        E <- function(p, i){
            x@par <- p
            P <- mirt:::ProbTrace(x, Theta)
            sum(P[i, ] * (seq_len(ncol(P)) - 1))
        }
        ndp <- t(sapply(seq_len(nrow(Theta)), function(i)
            mirt:::numerical_deriv(x@par, E, i=i, type='Richardson')))
        expect_equal(mirt:::dP(x, Theta), ndp, tolerance=1e-6)

        sargs <- x@sargs
        th <- Theta[,1L]
        B <- if(x@stype == 'bs'){
            splines::bs(th, df=sargs$df, knots=sargs$knots, degree=sargs$degree,
                        intercept=sargs$intercept)
        } else splines2::iSpline(th, df=sargs$df, knots=sargs$knots,
                                 degree=sargs$degree, intercept=FALSE)
        Pfun <- function(t){
            Bp <- predict(B, t)
            if(x@stype == 'iSpline') Bp <- cbind(1, Bp)
            class(Bp) <- 'matrix'
            mirt:::P.lca(x@par, Theta=Bp, ncat=x@ncat, item.Q=x@item.Q)
        }
        h <- 1e-4
        dt <- mirt:::DerivTheta(x, Theta)
        inner <- 2L:(length(th) - 1L) # stay inside the boundary knots
        ti <- th[inner]
        expect_equal(do.call(cbind, dt$grad)[inner, ], (Pfun(ti + h) - Pfun(ti - h)) / (2*h),
                     tolerance=1e-6, ignore_attr=TRUE)
        expect_equal(do.call(cbind, dt$hess)[inner, ],
                     (Pfun(ti + h) - 2*Pfun(ti) + Pfun(ti - h)) / h^2,
                     tolerance=1e-4, ignore_attr=TRUE)
    }
})
